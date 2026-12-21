#!/usr/bin/env python3
"""Tie audit: what junction-class window W the reads of one sample support.

A read is tied (MAPQ 0) between two catalogue copies of a junction when its overhang is shorter
than the stretch over which the copies are identical. junction_classes.py declares copies whose
+-W windows match one class, and under call.shared_junction block_absent a class with reads
keeps its breakpoints from being called absent. Too small a W joins copies the reads tell apart
(blocked absent calls, lost events); too large a W splits copies the reads cannot tell apart, so
a tied read credited to the other copy leaves this one looking empty (a false absent call, a
false event). minimap2 keeps secondaries (--secondary=yes -N 5), so each tied read in the BAM
names the copies it ties with, and this measures both sides of that trade-off against the
aligner's own ambiguity (not against truth: .tests/run_sim.py would give truth).

For a random sample of breakpoints (default: status shared or repeat), every alignment spanning
any locus of the breakpoint's +-75 class (junction_loci.tsv) is gathered, primaries and
secondaries, and per window W:

  class_W     the class loci whose copy still matches the breakpoint's own +-W window, by the
              rule junction_classes.py uses (full length, identity >= --min-identity), checked
              pairwise against each locus. A larger W can only split a class. Pairwise is an
              approximation: the file's classes also join loci transitively, through other
              breakpoints' windows; the summary reports how many file loci the direct check at
              the file's own W misses, and the file's class is used as is at that W.
  own         primary reads, MAPQ >= --junction-min-mapq, spanning the breakpoint (count_features span)
  class_primary  primary reads of any MAPQ spanning any locus of class_W (the class span)
  carried     reads whose primary, or (when the primary is tied, MAPQ < --junction-min-mapq) a
              secondary scoring within --tie-frac of it, spans the breakpoint's own locus: the
              reads that could be this junction's
  split       carried reads whose primary lies outside class_W: credited to another class
  secondary_only  reads with only a secondary at the own locus, their primary outside the +-75
              class: the class is incomplete for them. Their primary's MAPQ is not visible from
              here, so they are not counted as carried
  blocked     class_W has > 1 locus and class_primary >= --min-reads (absent cannot be called)
  open        own < --min-reads and not blocked: detect_state may call absent (power permitting)
  risk        open and carried >= --min-reads: reads in this sample do carry the junction, it
              would be called absent only because their credit went to another class
  risk_new    risk at W but not at the file's W: the cost of moving to W
  gained      open at W, not at the file's W, carried < --min-reads: an absent call the larger W
              makes possible without any read tying onto this locus (the benefit)

The acceptance bar (set before running, docs/handoff.md): among sampled breakpoints present in
the sludge (--sludge-counts, span >= --min-reads), risk_new below 1% at the chosen W.

Per tied read (primary MAPQ < --junction-min-mapq spanning the breakpoint) and tie partner (a
secondary within --tie-frac spanning another class locus at the same read position), the two
copies are compared through the read: base by base over the stretch of the read aligned to both,
giving n_diff, divergence and the identical stretch either side of the junction (d_left,
d_right; *_censored when the read ends first). kind identical: the copies do not differ over the
read's span, so no read of this length can tell them apart (they need a class, per-read tie sets
or stronger dereplication). kind differing: the copies differ within the span and the read still
tied, so the read's errors defeat the divergence (classes stay for long reads). A tied read with
no partner among the class loci (partner none) has its tie outside the class: the class is
incomplete there, or minimap2 did not report the secondary.

Outputs (--out-prefix):
  .breakpoints.tsv   per breakpoint and W, the columns above
  .reads.tsv         per tied read and partner: lengths, overhangs, scores, the comparison,
                     same_class_W<W> per W
  .summary.tsv       W, metric, value

  python tools/tie_audit.py --bam results/assess/AAI9/AAI9.bam \\
      --catalogue results/detect/aalborg_w.fa \\
      --features results/detect/aalborg_w.features \\
      --sludge-counts results/assess/AAAS11/AAAS11.breakpoint_counts.tsv \\
      --out-prefix results/tie_audit/AAI9

--reuse recomputes only the summary from an earlier run's .breakpoints.tsv and .reads.tsv (for
instance once the sludge counts exist). Coordinates are 0-based; a junction at pos lies between
bases pos-1 and pos.
"""
import argparse
import collections
import os
import random
import sys

import mappy
import pandas as pd
import pysam

COMP = str.maketrans("ACGTN", "TGCAN")
SNAP = 10


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bam", help="the sample's catalogue BAM, with secondaries (minimap2 -N)")
    p.add_argument("--catalogue", help="catalogue FASTA, indexed")
    p.add_argument("--features", help="detect features dir: breakpoints.tsv, junction_classes.tsv, "
                                      "junction_loci.tsv (or give the three files)")
    p.add_argument("--breakpoints", default="")
    p.add_argument("--classes", default="")
    p.add_argument("--loci", default="")
    p.add_argument("--class-half", type=int, default=75, help="the W the class files were built with")
    p.add_argument("--windows", default="75,250,1000,4000", help="half widths W to test")
    p.add_argument("--status", default="shared,repeat", help="breakpoint statuses to sample")
    p.add_argument("--n-bps", type=int, default=5000, help="breakpoints sampled (0: all)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--max-loci", type=int, default=50, help="skip classes with more loci (counted)")
    p.add_argument("--overhang", type=int, default=100, help="aligned bp each side to span (assess.overhang.long)")
    p.add_argument("--max-gap", type=int, default=10, help="deletions up to this size do not break a span")
    p.add_argument("--junction-min-mapq", type=int, default=1)
    p.add_argument("--min-reads", type=int, default=2, help="call.min_reads")
    p.add_argument("--tie-frac", type=float, default=0.99,
                   help="a secondary ties when its AS is >= this fraction of the primary's")
    p.add_argument("--min-identity", type=float, default=0.99, help="as junction_classes.py")
    p.add_argument("--end-tolerance", type=int, default=3, help="as junction_classes.py")
    p.add_argument("--sludge-counts", default="", help="breakpoint_counts.tsv of the later compartment")
    p.add_argument("--bar", type=float, default=0.01, help="acceptance bar on the risk_new share")
    p.add_argument("--reuse", action="store_true", help="only re-summarise an earlier run's tables")
    p.add_argument("--out-prefix", required=True)
    a = p.parse_args(argv)
    a.windows = sorted({int(w) for w in a.windows.split(",")} | {a.class_half})
    if a.features:
        a.breakpoints = a.breakpoints or os.path.join(a.features, "breakpoints.tsv")
        a.classes = a.classes or os.path.join(a.features, "junction_classes.tsv")
        a.loci = a.loci or os.path.join(a.features, "junction_loci.tsv")
    if not a.reuse and not all([a.bam, a.catalogue, a.breakpoints, a.classes, a.loci]):
        p.error("--bam, --catalogue and --features (or the three files) are needed unless --reuse")
    return a


# ---------------------------------------------------------------- alignments

def merged_blocks(aln, max_gap):
    out = []
    for s, e in aln.get_blocks():
        if out and s - out[-1][1] <= max_gap:
            out[-1][1] = e
        else:
            out.append([s, e])
    return out


def span_overhang(aln, pos, overhang, max_gap):
    """(left, right) aligned bp around pos if the alignment spans it with >= overhang, else None."""
    for s, e in merged_blocks(aln, max_gap):
        if s <= pos - overhang and e >= pos + overhang:
            return pos - s, e - pos
    return None


def score(aln):
    if aln.has_tag("AS"):
        return aln.get_tag("AS")
    nm = aln.get_tag("NM") if aln.has_tag("NM") else 0
    return aln.query_alignment_length - nm


def read_length(aln):
    return aln.infer_read_length() or aln.query_length


def lead_hard(aln):
    c = aln.cigartuples or []
    return c[0][1] if c and c[0][0] == 5 else 0


def to_read(aln, q, rlen):
    """Query index of the stored alignment -> position in the read as sequenced."""
    q += lead_hard(aln)
    return rlen - 1 - q if aln.is_reverse else q


def junction_q(aln, pos, rlen):
    """Bases of the read (as sequenced) left of the junction at reference pos."""
    for q, r in aln.get_aligned_pairs(matches_only=True):
        if r >= pos:
            return to_read(aln, q, rlen) + (1 if aln.is_reverse else 0)
    return None


def read_view(aln, fasta, rlen):
    """Read position -> (catalogue base in read orientation, bp deleted just before it), and the
    read range the alignment covers."""
    ref = fasta.fetch(aln.reference_name, aln.reference_start, aln.reference_end).upper()
    view, last_r = {}, None
    pairs = aln.get_aligned_pairs()
    for q, r in pairs:
        if q is None:
            continue
        base = None if r is None else ref[r - aln.reference_start]
        view[q] = [base, 0]
    # deletions: reference bases between consecutive aligned query bases
    prev_q = prev_r = None
    for q, r in pairs:
        if q is None or r is None:
            continue
        if prev_r is not None and r - prev_r > 1:
            view[q][1] = r - prev_r - 1
        prev_q, prev_r = q, r
    out = {}
    for q, (b, d) in view.items():
        rq = to_read(aln, q, rlen)
        if aln.is_reverse:
            b = None if b is None else b.translate(COMP)
        out[rq] = [b, 0]
    if aln.is_reverse:      # a deletion before q in the alignment lies after it in the read
        for q, (b, d) in view.items():
            if d:
                rq = to_read(aln, q, rlen) + 1
                if rq in out:
                    out[rq][1] = d
    else:
        for q, (b, d) in view.items():
            if d:
                out[q + lead_hard(aln)][1] = d
    qs = to_read(aln, aln.query_alignment_start, rlen)
    qe = to_read(aln, aln.query_alignment_end - 1, rlen)
    lo, hi = min(qs, qe), max(qs, qe) + 1
    return out, lo, hi


def compare(view_a, view_b, jq):
    """Differences between two copies seen through one read: (n_compared, n_diff, d_left,
    left_censored, d_right, right_censored)."""
    va, lo_a, hi_a = view_a
    vb, lo_b, hi_b = view_b
    lo, hi = max(lo_a, lo_b), min(hi_a, hi_b)
    diffs = []
    n = 0
    for q in range(lo, hi):
        a, b = va.get(q), vb.get(q)
        if a is None or b is None:
            continue
        n += 1
        if a[0] != b[0] or a[1] != b[1]:
            diffs.append(q)
    left = [q for q in diffs if q < jq]
    right = [q for q in diffs if q >= jq]
    d_left = jq - 1 - max(left) if left else jq - lo
    d_right = min(right) - jq if right else hi - jq
    return n, len(diffs), max(0, d_left), not left, max(0, d_right), not right


# ---------------------------------------------------------------- classes at W

class WindowMatcher:
    """Does copy B carry the breakpoint's own +-W window? junction_classes.py's hit rule."""

    def __init__(self, fasta, a):
        self.fa, self.a, self.cache = fasta, a, {}
        self.lens = dict(zip(fasta.references, fasta.lengths))

    def same(self, own, other, w):
        key = (own, other, w)
        if key not in self.cache:
            self.cache[key] = self._same(own, other, w)
        return self.cache[key]

    def _same(self, own, other, w):
        (ca, pa), (cb, pb) = own, other
        if (ca, pa) == (cb, pb):
            return True
        s0, s1 = max(0, pa - w), min(self.lens[ca], pa + w)
        win, jq = self.fa.fetch(ca, s0, s1).upper(), pa - s0
        pad = 2 * SNAP + 50
        r0, r1 = max(0, pb - w - pad), min(self.lens[cb], pb + w + pad)
        region = self.fa.fetch(cb, r0, r1).upper()
        al = mappy.Aligner(seq=region, preset="sr" if 2 * w <= 500 else "asm5")
        if not al:
            return False
        a = self.a
        for h in al.map(win):
            if h.q_st > a.end_tolerance or h.q_en < len(win) - a.end_tolerance:
                continue
            if h.blen == 0 or h.mlen / h.blen < a.min_identity:
                continue
            off = jq - h.q_st
            pos = (h.r_st + off if h.strand == 1 else h.r_en - off) + r0
            if abs(pos - pb) <= SNAP:
                return True
        return False


# ---------------------------------------------------------------- one breakpoint

def gather(bam, loci, a):
    """Alignments spanning each locus: qname -> list of dict(locus, aln, secondary, ...)."""
    by_read = collections.defaultdict(list)
    for i, (c, p) in enumerate(loci):
        for aln in bam.fetch(c, max(0, p - 1), p + 1):
            if aln.is_unmapped or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            ov = span_overhang(aln, p, a.overhang, a.max_gap)
            if ov is None:
                continue
            rlen = read_length(aln)
            by_read[aln.query_name].append(dict(locus=i, aln=aln, secondary=aln.is_secondary,
                                                mapq=aln.mapping_quality, AS=score(aln), ov=ov,
                                                rlen=rlen, jq=junction_q(aln, p, rlen)))
    return by_read


def audit_breakpoint(bp, loci, bam, fasta, matcher, a):
    """bp: (bp_id, contig, pos); loci: [(contig, pos)] of its +-class_half class, own locus first."""
    by_read = gather(bam, loci, a)
    own = 0
    members = {w: [0] + [i for i in range(1, len(loci))
                         if w == a.class_half or matcher.same(loci[0], loci[i], w)]
               for w in a.windows}
    file_missed = sum(not matcher.same(loci[0], loci[i], a.class_half) for i in range(1, len(loci)))
    read_rows, per_read = [], []
    for qname, alns in by_read.items():
        prim = [x for x in alns if not x["secondary"]]
        prim = prim[0] if prim else None
        best = prim["AS"] if prim else None
        # a secondary is a tie partner only when the primary itself is ambiguous (MAPQ below the
        # junction threshold) and the secondary scores within --tie-frac of it
        tied_prim = prim is not None and prim["mapq"] < a.junction_min_mapq and best > 0
        ties = [x for x in alns if x["secondary"] and tied_prim and x["AS"] >= a.tie_frac * best]
        on_own = (prim is not None and prim["locus"] == 0) or any(t["locus"] == 0 for t in ties)
        per_read.append(dict(prim_locus=None if prim is None else prim["locus"],
                             own_confident=prim is not None and prim["locus"] == 0
                             and prim["mapq"] >= a.junction_min_mapq,
                             carried=on_own,
                             secondary_only=prim is None and any(x["locus"] == 0 for x in alns)))
        if prim is None or prim["locus"] != 0 or prim["mapq"] >= a.junction_min_mapq:
            continue
        # a tied read whose primary is on this breakpoint: compare with each tie partner
        base = dict(bp_id=bp[0], read=qname, read_len=prim["rlen"], mapq=prim["mapq"],
                    overhang_left=prim["ov"][0], overhang_right=prim["ov"][1],
                    overhang=min(prim["ov"]), as_primary=prim["AS"])
        partners = [t for t in ties if t["locus"] != 0 and t["jq"] is not None and prim["jq"] is not None
                    and abs(t["jq"] - prim["jq"]) <= 2 * SNAP]
        if not partners:
            read_rows.append(dict(base, partner="none"))
            continue
        va = read_view(prim["aln"], fasta, prim["rlen"])
        for t in partners:
            vb = read_view(t["aln"], fasta, t["rlen"])
            n, nd, dl, lc, dr, rc_ = compare(va, vb, prim["jq"])
            c, p = loci[t["locus"]]
            row = dict(base, partner=f"{c}:{p}", as_partner=t["AS"], as_ratio=round(t["AS"] / prim["AS"], 4),
                       n_compared=n, n_diff=nd,
                       divergence=round(nd / n, 5) if n else float("nan"),
                       d_left=dl, left_censored=lc, d_right=dr, right_censored=rc_,
                       kind="identical" if nd == 0 else "differing")
            for w in a.windows:
                row[f"same_class_W{w}"] = t["locus"] in members[w]
            read_rows.append(row)

    own = sum(r["own_confident"] for r in per_read)
    carried = sum(r["carried"] for r in per_read)
    secondary_only = sum(r["secondary_only"] for r in per_read)
    bp_rows = []
    for w in a.windows:
        m = set(members[w])
        class_primary = sum(r["prim_locus"] in m for r in per_read)
        split = sum(r["carried"] and r["prim_locus"] not in m for r in per_read)
        blocked = len(m) > 1 and class_primary >= a.min_reads
        bp_rows.append(dict(bp_id=bp[0], W=w, n_loci=len(m), own=own, class_primary=class_primary,
                            carried=carried, secondary_only=secondary_only, split=split, blocked=blocked,
                            open=own < a.min_reads and not blocked))
    for r in bp_rows:
        r["risk"] = r["open"] and carried >= a.min_reads
    base = next(r for r in bp_rows if r["W"] == a.class_half)
    for r in bp_rows:
        r["risk_new"] = r["risk"] and not base["risk"]
        r["gained"] = r["open"] and not base["open"] and carried < a.min_reads
        r["file_loci_missed"] = file_missed
    return bp_rows, read_rows


# ---------------------------------------------------------------- summary

def summarise(bp, reads, sludge, a):
    rows = []

    def put(w, metric, value):
        rows.append(dict(W=w, metric=metric, value=value))

    present = set()
    if sludge is not None:
        present = set(sludge.loc[sludge["span"] >= a.min_reads, "bp_id"].astype(str))
    n_bps = bp["bp_id"].nunique()
    put("all", "breakpoints", n_bps)
    if len(bp):
        first = bp[bp["W"] == a.class_half]
        put("all", "breakpoints_with_file_loci_missed_by_direct_check", int((first["file_loci_missed"] > 0).sum()))
    tied = reads.drop_duplicates(["bp_id", "read"]) if len(reads) else reads
    put("all", "tied_reads", len(tied))
    if len(reads):
        put("all", "tied_reads_no_partner_in_class", int((tied["partner"] == "none").sum()))
        pr = reads[reads["partner"] != "none"]
        put("all", "tie_pairs", len(pr))
        if len(pr):
            put("all", "tie_pairs_identical_over_span", int((pr["kind"] == "identical").sum()))
            put("all", "tie_pairs_differing", int((pr["kind"] == "differing").sum()))
            d = pr[pr["kind"] == "differing"]
            if len(d):
                put("all", "differing_median_divergence", float(d["divergence"].median()))
                put("all", "differing_median_first_diff_bp",
                    float(d[["d_left", "d_right"]].min(axis=1).median()))
        put("all", "tied_read_median_len", float(tied["read_len"].median()))
    if sludge is not None:
        put("all", "breakpoints_present_in_sludge", int(bp.loc[bp["W"] == a.class_half, "bp_id"].isin(present).sum()))
    for w in a.windows:
        b = bp[bp["W"] == w]
        put(w, "shared", int((b["n_loci"] > 1).sum()))
        put(w, "stop_shared", int(((b["n_loci"] == 1) & b["bp_id"].isin(
            bp.loc[(bp["W"] == a.class_half) & (bp["n_loci"] > 1), "bp_id"])).sum()))
        put(w, "blocked", int(b["blocked"].sum()))
        put(w, "open", int(b["open"].sum()))
        put(w, "risk", int(b["risk"].sum()))
        put(w, "risk_new", int(b["risk_new"].sum()))
        put(w, "gained", int(b["gained"].sum()))
        put(w, "split_reads", int(b["split"].sum()))
        if len(reads):
            col = f"same_class_W{w}"
            pr = reads[reads["partner"] != "none"]
            if col in pr:
                split_pairs = pr[~pr[col].astype(bool)]
                put(w, "tied_reads_split", split_pairs.drop_duplicates(["bp_id", "read"]).shape[0])
            put(w, "tied_reads_overhang_below_W", int((tied["overhang"] < w).sum()))
        if sludge is not None:
            bs = b[b["bp_id"].isin(present)]
            share = float(bs["risk_new"].mean()) if len(bs) else float("nan")
            put(w, "risk_new_share_of_sludge_present", round(share, 5))
            put(w, "passes_bar", bool(share < a.bar) if len(bs) else "")
    return pd.DataFrame(rows, columns=["W", "metric", "value"])


# ---------------------------------------------------------------- main

def sample_breakpoints(a):
    cl = pd.read_csv(a.classes, sep="\t", dtype={"bp_id": str, "junction_class": str})
    cl = cl[cl["status"].isin(a.status.split(","))]
    ids = sorted(cl["bp_id"])
    if a.n_bps and len(ids) > a.n_bps:
        ids = sorted(random.Random(a.seed).sample(ids, a.n_bps))
    bps = pd.read_csv(a.breakpoints, sep="\t", dtype={"bp_id": str})
    bps = bps[bps["bp_id"].isin(set(ids))].merge(cl[["bp_id", "junction_class", "status"]], on="bp_id")
    want = set(bps["junction_class"])
    loci = collections.defaultdict(list)
    for chunk in pd.read_csv(a.loci, sep="\t", dtype={"junction_class": str}, chunksize=1_000_000,
                             usecols=["junction_class", "contig", "pos"]):
        chunk = chunk[chunk["junction_class"].isin(want)]
        for r in chunk.itertuples(index=False):
            loci[r.junction_class].append((r.contig, int(r.pos)))
    return bps, loci


def main(argv=None):
    a = parse_args(argv)
    os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)), exist_ok=True)
    sludge = None
    if a.sludge_counts:
        sludge = pd.read_csv(a.sludge_counts, sep="\t", dtype={"bp_id": str}, usecols=["bp_id", "span"])
    if a.reuse:
        bp = pd.read_csv(a.out_prefix + ".breakpoints.tsv", sep="\t", dtype={"bp_id": str})
        reads = pd.read_csv(a.out_prefix + ".reads.tsv", sep="\t", dtype={"bp_id": str})
        a.windows = sorted(bp["W"].unique())
    else:
        bps, loci = sample_breakpoints(a)
        sys.stderr.write(f"{len(bps)} breakpoints sampled, windows {a.windows}\n")
        bam = pysam.AlignmentFile(a.bam)
        fasta = pysam.FastaFile(a.catalogue)
        matcher = WindowMatcher(fasta, a)
        bp_rows, read_rows, skipped = [], [], 0
        for i, r in enumerate(bps.itertuples(index=False), 1):
            cl = loci.get(r.junction_class, [])
            if len(cl) > a.max_loci:
                skipped += 1
                continue
            own = (r.contig, int(r.pos))
            rest = [l for l in cl if not (l[0] == own[0] and abs(l[1] - own[1]) <= SNAP)]
            b, rr = audit_breakpoint((r.bp_id, r.contig, int(r.pos)), [own] + rest, bam, fasta, matcher, a)
            bp_rows += b
            read_rows += rr
            if i % 500 == 0:
                sys.stderr.write(f"  {i} breakpoints, {len(read_rows)} tied-read rows\n")
        if skipped:
            sys.stderr.write(f"{skipped} breakpoints skipped: class has more than {a.max_loci} loci\n")
        bp = pd.DataFrame(bp_rows)
        reads = pd.DataFrame(read_rows)
        bp.to_csv(a.out_prefix + ".breakpoints.tsv", sep="\t", index=False)
        reads.to_csv(a.out_prefix + ".reads.tsv", sep="\t", index=False)
    s = summarise(bp, reads, sludge, a)
    s.to_csv(a.out_prefix + ".summary.tsv", sep="\t", index=False)
    sys.stderr.write(s.to_string(index=False) + "\n")


if __name__ == "__main__":
    main()
