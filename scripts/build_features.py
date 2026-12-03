#!/usr/bin/env python3
"""
kairos build-features | junction, flank and empty-site features for every pair of shared regions

For each pair of regions that share ORFs (regions-v2.py region overlaps), the two
regions are aligned (minimap2 asm5 via mappy) with some sequence either side, so the
shared segment is placed where the two contigs actually stop matching rather than at
the ORF boundaries. minimap2 can split one shared segment into several hits (a divergent
stretch or a small indel inside it); collinear hits on the same strand are chained
(--max-gap, --max-indel), so the segment ends are the ends of the chain, not of its
largest piece. On each contig that gives up to two breakpoints, where shared
sequence meets the contig's own sequence:

  contig:  [ own flank ][======= shared =======][ own flank ]
                        ^ left breakpoint       ^ right breakpoint

Outputs (in --outdir):
  events.tsv       one row per region pair: shared interval and breakpoint/empty-site IDs on each contig
  breakpoints.tsv  one row per breakpoint: contig, position, side, junction window coordinates
  flanks.bed       the contig's own sequence next to each breakpoint (other regions removed);
                   its read depth sets the detection limit
  empty_sites.tsv  one row per shared segment with both breakpoints: the contig with the segment removed
  junctions.fa     junction windows (BP*) and empty-site sequences (ES*), for the second-pass remapping
  contigs.bed      every event contig's own sequence: the whole contig minus all of its regions and
                   shared segments; its depth and breadth say whether the contig itself is present
  summary.tsv      how many events were refined, chained or capped by the alignment window

See docs/features.md for what each file and column means.

All coordinates are 0-based, half-open. A breakpoint at position p lies between bases p-1 and p.
"""

import argparse
import os
import sys
from collections import namedtuple

import mappy
import pandas as pd
import pysam


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Build junction, flank and empty-site features for shared regions.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--catalogue", required=True, help="catalogue FASTA (indexed, .fai next to it)")
    parser.add_argument("--region-metadata", required=True, help="kairos_region_metadata.tsv")
    parser.add_argument("--region-overlaps", required=True, help="kairos_region_overlaps.tsv")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--window", type=int, default=5000,
                        help="bp either side of each region included in the pairwise alignment")
    parser.add_argument("--min-identity", type=float, default=0.95,
                        help="minimum identity (matches / alignment length) of the shared segment")
    parser.add_argument("--max-gap", type=int, default=1000,
                        help="largest unaligned stretch (bp, on either contig) bridged between two "
                             "collinear alignment hits of the shared segment")
    parser.add_argument("--max-indel", type=int, default=200,
                        help="largest difference between the two contigs' gaps when bridging hits; a "
                             "bigger difference is an insertion in one copy and ends the segment")
    parser.add_argument("--min-flank", type=int, default=200,
                        help="a breakpoint needs at least this much own sequence beyond it; "
                             "otherwise the segment is treated as reaching the contig end")
    parser.add_argument("--flank-len", type=int, default=1000,
                        help="length of own sequence next to each breakpoint used for flank depth")
    parser.add_argument("--junction-flank", type=int, default=500,
                        help="bp either side of the junction in junction windows and empty-site sequences")
    parser.add_argument("--snap", type=int, default=10,
                        help="breakpoints on the same contig and side within this distance are merged "
                             "(alignment ends vary by a few bp between partners)")
    return parser.parse_args(argv)


def load_regions(path):
    regions = pd.read_csv(path, sep="\t")
    # kairos-dd writes Prodigal's 1-based ORF starts into the BED start column
    regions["s0"] = regions["start"] - 1
    regions["e0"] = regions["stop"]
    return regions.set_index("region_idx")


def load_pairs(path):
    overlaps = pd.read_csv(path, sep="\t")
    pairs = overlaps[["region_idx_contig1", "region_idx_contig2"]].drop_duplicates()
    pairs = pairs[pairs["region_idx_contig1"] != pairs["region_idx_contig2"]]
    key = pairs.apply(lambda r: tuple(sorted(r)), axis=1)
    pairs = pd.DataFrame(key.drop_duplicates().tolist(), columns=["r1", "r2"])
    return pairs.sort_values(["r1", "r2"]).reset_index(drop=True)


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def subtract(start, end, intervals):
    """[start, end) minus a list of (s, e) intervals → list of (s, e)."""
    pieces = [(start, end)]
    for s, e in sorted(intervals):
        nxt = []
        for p0, p1 in pieces:
            if e <= p0 or s >= p1:
                nxt.append((p0, p1))
                continue
            if s > p0:
                nxt.append((p0, s))
            if e < p1:
                nxt.append((e, p1))
        pieces = nxt
    return pieces


# A gap-free stretch of one alignment (or a whole hit): coordinates as in mappy (r on contig 1's
# window, q on contig 2's window, forward strand), mlen matching bases, blen aligned columns.
Piece = namedtuple("Piece", "r_st r_en q_st q_en strand mlen blen")

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def split_hit(h, tseq, qseq, max_indel):
    """
    Split a minimap2 hit at every insertion or deletion longer than max_indel. asm5 aligns
    straight through a large insertion in one copy (e.g. 2996M1500I2006M); as one hit its
    identity drops below min_identity and the whole pair would be lost. The pieces are scored
    on their own (matches counted from the sequences) and chain_hits decides what to join.
    """
    q_fw = qseq[h.q_st:h.q_en]
    q = q_fw if h.strand == 1 else q_fw.translate(COMP)[::-1]
    pieces, r, qi = [], h.r_st, 0          # qi: offset along the aligned (oriented) query
    start = None

    def close(r_end, qi_end):
        if start is None or r_end <= start[0]:
            return
        r0, q0, m, b = start[0], start[1], start[2], start[3]
        if h.strand == 1:
            qs, qe = h.q_st + q0, h.q_st + qi_end
        else:
            qs, qe = h.q_en - qi_end, h.q_en - q0
        pieces.append(Piece(r0, r_end, qs, qe, h.strand, m, b))

    for n, op in h.cigar:
        if op in (0, 7, 8):                  # M / = / X
            if start is None:
                start = [r, qi, 0, 0]
            t_seg, q_seg = tseq[r:r + n].upper(), q[qi:qi + n].upper()
            start[2] += sum(x == y for x, y in zip(t_seg, q_seg))
            start[3] += n
            r, qi = r + n, qi + n
        elif op in (1, 2):                   # I (query only) / D (target only)
            if n > max_indel:
                close(r, qi)
                start = None
            elif start is not None:
                start[3] += n
            if op == 1:
                qi += n
            else:
                r += n
    close(r, qi)
    return pieces


def chain_gaps(a, b):
    """
    Gaps between consecutive same-strand hits a -> b (b later on contig 1): (gap on contig 1,
    gap on contig 2). Negative = the hits overlap. None if b does not move forward on both.
    On the reverse strand, contig 2 runs backwards as contig 1 runs forwards.
    """
    if b.r_st <= a.r_st or b.r_en <= a.r_en:
        return None
    if a.strand == 1:
        if b.q_st <= a.q_st or b.q_en <= a.q_en:
            return None
        return b.r_st - a.r_en, b.q_st - a.q_en
    if b.q_en >= a.q_en or b.q_st >= a.q_st:
        return None
    return b.r_st - a.r_en, a.q_st - b.q_en


def chain_hits(hits, max_gap, max_indel):
    """
    Collinear chains of hits (same strand, both contigs moving forward). Consecutive hits may be
    at most max_gap bp apart on either contig, and the two gaps may differ by at most max_indel
    bp. A divergent stretch inside the shared segment (similar gaps on both contigs) or a small
    indel is bridged; a larger insertion in one copy is a real structural difference and ends
    the chain. Returns one chain (list of hits) per end hit: the highest-scoring (aligned bp)
    chain ending there.
    """
    chains = []
    for strand in (1, -1):
        hs = sorted((h for h in hits if h.strand == strand), key=lambda h: (h.r_st, h.r_en))
        score, prev = [h.blen for h in hs], [None] * len(hs)
        for j, b in enumerate(hs):
            for i in range(j):
                g = chain_gaps(hs[i], b)
                if g is None:
                    continue
                gt, gq = g
                if gt > max_gap or gq > max_gap or abs(gt - gq) > max_indel:
                    continue
                # overlapping hits: do not count the overlap twice
                s = score[i] + b.blen - max(0, -min(gt, gq))
                if s > score[j]:
                    score[j], prev[j] = s, i
        for j in range(len(hs)):
            chain, k = [], j
            while k is not None:
                chain.append(hs[k])
                k = prev[k]
            chains.append((score[j], chain[::-1]))
    return chains


def best_hit(aligner, target, query, w1, w2, reg1, reg2, min_identity, max_gap=1000, max_indel=200):
    """
    Best collinear chain of alignments of region 2's window (query) onto region 1's window
    (target): hits are split at large indels (split_hit), pieces below min_identity are dropped, the rest chained (chain_hits), and the chain covering both regions
    best is kept. Returns a dict (contig-1 and contig-2 intervals in window coordinates, strand,
    identity over the chain, number of hits, largest gap) or None.
    """
    hits = [p for h in aligner.map(query) for p in split_hit(h, target, query, max_indel)]
    hits = [p for p in hits if p.blen > 0 and p.mlen / p.blen >= min_identity]
    best, best_key = None, None
    for score, chain in chain_hits(hits, max_gap, max_indel):
        r0, r1 = min(h.r_st for h in chain), max(h.r_en for h in chain)
        q0, q1 = min(h.q_st for h in chain), max(h.q_en for h in chain)
        o1 = overlap(w1 + r0, w1 + r1, *reg1)
        o2 = overlap(w2 + q0, w2 + q1, *reg2)
        if o1 == 0 or o2 == 0:
            continue
        key = (o1 + o2, score)
        if best_key is None or key > best_key:
            gaps = [chain_gaps(a, b) for a, b in zip(chain, chain[1:])]
            best_key = key
            best = {"r": (r0, r1), "q": (q0, q1), "strand": chain[0].strand,
                    "identity": sum(h.mlen for h in chain) / sum(h.blen for h in chain),
                    "n_hits": len(chain),
                    "max_gap": max([max(g) for g in gaps], default=0)}
    return best


class FeatureStore:
    """Deduplicates breakpoints and empty sites shared by several events."""

    def __init__(self, fasta, regions, contig_len, args):
        self.fa = fasta
        self.args = args
        self.contig_len = contig_len
        self.region_iv = regions.groupby("contig")[["s0", "e0"]].apply(
            lambda d: list(zip(d["s0"], d["e0"]))).to_dict()
        self.bp = {}       # (contig, pos, side) -> row
        self.bp_by_side = {}   # (contig, side) -> rows, for snapping
        self.es = {}       # (contig, start, end) -> row

    def breakpoint(self, contig, pos, side, shared):
        """
        side L: shared sequence starts at pos (own flank to the left); side R: it ends at pos.
        Returns the breakpoint row; an existing one within --snap bp is reused.
        """
        a = self.args
        near = [r for r in self.bp_by_side.get((contig, side), []) if abs(r["pos"] - pos) <= a.snap]
        if near:
            return min(near, key=lambda r: abs(r["pos"] - pos))
        L = self.contig_len[contig]
        if side == "L":
            f0, f1 = max(0, pos - a.flank_len), pos
        else:
            f0, f1 = pos, min(L, pos + a.flank_len)
        # own flank, minus any other region on this contig (those reads may map elsewhere)
        others = [iv for iv in self.region_iv.get(contig, []) if overlap(*iv, *shared) == 0]
        flanks = subtract(f0, f1, others)
        row = {
            "bp_id": f"BP{len(self.bp) + 1:07d}",
            "contig": contig, "pos": pos, "side": side,
            "window_start": max(0, pos - a.junction_flank),
            "window_end": min(L, pos + a.junction_flank),
            "flank_bp": sum(e - s for s, e in flanks),
            "_flanks": flanks,
        }
        self.bp[(contig, pos, side)] = row
        self.bp_by_side.setdefault((contig, side), []).append(row)
        return row

    def empty_site(self, contig, start, end):
        key = (contig, start, end)
        if key in self.es:
            return self.es[key]["es_id"]
        j = self.args.junction_flank
        L = self.contig_len[contig]
        left = (max(0, start - j), start)
        right = (end, min(L, end + j))
        row = {
            "es_id": f"ES{len(self.es) + 1:07d}",
            "contig": contig, "shared_start": start, "shared_end": end,
            "left_start": left[0], "right_end": right[1],
            "junction_pos": left[1] - left[0],   # position of the junction in the ES sequence
        }
        self.es[key] = row
        return row["es_id"]

    def contig_side(self, contig, s0, s1):
        """Breakpoints and empty site for a shared segment [s0, s1) on one contig."""
        L = self.contig_len[contig]
        mf = self.args.min_flank
        left = self.breakpoint(contig, s0, "L", (s0, s1)) if s0 >= mf else None
        right = self.breakpoint(contig, s1, "R", (s0, s1)) if L - s1 >= mf else None
        empty = self.empty_site(contig, left["pos"], right["pos"]) if left and right else ""
        return (left["bp_id"] if left else ""), (right["bp_id"] if right else ""), empty

    def write(self, outdir):
        bps = pd.DataFrame(self.bp.values(), columns=[
            "bp_id", "contig", "pos", "side", "window_start", "window_end", "flank_bp", "_flanks"])
        bps.drop(columns="_flanks").to_csv(os.path.join(outdir, "breakpoints.tsv"), sep="\t", index=False)
        with open(os.path.join(outdir, "flanks.bed"), "w") as out:
            for r in self.bp.values():
                for s, e in r["_flanks"]:
                    out.write(f"{r['contig']}\t{s}\t{e}\t{r['bp_id']}\n")
        es = pd.DataFrame(self.es.values(), columns=[
            "es_id", "contig", "shared_start", "shared_end", "left_start", "right_end", "junction_pos"])
        es.to_csv(os.path.join(outdir, "empty_sites.tsv"), sep="\t", index=False)
        with open(os.path.join(outdir, "junctions.fa"), "w") as out:
            for r in self.bp.values():
                seq = self.fa.fetch(r["contig"], r["window_start"], r["window_end"])
                out.write(f">{r['bp_id']}\n{seq}\n")
            for r in self.es.values():
                seq = (self.fa.fetch(r["contig"], r["left_start"], r["shared_start"]) +
                       self.fa.fetch(r["contig"], r["shared_end"], r["right_end"]))
                out.write(f">{r['es_id']}\n{seq}\n")


def summarise(events, store):
    """How well the alignment placed the segment ends (written to summary.tsv and the log)."""
    n = len(events)
    if n:
        ref = events["refined"].astype(bool)
        capped = (events["capped_1"].astype(str) != "") | (events["capped_2"].astype(str) != "")
        rows = [
            ("events", n, "region pairs"),
            ("refined", int(ref.sum()), "segment ends placed by alignment"),
            ("unrefined", int((~ref).sum()), "no alignment >= min_identity: ORF ends kept; left out of in situ calls by default"),
            ("chained", int((events["n_hits"] > 1).sum()), "segment joined from >1 collinear hit"),
            ("window_capped", int(capped.sum()), "a segment end sits on the alignment window edge: it may continue further (raise features.window)"),
            ("median_identity", round(float(events.loc[ref, "identity"].median()), 4) if ref.any() else "", "refined events"),
            ("median_shared_len", int(events["shared_len"].median()), "bp on contig 1"),
        ]
    else:
        rows = [("events", 0, "region pairs")]
    rows += [("breakpoints", len(store.bp), ""), ("empty_sites", len(store.es), "")]
    return pd.DataFrame([(m, str(v), t) for m, v, t in rows], columns=["metric", "value", "note"])


def write_contig_own(events, store, path):
    """BED of each event contig's own sequence: [0, L) minus every region and shared segment on it."""
    remove = {c: list(iv) for c, iv in store.region_iv.items()}
    for i in (1, 2):
        if events.empty:
            break
        for c, s, e in zip(events[f"contig_{i}"], events[f"shared_start_{i}"], events[f"shared_end_{i}"]):
            remove.setdefault(c, []).append((s, e))
    contigs = sorted(set(events[["contig_1", "contig_2"]].values.ravel())) if len(events) else []
    with open(path, "w") as out:
        for c in contigs:
            for s, e in subtract(0, store.contig_len[c], remove.get(c, [])):
                out.write(f"{c}\t{s}\t{e}\n")


def capped_sides(seg, win, contig_len, tol):
    """
    Ends of a shared segment that sit on the edge of the alignment window rather than where the
    contigs stop matching: 'L', 'R', 'LR' or ''. A window edge at the contig end does not count
    (the segment really reaches the contig end there).
    """
    out = ""
    if win[0] > 0 and seg[0] - win[0] <= tol:
        out += "L"
    if win[1] < contig_len and win[1] - seg[1] <= tol:
        out += "R"
    return out


def build_events(pairs, regions, fasta, store, args):
    events = []
    aligner, aligner_region, w1, w1_end = None, None, 0, 0
    for i, (r1, r2) in enumerate(pairs.itertuples(index=False), start=1):
        g1, g2 = regions.loc[r1], regions.loc[r2]
        c1, c2 = g1["contig"], g2["contig"]
        reg1, reg2 = (g1["s0"], g1["e0"]), (g2["s0"], g2["e0"])
        if aligner_region != r1:   # pairs are sorted by r1, so each target is indexed once
            w1 = max(0, reg1[0] - args.window)
            w1_end = min(store.contig_len[c1], reg1[1] + args.window)
            seq1 = fasta.fetch(c1, w1, w1_end)
            aligner = mappy.Aligner(seq=seq1, preset="asm5")
            aligner_region = r1
        w2 = max(0, reg2[0] - args.window)
        w2_end = min(store.contig_len[c2], reg2[1] + args.window)
        seq2 = fasta.fetch(c2, w2, w2_end)
        h = best_hit(aligner, seq1, seq2, w1, w2, reg1, reg2, args.min_identity,
                     args.max_gap, args.max_indel)

        if h is not None:
            sh1 = (w1 + h["r"][0], w1 + h["r"][1])
            sh2 = (w2 + h["q"][0], w2 + h["q"][1])
            strand, identity, refined = h["strand"], round(h["identity"], 4), True
            n_hits, max_gap = h["n_hits"], h["max_gap"]
            cap1 = capped_sides(sh1, (w1, w1_end), store.contig_len[c1], args.snap)
            cap2 = capped_sides(sh2, (w2, w2_end), store.contig_len[c2], args.snap)
        else:
            # no alignment passing the filters: keep the ORF-based region coordinates. Their ends
            # are ORF boundaries, usually inside the shared sequence, so the call stage leaves
            # these events out unless call.unrefined: keep.
            sh1, sh2, strand, identity, refined = reg1, reg2, 0, float("nan"), False
            n_hits, max_gap, cap1, cap2 = 0, 0, "", ""

        side1 = store.contig_side(c1, *sh1)
        side2 = store.contig_side(c2, *sh2)
        events.append({
            "event_id": f"EV{i:07d}",
            "region_idx_1": r1, "contig_1": c1, "shared_start_1": sh1[0], "shared_end_1": sh1[1],
            "bp_left_1": side1[0], "bp_right_1": side1[1], "empty_site_1": side1[2],
            "region_idx_2": r2, "contig_2": c2, "shared_start_2": sh2[0], "shared_end_2": sh2[1],
            "bp_left_2": side2[0], "bp_right_2": side2[1], "empty_site_2": side2[2],
            "strand": strand, "identity": identity, "shared_len": sh1[1] - sh1[0],
            "refined": refined, "n_hits": n_hits, "max_gap": max_gap,
            "capped_1": cap1, "capped_2": cap2,
            "region_type_1": g1.get("region_type", ""), "region_type_2": g2.get("region_type", ""),
        })
    return pd.DataFrame(events)


def main(argv=None):
    args = parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)

    regions = load_regions(args.region_metadata)
    pairs = load_pairs(args.region_overlaps)
    fasta = pysam.FastaFile(args.catalogue)
    contig_len = dict(zip(fasta.references, fasta.lengths))
    print(f"{len(regions)} regions, {len(pairs)} region pairs", file=sys.stderr)

    store = FeatureStore(fasta, regions, contig_len, args)
    events = build_events(pairs, regions, fasta, store, args)
    if events.empty:
        events = pd.DataFrame(columns=[
            "event_id", "region_idx_1", "contig_1", "shared_start_1", "shared_end_1",
            "bp_left_1", "bp_right_1", "empty_site_1", "region_idx_2", "contig_2",
            "shared_start_2", "shared_end_2", "bp_left_2", "bp_right_2", "empty_site_2",
            "strand", "identity", "shared_len", "refined", "n_hits", "max_gap", "capped_1", "capped_2",
            "region_type_1", "region_type_2"])
    events.to_csv(os.path.join(args.outdir, "events.tsv"), sep="\t", index=False)
    store.write(args.outdir)
    write_contig_own(events, store, os.path.join(args.outdir, "contigs.bed"))

    summary = summarise(events, store)
    summary.to_csv(os.path.join(args.outdir, "summary.tsv"), sep="\t", index=False)
    for r in summary.itertuples(index=False):
        print(f"{r.metric}\t{r.value}\t{r.note}", file=sys.stderr)


if __name__ == "__main__":
    main()
