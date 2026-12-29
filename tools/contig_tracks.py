#!/usr/bin/env python3
"""
kairos contig-tracks | everything the run knows about a set of contigs, as one small JSON bundle

A contig-centric companion to tools/breakpoint_view.py (which is event-centric and draws reads).
This gathers, per contig and over the whole series, the tracks you would want side by side in a
browser:

  structure   contig length, GC in windows, the regions detect predicted (kairos_region_metadata),
              the HGT level get_hgt gave each region (criteria 2) and its hgt_group, the refined
              shared segments from events.tsv, their breakpoints, and the junction class each
              breakpoint belongs to (unique / shared / repeat)
  annotation  every CARD hit on the contig with its ORF coordinates, the target gene flagged
  depth       per sample, binned mean depth from the assess BAM at MAPQ >= --min-mapq and at any
              MAPQ (the gap between them is reads tied with another catalogue copy), plus the
              contig_counts row (own-sequence depth and breadth)
  junctions   per sample, the counted evidence at each breakpoint (span, bridge, flank_depth,
              window_reads, window_reads_tied) and at each empty site (empty_split, empty_pairs,
              empty_remap, empty)
  time course the aligner-free class series, if --timecourse is given: for every junction class
              of this contig's breakpoints, reads matching its k-mers in each sample, with the
              reads searched, so a rate can be formed
  calls       the states.tsv rows of each segment, and any insitu_events.tsv row touching it

CONTIG SELECTION IS FROM THE RUN'S OWN ANNOTATION, not from any published contig list: contigs
carrying an ORF whose CARD hit matches --gene (the carriers), plus every contig sharing a refined
segment that contains such an ORF (the partners, i.e. the other side of a possible transfer).
Carriers with the most element events come first, then their partners; --max-contigs caps it and
the bundle records how many were left out.

The bundle is meant to travel off the cluster: no read-level detail, depths binned, floats
rounded. Expect a few MB. Nothing is filtered on evidence -- a contig with no reads anywhere is
still in it, which is the point when the question is whether anything arrived.

    python tools/contig_tracks.py \\
        --detect results/detect/sbr_greedy \\
        --features results/detect/sbr_greedy.features \\
        --samples benchmarks/sbr_deep/samples.tsv \\
        --assess-dir results/assess \\
        --call-dir results/call_deep_final \\
        --timecourse results/class_timecourse_myxo \\
        --gene mphA --out mpha_tracks.json
"""

import argparse
import json
import os
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

RANK_ORDER = ["d", "p", "c", "o", "f", "g", "s"]
RANK_NAME = {"d": "domain", "p": "phylum", "c": "class", "o": "order",
             "f": "family", "g": "genus", "s": "species"}


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--detect", required=True,
                   help="detect prefix, e.g. results/detect/sbr_greedy (reads .fa, .fa.fai, "
                        "-card.tsv, .ffn_coords.tsv, .kairos_region_metadata.tsv, .hgt/, "
                        ".assignRes2.tsv -- each optional except .fa.fai)")
    p.add_argument("--features", default="", help="<detect>.features (default: <detect>.features)")
    p.add_argument("--fasta", default="", help="catalogue FASTA (default: <detect>.fa), for GC")
    p.add_argument("--samples", required=True, help="sample sheet (sample, timepoint, compartment)")
    p.add_argument("--assess-dir", default="results/assess")
    p.add_argument("--call-dir", default="", help="call dir with states.tsv, segments.tsv, insitu_events.tsv")
    p.add_argument("--timecourse", default="", help="class time-course OUT dir (patterns.tsv, counts/)")
    p.add_argument("--gene", default="mphA", help="regex matched against CARD gene names, case-insensitive")
    p.add_argument("--contigs", default="", help="comma-separated contigs, or a file of them: "
                                                 "use instead of --gene selection")
    p.add_argument("--max-contigs", type=int, default=40)
    p.add_argument("--bins", type=int, default=300, help="depth and GC bins per contig")
    p.add_argument("--gc-window", type=int, default=0,
                   help="GC window in bp; 0 uses the same bins as depth")
    p.add_argument("--min-mapq", type=int, default=20, help="the 'confident' depth track")
    p.add_argument("--max-depth-reads", type=int, default=3_000_000,
                   help="stop binning a contig's depth after this many reads, and say so")
    p.add_argument("--exclude", default="",
                   help="sample names to leave out, comma or space separated (mirrors the "
                        "time course's EXCLUDE); they are recorded as excluded, not dropped silently")
    p.add_argument("--observed", default="",
                   help="compartments where a recipient is looked for, comma separated "
                        "(the call's --observed; empty = every compartment)")
    p.add_argument("--prior", default="",
                   help="compartments that count as having seen a segment (empty = every one)")
    p.add_argument("--compare-call-dir", default="",
                   help="a second call dir (e.g. the block_absent companion run): every segment "
                        "also carries its states and verdict from there, and cmp_differs")
    p.add_argument("--min-boundaries", type=int, default=2,
                   help="the call's call.min_boundaries, to say when a segment cannot be present")
    p.add_argument("--min-reads", type=int, default=2, help="the call's call.min_reads (k)")
    p.add_argument("--no-depth", action="store_true", help="skip the BAMs entirely")
    p.add_argument("--out", required=True)
    return p.parse_args(argv)


# ── small readers ────────────────────────────────────────────────────────────────────────────

def read_tsv(path, **kw):
    """A TSV if it is there, an empty frame if it is not."""
    if path and os.path.exists(path):
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, **kw)
    return pd.DataFrame()


def warn(msg):
    print(msg, file=sys.stderr)


def read_fai(path):
    t = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], names=["contig", "len"],
                    dtype={0: str, 1: int})
    return dict(zip(t["contig"], t["len"]))


def gene_name(stitle):
    """The gene out of a CARD subject title, e.g. gb|AAA|ARO:3000001|mphA [E. coli] -> mphA."""
    s = stitle.split("|")[-1] if "|" in stitle else stitle
    return s.split("[")[0].strip().split()[0] if s.strip() else stitle


def read_orf_coords(path):
    """<detect>.ffn_coords.tsv -> orf_id -> (contig, start, end, strand). Prodigal's own fields."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or not f[1].strip().lstrip("-").isdigit():
                continue                                  # a header line, or something else
            orf = f[0].split()[0]
            out[orf] = (orf.rsplit("_", 1)[0], int(f[1]), int(f[2]), f[3].strip())
    return out


def read_card(path, orfs):
    """CARD diamond hits -> list of dicts with coordinates where the ORF table has them."""
    hits = []
    if not path or not os.path.exists(path):
        return hits
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            orf = f[0].split()[0]
            c = orfs.get(orf)
            if c is None:
                continue                                  # cannot be placed without coordinates
            contig, s, e, strand = c
            hits.append({"orf": orf, "contig": contig, "start": min(s, e), "end": max(s, e),
                         "strand": strand, "gene": gene_name(f[1]),
                         "pident": round(float(f[2]), 1)})
    return hits


def read_lineages(path, contigs):
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f and f[0] in contigs:
                out[f[0]] = f[-1]
    return out


def read_hgt_levels(hgt_dir, cat):
    """get_hgt criteria 2: per region pair, the finest rank they are discordant at; and groups.

    Returns (pair_rank, group_of): pair_rank[(r1, r2)] = 'genus', group_of[region_idx] = (id, size).
    Criterion 2 is detect's own HGT call for a pair of contigs, so this is what 'kairos detect
    said about this region' means on the figure.
    """
    pair_rank, group_of = {}, {}
    if not hgt_dir or not os.path.isdir(hgt_dir):
        return pair_rank, group_of
    for r in RANK_ORDER:                                   # domain .. species, finest wins
        t = read_tsv(os.path.join(hgt_dir, f"{cat}.{r}HGT2.tsv"))
        if t.empty or "region_idx_contig1" not in t.columns:
            continue
        for a, b in zip(t["region_idx_contig1"], t["region_idx_contig2"]):
            pair_rank[tuple(sorted((a, b)))] = RANK_NAME[r]
    g = read_tsv(os.path.join(hgt_dir, f"{cat}.hgt_groups.tsv"))
    if not g.empty and "region_idx" in g.columns:
        for r in g.itertuples():
            group_of[r.region_idx] = (getattr(r, "hgt_group_id", ""),
                                      getattr(r, "hgt_group_size", ""))
    return pair_rank, group_of


# ── selection ────────────────────────────────────────────────────────────────────────────────

def select_contigs(args, ev, card_hits):
    """Carriers of the target gene, then the partners sharing the segment that carries it.

    An event counts as an *element event* only when a matching ORF lies inside the refined
    shared segment on the carrier's side: a gene elsewhere on the contig says nothing about
    what that segment moved.
    """
    if args.contigs:
        raw = (open(args.contigs).read() if os.path.exists(args.contigs) else args.contigs)
        names = [x for x in re.split(r"[,\s]+", raw) if x]
        return names[:args.max_contigs], {}, {"mode": "given", "n_given": len(names)}

    pat = re.compile(args.gene, re.I)
    target = [h for h in card_hits if pat.search(h["gene"])]
    by_contig = defaultdict(list)
    for h in target:
        by_contig[h["contig"]].append(h)
    carriers = set(by_contig)

    element_events = defaultdict(list)                     # contig -> event_ids that carry it
    partners = defaultdict(set)
    for e in ev.itertuples():
        for i, j in (("1", "2"), ("2", "1")):
            c = getattr(e, f"contig_{i}")
            if c not in carriers:
                continue
            s0, s1 = int(getattr(e, f"shared_start_{i}")), int(getattr(e, f"shared_end_{i}"))
            if not any(h["start"] < s1 and h["end"] > s0 for h in by_contig[c]):
                continue                                   # the gene is not in this segment
            other = getattr(e, f"contig_{j}")
            element_events[c].append(e.event_id)
            element_events[other].append(e.event_id)
            partners[c].add(other)

    rank = sorted(carriers, key=lambda c: (-len(partners[c]), -len(by_contig[c]), c))
    chosen = list(rank)
    for c in rank:                                         # each carrier's partners after it
        for o in sorted(partners[c]):
            if o not in chosen:
                chosen.append(o)

    info = {"mode": "gene", "gene": args.gene,
            "n_gene_hits": len(target), "n_carriers": len(carriers),
            "n_carriers_with_element_event": sum(1 for c in carriers if element_events.get(c)),
            "n_partners": len({o for v in partners.values() for o in v} - carriers),
            "n_selected": len(chosen), "n_shown": min(len(chosen), args.max_contigs)}
    return chosen[:args.max_contigs], {c: sorted(set(v)) for c, v in element_events.items()}, info


# ── per-contig tracks ────────────────────────────────────────────────────────────────────────

def gc_track(seq, nbins):
    a = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    gc = np.isin(a, [ord("G"), ord("C")])
    acgt = gc | np.isin(a, [ord("A"), ord("T")])
    edges = np.linspace(0, len(a), min(nbins, len(a)) + 1).astype(int)
    out = []
    for i in range(len(edges) - 1):
        s, e = edges[i], edges[i + 1]
        n = int(acgt[s:e].sum())
        out.append(round(float(gc[s:e].sum()) / n, 3) if n else None)
    return out


def depth_track(bam, contig, length, nbins, min_mapq, max_reads):
    """Binned mean depth at MAPQ >= min_mapq (hi) and at any MAPQ (all), primary reads only."""
    hi = np.zeros(length + 1, np.int32)
    lo = np.zeros(length + 1, np.int32)
    n, capped = 0, False
    for r in bam.fetch(contig):
        if r.is_unmapped or r.is_secondary or r.is_duplicate or r.is_qcfail or r.is_supplementary:
            continue
        n += 1
        if n > max_reads:
            capped = True
            break
        for s, e in r.get_blocks():
            s, e = max(s, 0), min(e, length)
            if e <= s:
                continue
            lo[s] += 1
            lo[e] -= 1
            if r.mapping_quality >= min_mapq:
                hi[s] += 1
                hi[e] -= 1
    hi, lo = np.cumsum(hi)[:length], np.cumsum(lo)[:length]
    edges = np.linspace(0, length, min(nbins, length) + 1).astype(int)
    f = lambda a: [round(float(a[edges[i]:edges[i + 1]].mean()), 2)
                   if edges[i + 1] > edges[i] else 0.0 for i in range(len(edges) - 1)]
    return {"hi": f(hi), "all": f(lo), "reads": n, "capped": capped}




# ── why a segment is not an in situ event ────────────────────────────────────────────────────

def load_call(call_dir, cset):
    """segments, states, events and exclusions of one call dir, for the given contigs.

    Returns ({(event_id, contig): segment_id}, {segment_id: [state rows]}, events, exclusions).
    An empty call_dir gives four empties, so a caller can read a second dir unconditionally."""
    seg_of, states, insitu, excluded_events = {}, {}, [], []
    if not call_dir:
        return seg_of, states, insitu, excluded_events
    sg = read_tsv(os.path.join(call_dir, "segments.tsv"))
    if not sg.empty:
        sg = sg[sg["contig"].isin(cset)]
        for r in sg.itertuples():
            for x in str(r.events).split(";"):
                seg_of[(x, r.contig)] = r.segment_id
    want = set(seg_of.values())
    path = os.path.join(call_dir, "states.tsv")
    if want and os.path.exists(path):
        # n_span_own / n_span_class / junction_loci are what tells a segment's own reads from the
        # reads its junction class holds across every locus that shares it. Without them two call
        # dirs can disagree on every segment and the bundle cannot say why: under
        # shared_junction: pool the class count replaces the segment's own span, so a shared
        # junction can be present from the first timepoint on reads that belong to any locus in
        # the class, while under block_absent the same segment is never present at all.
        keep = ["segment_id", "timepoint", "compartment", "state", "n", "n_left", "n_right",
                "boundaries", "n_breakpoints", "lam", "p_miss", "contig_state",
                "contig_depth", "contig_breadth", "empty", "samples",
                "n_span", "n_span_own", "n_span_class", "junction_loci"]
        parts = []
        for ch in pd.read_csv(path, sep="\t", chunksize=1_000_000, dtype=str,
                              keep_default_na=False):
            parts.append(ch.loc[ch["segment_id"].isin(want),
                                [k for k in keep if k in ch.columns]])
        st = pd.concat(parts) if parts else pd.DataFrame()
        if not st.empty:
            states = {s: g.drop(columns="segment_id").to_dict("records")
                      for s, g in st.groupby("segment_id")}

    def touching(df):
        if df.empty:
            return []
        cols = [c for c in df.columns
                if "contig" in c or "segment" in c or "recipient" in c or "donor" in c]
        m = pd.Series(False, index=df.index)
        for c in cols:
            m |= df[c].isin(cset)
        return df[m].to_dict("records")

    insitu = touching(read_tsv(os.path.join(call_dir, "insitu_events.tsv")))
    excluded_events = touching(read_tsv(os.path.join(call_dir, "insitu_excluded.tsv")))
    return seg_of, states, insitu, excluded_events


def segment_verdict(rows, observed, prior, donor_rows=None, min_boundaries=2, min_reads=2):
    """Replay insitu.py's recipient gates against one segment's states.tsv rows.

    insitu.py reports what it called; the question a figure gets asked is why a contig that
    looks like a plausible recipient was not called, and that answer is only implicit in
    states.tsv. The gates are Group.recipient_new's, in its order: ever present; first seen
    after the first prior observation; not present earlier in a prior compartment; present in
    the observed compartment and nowhere else that day. Then the donor must have been seen
    before (directed) or appear alongside (unresolved).

    Returns {verdict, reason, detail}. verdict is one of candidate / blocked / no_evidence.
    """
    def num(r, key, default=0.0):
        try:
            return float(r.get(key, ""))
        except (TypeError, ValueError):
            return default

    def tied(r):
        """This row's evidence is the junction class's, not this segment's own."""
        return (num(r, "junction_loci", 1) > 1
                and num(r, "n_span_own") < min_reads <= num(r, "n_span_class"))

    obs_rows = [r for r in rows if r.get("timepoint")]
    if not obs_rows:
        return {"verdict": "no_evidence", "reason": "no states",
                "detail": "the call wrote no row for this segment"}
    comps = {r.get("compartment", "") for r in obs_rows}
    observed = (set(observed) & comps) or comps
    prior = (set(prior) & comps) or comps

    present = {(r["timepoint"], r.get("compartment", "")) for r in obs_rows
               if r.get("state") == "present"}
    times = sorted({r["timepoint"] for r in obs_rows})
    prior_times = sorted({r["timepoint"] for r in obs_rows if r.get("compartment", "") in prior})

    if not present:
        states = [r.get("state") for r in obs_rows]
        n_und = sum(1 for x in states if x == "undetermined")
        # A segment whose region runs off the end of its contig has one breakpoint, and
        # detect_state's `strict` needs n_breakpoints >= min_boundaries, so it is capped at
        # partial however many junction reads arrive. insitu only ever looks at `present`, so
        # such a segment cannot be called whatever the evidence does. Say that, rather than
        # reporting it as an absence of evidence.
        nbp = max((int(r["n_breakpoints"]) for r in obs_rows
                   if str(r.get("n_breakpoints", "")).isdigit()), default=0)
        got = [r for r in obs_rows
               if str(r.get("n", "")).isdigit() and int(r["n"]) >= min_reads]
        if 0 < nbp < min_boundaries and got:
            seen = ", ".join(f"{r['timepoint']} {r.get('compartment','')} n={r['n']}"
                             for r in got)
            was_absent = [r for r in obs_rows if r.get("state") == "absent"]
            lead = (f"confidently absent at {', '.join(r['timepoint'] for r in was_absent)}, then "
                    if was_absent else "")
            return {"verdict": "blocked", "reason": f"only {nbp} breakpoint, capped at partial",
                    "detail": f"{lead}{seen}. A segment needs {min_boundaries} breakpoints to be "
                              f"called present, and this region runs to the contig's edge, so it "
                              f"has one. The call never reaches the in situ step."}
        tail = (f"; {n_und} undetermined (too shallow to tell)" if n_und else "")
        # Under block_absent a shared junction's class reads only block absent: they never make
        # the segment present, however many there are. That is not an absence of evidence -- the
        # junction is plainly in the sample -- it is evidence that cannot be attributed to this
        # contig's copy. Saying "never present" alone invites reading it as the element's absence.
        cls = [r for r in obs_rows if tied(r)]
        if cls:
            best = max(cls, key=lambda r: num(r, "n_span_class"))
            return {"verdict": "no_evidence", "reason": "never present on its own reads",
                    "detail": f"{len(obs_rows)} observations, none present{tail}. At "
                              f"{best['timepoint']} {best.get('compartment', '')} the junction "
                              f"class carries {int(num(best, 'n_span_class'))} reads over "
                              f"{int(num(best, 'junction_loci'))} loci while this segment's own "
                              f"count is {int(num(best, 'n_span_own'))}: the junction is in the "
                              f"sample, this contig's copy of it is not distinguishable. Under "
                              f"shared_junction: pool the same rows read as present."}
        return {"verdict": "no_evidence", "reason": "never present",
                "detail": f"{len(obs_rows)} observations, none present{tail}"}

    t = min(tt for tt, _ in present)
    if not prior_times or t <= prior_times[0]:
        base = (f"first seen at {t}, the earliest observation there is. An arrival needs an "
                f"earlier timepoint to have been without it.")
        # With shared_junction: pool the class count replaces the segment's own span, so the
        # first-timepoint presence that blocks the arrival can rest entirely on reads that belong
        # to any locus in the class. The block is then a property of the rule set, not of the
        # contig: the companion block_absent call has the same rows as never present.
        first = [r for r in obs_rows if r["timepoint"] == t and r.get("state") == "present"]
        if first and all(tied(r) for r in first):
            r = first[0]
            return {"verdict": "blocked", "reason": "present at the first timepoint, on tied reads",
                    "detail": base + f" That presence is the junction class's: "
                                     f"{int(num(r, 'n_span_class'))} reads over "
                                     f"{int(num(r, 'junction_loci'))} loci against "
                                     f"{int(num(r, 'n_span_own'))} of this segment's own, so it "
                                     f"says the junction was in the community at {t}, not that "
                                     f"this contig carried it."}
        return {"verdict": "blocked", "reason": "present at the first timepoint", "detail": base}
    earlier = sorted({f"{tt} {ff}" for tt, ff in present if tt < t and ff in prior})
    if earlier:
        return {"verdict": "blocked", "reason": "seen earlier",
                "detail": f"present at {', '.join(earlier)}, before {t}"}

    here = [f for f in sorted(observed) if (t, f) in present]
    if not here:
        where = sorted({ff for tt, ff in present if tt == t})
        return {"verdict": "blocked", "reason": "not in the observed compartment",
                "detail": f"first present at {t} in {', '.join(where)}, and a recipient is "
                          f"looked for in {', '.join(sorted(observed))}"}
    for f in here:
        others = sorted({ff for tt, ff in present if tt == t and ff in prior and ff != f})
        if not others:
            prev_t = max(tt for tt in prior_times if tt < t)
            prev = [r for r in obs_rows if r["timepoint"] == prev_t
                    and r.get("compartment", "") in prior]
            prev_state = ("partial" if any(r.get("state") == "partial" for r in prev) else
                          "absent" if any(r.get("state") == "absent" for r in prev) else
                          "undetermined" if prev else "not observed")
            lam = max([float(r["lam"]) for r in prev
                       if str(r.get("lam", "")).replace(".", "", 1).replace("-", "", 1).isdigit()],
                      default=None)
            tier = "A" if prev_state == "absent" else "B"
            d = (f"present at {t} in {f}, {prev_state} at {prev_t}"
                 + (f" (\u03bb {lam:.2f})" if lam is not None else "")
                 + f", so tier {tier} if a donor supports it")
            # A candidate that passes only because pooling credited it the class's reads is a
            # candidate for the class, not for this contig: the arrival may be any locus that
            # shares the junction. Say so here rather than let the gates imply the contig.
            arr = [r for r in obs_rows if r["timepoint"] == t
                   and r.get("compartment", "") == f and r.get("state") == "present"]
            if arr and all(tied(r) for r in arr):
                r = arr[0]
                d += (f" -- but the arrival is the junction class's: "
                      f"{int(num(r, 'n_span_class'))} reads over "
                      f"{int(num(r, 'junction_loci'))} loci against "
                      f"{int(num(r, 'n_span_own'))} of its own, so any locus in the class could "
                      f"be the one that arrived")
            if donor_rows is not None:
                dpres = {(r["timepoint"], r.get("compartment", "")) for r in donor_rows
                         if r.get("state") == "present"}
                before = sorted({f"{tt} {ff}" for tt, ff in dpres if tt < t and ff in prior})
                if before:
                    return {"verdict": "candidate", "reason": "recipient gates pass",
                            "detail": d + f"; donor present at {', '.join(before)} (directed)"}
                if any(tt == t for tt, _ in dpres):
                    return {"verdict": "candidate", "reason": "recipient gates pass",
                            "detail": d + "; donor appears the same day (unresolved direction)"}
                return {"verdict": "blocked", "reason": "no donor evidence",
                        "detail": d + "; but the partner segment was never present earlier or "
                                      "that day, so there is no direction to give"}
            return {"verdict": "candidate", "reason": "recipient gates pass",
                    "detail": d + "; donor side is not in this bundle"}
    f = here[0]
    others = sorted({ff for tt, ff in present if tt == t and ff in prior and ff != f})
    return {"verdict": "blocked", "reason": "same day in another compartment",
            "detail": f"present at {t} in {f} and in {', '.join(others)} the same day, so an "
                      f"import cannot be told from a transfer"}

def main(argv=None):
    args = parse_args(argv)
    det = args.detect
    cat = os.path.basename(det)
    fd = args.features or f"{det}.features"
    fasta = args.fasta or f"{det}.fa"

    ev = read_tsv(os.path.join(fd, "events.tsv"))
    if ev.empty:
        sys.exit(f"no events.tsv under {fd}")
    bps = read_tsv(os.path.join(fd, "breakpoints.tsv"))
    bps = bps.set_index("bp_id") if not bps.empty else bps
    clen = read_fai(f"{det}.fa.fai")

    orfs = read_orf_coords(f"{det}.ffn_coords.tsv")
    card = read_card(f"{det}-card.tsv", orfs)
    if not card and not args.contigs:
        sys.exit(f"no placeable CARD hits ({det}-card.tsv + {det}.ffn_coords.tsv): "
                 f"selection by --gene needs both; pass --contigs to choose by name instead")

    contigs, element_events, sel_info = select_contigs(args, ev, card)
    if not contigs:
        sys.exit(f"nothing matched --gene {args.gene}")
    cset = set(contigs)
    warn(f"selection: {json.dumps(sel_info)}")
    warn(f"{len(contigs)} contigs: {', '.join(contigs[:6])}{' ...' if len(contigs) > 6 else ''}")

    # ── static context ───────────────────────────────────────────────────────────────────────
    regions = read_tsv(f"{det}.kairos_region_metadata.tsv")
    if not regions.empty:
        regions = regions[regions["contig"].isin(cset)]
    pair_rank, group_of = read_hgt_levels(f"{det}.hgt", cat)
    lineage = read_lineages(f"{det}.assignRes2.tsv", cset)
    # Only the selected contigs' breakpoints: keyed on every breakpoint in the run, this set
    # became the whole catalogue's junction classes, and the time course below then carried a
    # series for each of them.
    bp_ids = set(bps.index[bps["contig"].isin(cset)]) if not bps.empty else set()
    jc = read_tsv(os.path.join(fd, "junction_classes.tsv"))
    jc_of = {}
    if not jc.empty and "bp_id" in jc.columns:
        jc_of = {r.bp_id: {"junction_class": r.junction_class, "status": r.status,
                           "n_loci": r.n_loci, "n_contigs": r.n_contigs, "n_bps": r.n_bps}
                 for r in jc.itertuples() if r.bp_id in bp_ids}

    evs = ev[ev["contig_1"].isin(cset) | ev["contig_2"].isin(cset)]
    seg_of, states, insitu, excluded_events = load_call(args.call_dir, cset)
    seg_of2, states2, insitu2, excluded2 = load_call(args.compare_call_dir, cset)
    if args.compare_call_dir and not states2:
        warn(f"--compare-call-dir {args.compare_call_dir} gave no states for these contigs; "
             "is it the right dir, and has its states.tsv been written?")

    # ── samples ──────────────────────────────────────────────────────────────────────────────
    sheet = read_tsv(args.samples)
    if sheet.empty:
        sys.exit(f"no sample sheet at {args.samples}")
    excluded = {x for x in re.split(r"[,\s]+", args.exclude) if x}
    for c in ("timepoint", "compartment"):
        if c not in sheet.columns:
            sheet[c] = ""
    sheet = sheet.sort_values(["timepoint", "compartment", "sample"])
    # The series the class time course counts and the libraries assess aligned are different
    # sheets with different names (SBR_* against DEEP_*). An --exclude naming one of them
    # silently matches nothing in the other, so say which list each name was found in.
    unmatched = excluded - set(sheet["sample"])
    if unmatched:
        warn(f"--exclude: {len(unmatched)} name(s) not in {args.samples}: "
             f"{', '.join(sorted(unmatched))}")
        if args.timecourse:
            warn("  (checked against the time course's own sheet below)")
        else:
            warn("  nothing was excluded for them; is this the right sample sheet?")

    bams = {}
    if not args.no_depth:
        import pysam
        for s in sheet["sample"]:
            if s in excluded:
                continue
            p = os.path.join(args.assess_dir, s, f"{s}.bam")
            if os.path.exists(p):
                bams[s] = pysam.AlignmentFile(p)

    # counted evidence per sample, restricted to this contig set
    es_ids = {x for c in ("empty_site_1", "empty_site_2") if c in evs.columns
              for x in evs[c] if x}
    counts = {}
    for s in sheet["sample"]:
        if s in excluded:
            continue
        d = os.path.join(args.assess_dir, s)
        bc = read_tsv(os.path.join(d, f"{s}.breakpoint_counts.tsv"))
        ec = read_tsv(os.path.join(d, f"{s}.empty_site_counts.tsv"))
        cc = read_tsv(os.path.join(d, f"{s}.contig_counts.tsv"))
        counts[s] = {
            "bp": ({r["bp_id"]: {k: v for k, v in r.items() if k != "bp_id"}
                    for r in bc[bc["bp_id"].isin(bp_ids)].to_dict("records")} if not bc.empty else {}),
            "es": ({r["es_id"]: {k: v for k, v in r.items() if k != "es_id"}
                    for r in ec[ec["es_id"].isin(es_ids)].to_dict("records")} if not ec.empty else {}),
            "contig": ({r["contig"]: {k: v for k, v in r.items() if k != "contig"}
                        for r in cc[cc["contig"].isin(cset)].to_dict("records")} if not cc.empty else {}),
        }

    all_comp = {x for x in sheet["compartment"] if x}
    observed = [x for x in re.split(r"[,\s]+", args.observed) if x] or sorted(all_comp)
    prior = [x for x in re.split(r"[,\s]+", args.prior) if x] or sorted(all_comp)
    warn(f"recipients looked for in {', '.join(observed)}; "
         f"seen-before counts in {', '.join(prior)}")

    samples = []
    for r in sheet.itertuples():
        samples.append({"sample": r.sample, "timepoint": r.timepoint,
                        "compartment": r.compartment,
                        "group": getattr(r, "group", ""), "read_type": getattr(r, "read_type", ""),
                        "excluded": r.sample in excluded,
                        "has_bam": r.sample in bams,
                        "has_counts": bool(counts.get(r.sample, {}).get("contig"))})
    warn(f"{len(samples)} samples in the sheet; {len(bams)} with a BAM; "
         f"{len(excluded)} excluded by --exclude")

    # ── the aligner-free class time course ───────────────────────────────────────────────────
    timecourse = {}
    if args.timecourse:
        pat = read_tsv(os.path.join(args.timecourse, "patterns.tsv"))
        classes_here = {v["junction_class"] for v in jc_of.values()}
        if not pat.empty and "junction_class" in pat.columns:
            in_run = set(pat["junction_class"])
            classes_here &= in_run
            timecourse["classes_in_run"] = len(in_run)
        # $OUT/samples.tsv is the series the run actually counted: EXCLUDE has already been
        # applied to it, and it carries the timepoint and compartment, which the file names do
        # not. Order the series by it, not alphabetically. counts/ can still hold a file for an
        # excluded sample (class_timecourse.sh warns about exactly this), so a counts file with
        # no row in the sheet is dropped here too, and named.
        tc_sheet = read_tsv(os.path.join(args.timecourse, "samples.tsv"))
        order, meta_of = [], {}
        if not tc_sheet.empty and "sample" in tc_sheet.columns:
            for c in ("timepoint", "compartment"):
                if c not in tc_sheet.columns:
                    tc_sheet[c] = ""
            tc_sheet = tc_sheet.sort_values(["timepoint", "compartment", "sample"])
            order = list(tc_sheet["sample"])
            meta_of = {r.sample: {"timepoint": r.timepoint, "compartment": r.compartment}
                       for r in tc_sheet.itertuples()}

        cdir = os.path.join(args.timecourse, "counts")
        series, totals, ignored = defaultdict(dict), {}, []
        if os.path.isdir(cdir):
            for f in sorted(os.listdir(cdir)):
                if not f.endswith(".tsv"):
                    continue
                s = f[:-4]
                if order and s not in meta_of:
                    ignored.append(s)
                    continue
                t = read_tsv(os.path.join(cdir, f))
                if t.empty or "junction_class" not in t.columns:
                    continue
                t = t[t["junction_class"].isin(classes_here)]
                for r in t.itertuples():
                    series[r.junction_class].setdefault(s, {})[r.kind] = int(r.reads)
                tp = os.path.join(cdir, s + ".total")
                if os.path.exists(tp):
                    totals[s] = open(tp).read().strip().split()[0]
        counted = [s for s in order if s in totals] or sorted(totals)
        prov = {}
        for f in sorted(os.listdir(args.timecourse)) if os.path.isdir(args.timecourse) else []:
            if f.startswith("provenance."):
                for line in open(os.path.join(args.timecourse, f)):
                    if "=" in line:
                        k, v = line.rstrip("\n").split("=", 1)
                        prov[k] = v
                break
        timecourse.update({"dir": args.timecourse, "classes_on_these_contigs": len(classes_here),
                           "series": {k: v for k, v in series.items()}, "reads_searched": totals,
                           "samples_counted": counted, "sample_meta": meta_of,
                           "not_counted": [s for s in order if s not in totals],
                           "ignored_counts": ignored, "provenance": prov})
        if not order and not totals:
            warn(f"time course: nothing to read under {args.timecourse} "
                 f"(no samples.tsv, no counts/): has the series been run into this OUT?")
        else:
            warn(f"time course: {len(classes_here)} of this contig set's junction classes are in "
                 f"the run, counted in {len(counted)} of {len(order) or len(totals)} series samples")
        if ignored:
            warn(f"  counts present but not in the series sheet, ignored: {', '.join(ignored)}")
        if prov.get("EXCLUDE"):
            warn(f"  the series excluded: {prov['EXCLUDE']}")

    # ── assemble ─────────────────────────────────────────────────────────────────────────────
    fa = None
    if os.path.exists(fasta) and os.path.exists(fasta + ".fai"):
        import pysam as _ps
        fa = _ps.FastaFile(fasta)
    else:
        warn(f"no {fasta} with a .fai beside it: GC track skipped")

    out_contigs = []
    for n, contig in enumerate(contigs, 1):
        L = clen.get(contig)
        if L is None:
            warn(f"{contig}: not in {det}.fa.fai, skipped")
            continue
        warn(f"[{n}/{len(contigs)}] {contig} ({L} bp)")

        rg = []
        if not regions.empty:
            for r in regions[regions["contig"] == contig].itertuples():
                gid, gsize = group_of.get(r.region_idx, ("", ""))
                rg.append({"region_idx": r.region_idx, "start": int(r.start), "end": int(r.stop),
                           "region_type": getattr(r, "region_type", ""),
                           "hgt_group_id": gid, "hgt_group_size": gsize})

        segs = []
        for e in evs[(evs["contig_1"] == contig) | (evs["contig_2"] == contig)].itertuples():
            i, j = ("1", "2") if e.contig_1 == contig else ("2", "1")
            r1 = getattr(e, f"region_idx_{i}", "")
            r2 = getattr(e, f"region_idx_{j}", "")
            segs.append({
                "event_id": e.event_id,
                "start": int(getattr(e, f"shared_start_{i}")),
                "end": int(getattr(e, f"shared_end_{i}")),
                "region_idx": r1,
                "partner": getattr(e, f"contig_{j}"),
                "partner_region_idx": r2,
                "bp_left": getattr(e, f"bp_left_{i}", ""),
                "bp_right": getattr(e, f"bp_right_{i}", ""),
                "empty_site": getattr(e, f"empty_site_{i}", ""),
                "segment_id": seg_of.get((e.event_id, contig), ""),
                "identity": getattr(e, "identity", ""),
                "shared_len": getattr(e, "shared_len", ""),
                "refined": getattr(e, "refined", ""),
                "strand": getattr(e, "strand", ""),
                "capped": getattr(e, f"capped_{i}", ""),
                "hgt_level": pair_rank.get(tuple(sorted((r1, r2))), ""),
                "element_event": e.event_id in element_events.get(contig, []),
            })

        bl = []
        if not bps.empty:
            for b in bps[bps["contig"] == contig].itertuples():
                bl.append({"bp_id": b.Index, "pos": int(b.pos), "side": b.side,
                           "flank_bp": getattr(b, "flank_bp", ""),
                           "junction_class": jc_of.get(b.Index, {})})

        tracks = []
        for s in samples:
            name = s["sample"]
            c = counts.get(name, {})
            tr = {"sample": name,
                  "contig": c.get("contig", {}).get(contig, {}),
                  "bp": {b["bp_id"]: c.get("bp", {}).get(b["bp_id"], {}) for b in bl},
                  "es": {x["empty_site"]: c.get("es", {}).get(x["empty_site"], {})
                         for x in segs if x["empty_site"]}}
            if name in bams:
                tr["depth"] = depth_track(bams[name], contig, L, args.bins,
                                          args.min_mapq, args.max_depth_reads)
            tracks.append(tr)

        # why each segment is, or is not, an in situ event
        called = {r.get("event_id") for r in insitu}
        exc_of = {}
        for r in excluded_events:
            exc_of.setdefault(r.get("event_id"), r)
        for x in segs:
            sid = x["segment_id"]
            if not sid:
                x["verdict"] = {"verdict": "no_evidence", "reason": "no segment",
                                "detail": "the call built no segment for this event"}
                continue
            if x["event_id"] in called:
                mine = [r for r in insitu if r.get("event_id") == x["event_id"]]
                role = ("recipient" if any(r.get("recipient_contig") == contig for r in mine)
                        else "donor")
                m = mine[0]
                x["verdict"] = {"verdict": "called", "reason": f"in situ event ({role})",
                                "detail": f"tier {m.get('tier', '?')}, {m.get('direction', '')}, "
                                          f"at {m.get('timepoint', '')}"}
                continue
            if x["event_id"] in exc_of:
                r = exc_of[x["event_id"]]
                x["verdict"] = {"verdict": "blocked",
                                "reason": f"filtered: {r.get('reason', 'unknown')}",
                                "detail": "insitu_excluded.tsv kept this event out of the call"}
                continue
            partner_seg = seg_of.get((x["event_id"], x["partner"]), "")
            x["verdict"] = segment_verdict(
                states.get(sid, []), observed, prior,
                states.get(partner_seg) if partner_seg in states else None,
                args.min_boundaries, args.min_reads)

        # the same segments read out of a second call dir, so two rule sets sit side by side
        for x in segs:
            if not args.compare_call_dir:
                continue
            sid2 = seg_of2.get((x["event_id"], contig), "")
            x["segment_id_cmp"] = sid2
            rows2 = states2.get(sid2, [])
            x["states_cmp"] = rows2
            if not sid2:
                # word it exactly as the main path does, or cmp_differs fires on an event that
                # neither call built a segment for
                x["verdict_cmp"] = {"verdict": "no_evidence", "reason": "no segment",
                                    "detail": "the call built no segment for this event"}
                x["cmp_differs"] = ((x["verdict"]["verdict"], x["verdict"]["reason"])
                                    != (x["verdict_cmp"]["verdict"], x["verdict_cmp"]["reason"]))
                continue
            if x["event_id"] in {r.get("event_id") for r in insitu2}:
                mine2 = [r for r in insitu2 if r.get("event_id") == x["event_id"]]
                m = mine2[0]
                # name the role exactly as the main path does, or cmp_differs fires on wording
                role2 = ("recipient" if any(r.get("recipient_contig") == contig for r in mine2)
                         else "donor")
                x["verdict_cmp"] = {"verdict": "called", "reason": f"in situ event ({role2})",
                                    "detail": f"tier {m.get('tier', '?')}, "
                                              f"{m.get('direction', '')}, at {m.get('timepoint', '')}"}
            elif x["event_id"] in {r.get("event_id") for r in excluded2}:
                r = next(q for q in excluded2 if q.get("event_id") == x["event_id"])
                x["verdict_cmp"] = {"verdict": "blocked",
                                    "reason": f"filtered: {r.get('reason', 'unknown')}",
                                    "detail": "insitu_excluded.tsv kept this event out of the call"}
            else:
                pseg2 = seg_of2.get((x["event_id"], x["partner"]), "")
                x["verdict_cmp"] = segment_verdict(
                    rows2, observed, prior,
                    states2.get(pseg2) if pseg2 in states2 else None,
                    args.min_boundaries, args.min_reads)
            x["cmp_differs"] = ((x["verdict"]["verdict"], x["verdict"]["reason"])
                                != (x["verdict_cmp"]["verdict"], x["verdict_cmp"]["reason"]))

        out_contigs.append({
            "contig": contig,
            "length": L,
            "is_carrier": any(h["contig"] == contig and re.search(args.gene, h["gene"], re.I)
                              for h in card),
            "lineage": lineage.get(contig, ""),
            "gc": gc_track(fa.fetch(contig), args.bins) if fa else [],
            "regions": rg,
            "segments": segs,
            "breakpoints": bl,
            "genes": sorted([{**{k: h[k] for k in ("gene", "start", "end", "strand", "pident")},
                              "target": bool(re.search(args.gene, h["gene"], re.I))}
                             for h in card if h["contig"] == contig],
                            key=lambda g: g["start"]),
            "states": {x["segment_id"]: states.get(x["segment_id"], [])
                       for x in segs if x["segment_id"]},
            "states_cmp": {x["segment_id_cmp"]: states2.get(x["segment_id_cmp"], [])
                           for x in segs if x.get("segment_id_cmp")},
            "tracks": tracks,
        })

    bundle = {
        "meta": {"detect": det, "catalogue": cat, "features": fd, "call_dir": args.call_dir,
                 "compare_call_dir": args.compare_call_dir,
                 "assess_dir": args.assess_dir, "samples_sheet": args.samples,
                 "bins": args.bins, "min_mapq": args.min_mapq,
                 "gene": args.gene, "excluded": sorted(excluded),
                 "cmd": " ".join(sys.argv)},
        "selection": sel_info,
        "samples": samples,
        "contigs": out_contigs,
        "insitu_events": insitu,
        "insitu_excluded": excluded_events,
        "insitu_events_cmp": insitu2,
        "insitu_excluded_cmp": excluded2,
        "compartments": {"observed": observed, "prior": prior},
        "timecourse": timecourse,
    }
    with open(args.out, "w") as fh:
        json.dump(bundle, fh, separators=(",", ":"))
    warn(f"wrote {args.out} ({os.path.getsize(args.out) / 1e6:.1f} MB, "
         f"{len(out_contigs)} contigs x {len(samples)} samples)")


if __name__ == "__main__":
    main()
