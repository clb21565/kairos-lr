#!/usr/bin/env python3
"""How much of each event's two contigs is shared sequence, not just the transferred element.

A transfer puts one element into two unrelated genomes, so the two contigs should have the
element in common and little else. Two assemblies of one organism have everything in common,
including the element, and look exactly the same to a rule that only asks "do these two contigs
share a region". The lineage filter catches that case when both contigs are classified; when one
is not, nothing does.

So this asks the question directly, in sequence rather than in taxonomy: of the smaller contig's
canonical k-mers, what fraction are also on the other contig? An event whose pair shares only the
element sits near element_bp / smaller_bp -- a few percent for a 2 kb element on a 20 kb contig.
A pair sharing a genome sits far above it. On the 28 mphA pair-list contigs the giver shared 9.4%
with its partners, which was the element and nothing more, while copies of one organism shared
60-97%.

The bare fraction is not comparable across events, because it depends on how long the contigs
are: a 2 kb element on a 6 kb contig is a third of it and still only the element. Give
--segments and the question is asked properly -- shared sequence against the event's OWN region
length. excess_ratio near 1 means the pair shares the region and nothing else, whatever the
contigs' lengths; 3 means they share three times the region they were called on. When one pair
of contigs carries several events, their regions are summed: all the shared sequence charged to
each region separately would make every one of them look like excess.

Exact k-mer sets, no sketching: an event list names tens of contigs, not a catalogue.

    python tools/event_contig_overlap.py --events insitu_events.tsv \
        --catalogue results/detect/sbr_greedy.fa --out event_overlap.tsv

Columns: the two contigs and their lengths, shared_kmers, shared_frac_smaller (the number the
threshold applies to), shared_frac_recipient/_donor, and share_genome (True past --threshold).
"""
import argparse
import importlib.util
import os
import sys

import numpy as np
import pandas as pd

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kmer_redundancy.py")
_s = importlib.util.spec_from_file_location("kmer_redundancy", _p)
_kr = importlib.util.module_from_spec(_s)
_s.loader.exec_module(_kr)


def contig_kmers(catalogue, want, k, max_contigs=50000):
    """name -> sorted unique canonical k-mers, name -> length, for the contigs in `want`.

    Sorted uint64 arrays rather than Python sets: 8 bytes a k-mer instead of about 60, which is
    what makes this usable on an event list with thousands of contigs rather than tens.
    """
    if len(want) > max_contigs:
        sys.exit(f"{len(want):,} distinct contigs in the event list, over --max-contigs "
                 f"{max_contigs:,}: filter the events first, or raise it if the memory is there "
                 f"(roughly 8 bytes per base).")
    sets, lens = {}, {}
    for name, seq in _kr.fasta(catalogue):
        if name in want:
            sets[name] = np.unique(_kr.kmers(seq, k))
            lens[name] = len(seq)
    return sets, lens


def shared_kmers(a, b):
    """How many canonical k-mers two sorted arrays have in common."""
    return int(np.intersect1d(a, b, assume_unique=True).size)


def excess_over_regions(recipient, donor, region_bp, shared, k, max_excess):
    """Shared sequence against the pair's own regions, summed over a pair's events.

    A pair of contigs can carry several events, one per shared region. Charging all the pair's
    shared sequence to each region in turn would make every one of them look like excess, so the
    regions of one pair are summed. The pair is unordered: donor and recipient swap between
    events of the same pair.

    Returns (pair_region_bp, pair_events, excess_ratio, share_genome) as pandas Series.
    """
    df = pd.DataFrame({"r": list(recipient), "d": list(donor),
                       "region_bp": list(region_bp), "shared": list(shared)})
    df["pair"] = [frozenset((x, y)) for x, y in zip(df.r, df.d)]
    g = df.groupby("pair", sort=False).region_bp
    df["pair_region_bp"] = g.transform("sum")
    df["pair_events"] = g.transform("size")
    ok = df.pair_region_bp.notna() & (df.pair_region_bp > k)
    df["excess_ratio"] = np.nan
    df.loc[ok, "excess_ratio"] = (df.loc[ok, "shared"]
                                  / (df.loc[ok, "pair_region_bp"] - k + 1)).round(2)
    return (df.pair_region_bp, df.pair_events, df.excess_ratio,
            df.excess_ratio > max_excess)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--events", required=True, help="TSV with recipient_contig and donor_contig")
    p.add_argument("--catalogue", required=True, help="the catalogue the events were called on")
    p.add_argument("--out", default="", help="write the per-event table here")
    p.add_argument("-k", type=int, default=31)
    p.add_argument("--threshold", type=float, default=0.5,
                   help="shared_frac_smaller above this means the pair shares a genome, not an "
                        "element (default 0.5)")
    p.add_argument("--segments", default="",
                   help="segments.tsv, to compare the shared sequence with the event's own "
                        "region length (excess_ratio) instead of with the whole contig")
    p.add_argument("--max-excess", type=float, default=2.0,
                   help="excess_ratio above this means more than the region is shared "
                        "(default 2.0); used instead of --threshold when --segments is given")
    p.add_argument("--max-contigs", type=int, default=50000,
                   help="refuse an event list naming more distinct contigs than this")
    p.add_argument("--recipient-col", default="recipient_contig")
    p.add_argument("--donor-col", default="donor_contig")
    return p.parse_args(argv)


def main(argv=None):
    a = parse_args(argv)
    ev = pd.read_csv(a.events, sep="\t", dtype=str)
    for c in (a.recipient_col, a.donor_col):
        if c not in ev.columns:
            sys.exit(f"{a.events}: no column {c} (has: {', '.join(ev.columns[:12])})")
    ev = ev[ev[a.recipient_col].notna() & ev[a.donor_col].notna()]
    if ev.empty:
        sys.exit(f"{a.events}: no event names two contigs")

    want = set(ev[a.recipient_col]) | set(ev[a.donor_col])
    sets, lens = contig_kmers(a.catalogue, want, a.k, a.max_contigs)
    missing = want - set(sets)
    if missing:
        sys.stderr.write(f"{len(missing)} of {len(want)} contigs are not in the catalogue, "
                         f"their events are dropped: {', '.join(sorted(missing)[:5])}"
                         + (" ...\n" if len(missing) > 5 else "\n"))
    if not sets:
        sys.exit("no event contig is in the catalogue -- is it the one the events were called on?")

    rows = []
    for idx, e in ev.iterrows():
        r, d = e[a.recipient_col], e[a.donor_col]
        if r not in sets or d not in sets:
            continue
        shared = shared_kmers(sets[r], sets[d])
        nr, nd = max(len(sets[r]), 1), max(len(sets[d]), 1)
        smaller = min(nr, nd)
        rows.append({
            "_ev": idx,
            "event_id": e.get("event_id", ""),
            "recipient_contig": r, "donor_contig": d,
            "len_recipient": lens[r], "len_donor": lens[d],
            "shared_kmers": shared,
            "shared_frac_smaller": round(shared / smaller, 4),
            "shared_frac_recipient": round(shared / nr, 4),
            "shared_frac_donor": round(shared / nd, 4),
        })
    if not rows:
        sys.exit("every event names a contig the catalogue does not have")

    out = pd.DataFrame(rows)
    out["share_genome"] = out.shared_frac_smaller > a.threshold

    if a.segments:
        seg = pd.read_csv(a.segments, sep="\t", dtype={"segment_id": str})
        need = {"segment_id", "shared_start", "shared_end"}
        if not need <= set(seg.columns):
            sys.exit(f"{a.segments}: needs {', '.join(sorted(need))}")
        length = dict(zip(seg.segment_id, (seg.shared_end - seg.shared_start).abs()))
        have = [c for c in ("recipient_segment", "donor_segment") if c in ev.columns]
        if not have:
            sys.exit(f"{a.events}: no recipient_segment/donor_segment column to size the region")
        sizes = ev[have].map(lambda x: length.get(str(x))).max(axis=1)
        out["region_bp"] = out["_ev"].map(sizes)
        # A pair can share several regions, one per event. Charging all the shared sequence to
        # each region in turn makes every one of them look like excess, so the comparison is
        # against the pair's regions together: unordered, because donor and recipient swap.
        (out["pair_region_bp"], out["pair_events"], out["excess_ratio"],
         out["share_genome"]) = (x.to_numpy() for x in excess_over_regions(
             out.recipient_contig, out.donor_contig, out.region_bp, out.shared_kmers,
             a.k, a.max_excess))
    out = out.drop(columns=["_ev"]).sort_values("excess_ratio" if "excess_ratio" in out else "shared_frac_smaller",
                          ascending=False)
    if a.out:
        out.to_csv(a.out, sep="\t", index=False)

    n = len(out)
    g = int(out.share_genome.sum())
    sys.stderr.write(
        f"{n} events with both contigs in the catalogue\n"
        f"  shared fraction of the smaller contig: median {out.shared_frac_smaller.median():.3f}, "
        f"p90 {out.shared_frac_smaller.quantile(0.9):.3f}, max {out.shared_frac_smaller.max():.3f}\n")
    if "excess_ratio" in out:
        e = out.excess_ratio.dropna()
        multi = int((out.pair_events > 1).sum())
        sys.stderr.write(
            (f"  {multi} events share a contig pair with another, so each pair's regions are "
             "summed\n" if multi else "")
            + f"  shared sequence over the pair's own regions: median {e.median():.2f}x, "
            f"p90 {e.quantile(0.9):.2f}x, max {e.max():.2f}x"
            + (f" ({len(out) - len(e)} events could not be sized)\n" if len(e) < len(out) else "\n")
            + f"  share more than the region (> {a.max_excess}x): {g} ({g / n:.1%})"
              " -- two assemblies of one organism, not a transfer\n")
    else:
        sys.stderr.write(
            f"  share a genome (> {a.threshold}): {g} ({g / n:.1%}) -- two assemblies of one "
            "organism, not a transfer\n")
    sys.stderr.write(f"  share only the region: {n - g} ({(n - g) / n:.1%})\n")
    if a.out:
        sys.stderr.write(f"wrote {a.out}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
