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
    sets, lens = {}, {}
    for name, seq in _kr.fasta(a.catalogue):
        if name in want:
            sets[name] = set(_kr.kmers(seq, a.k).tolist())
            lens[name] = len(seq)
    missing = want - set(sets)
    if missing:
        sys.stderr.write(f"{len(missing)} of {len(want)} contigs are not in the catalogue, "
                         f"their events are dropped: {', '.join(sorted(missing)[:5])}"
                         + (" ...\n" if len(missing) > 5 else "\n"))
    if not sets:
        sys.exit("no event contig is in the catalogue -- is it the one the events were called on?")

    rows = []
    for _, e in ev.iterrows():
        r, d = e[a.recipient_col], e[a.donor_col]
        if r not in sets or d not in sets:
            continue
        shared = len(sets[r] & sets[d])
        nr, nd = max(len(sets[r]), 1), max(len(sets[d]), 1)
        smaller = min(nr, nd)
        rows.append({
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
    out = out.sort_values("shared_frac_smaller", ascending=False)
    if a.out:
        out.to_csv(a.out, sep="\t", index=False)

    n = len(out)
    g = int(out.share_genome.sum())
    sys.stderr.write(
        f"{n} events with both contigs in the catalogue\n"
        f"  shared fraction of the smaller contig: median {out.shared_frac_smaller.median():.3f}, "
        f"p90 {out.shared_frac_smaller.quantile(0.9):.3f}, max {out.shared_frac_smaller.max():.3f}\n"
        f"  share a genome (> {a.threshold}): {g} ({g / n:.1%}) -- two assemblies of one organism, "
        f"not a transfer\n"
        f"  share only an element: {n - g} ({(n - g) / n:.1%})\n")
    if a.out:
        sys.stderr.write(f"wrote {a.out}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
