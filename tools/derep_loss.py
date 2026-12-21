#!/usr/bin/env python3
"""How much sequence did dereplication throw away before anything looked at it?

mmseqs easy-cluster with --cov-mode 1 -c 0.6 drops a contig once 60% of it aligns to its
representative, so up to 40% of that contig need not be in the catalogue at all. Dereplication
runs before detect, so a junction living in the missing part is gone before anything looks for
it, and no downstream file can show that it ever existed.

For a sample of clusters this reports, per removed member, the fraction of its canonical k-mers
that its representative actually holds. 1.0 is a member fully contained and losing nothing; 0.7
is a contig 30% of which left the catalogue.

    python tools/derep_loss.py --catalogue raw.fasta.gz --clusters clusters.tsv \\
        --sample 2000 [--out losses.tsv]
"""
import argparse
import collections
import random
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from kmer_redundancy import fasta, kmers  # noqa: E402


def read_clusters(path):
    """rep -> [members], excluding the representative itself."""
    df = pd.read_csv(path, sep="\t", header=None, names=["rep", "member"], dtype=str)
    out = collections.defaultdict(list)
    for r, m in zip(df["rep"], df["member"]):
        if r != m:
            out[r].append(m)
    return out


def contained(member_kmers, rep_kmers):
    """Fraction of the member's distinct k-mers that the representative also has."""
    if not member_kmers.size:
        return float("nan")
    return float(np.isin(member_kmers, rep_kmers, assume_unique=True).mean())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", required=True, help="the catalogue as it was BEFORE derep")
    ap.add_argument("--clusters", required=True)
    ap.add_argument("-k", type=int, default=31)
    ap.add_argument("--sample", type=int, default=2000, help="clusters to check")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="")
    a = ap.parse_args(argv)

    clusters = read_clusters(a.clusters)
    if not clusters:
        sys.exit("no cluster has a member other than its representative")
    reps = sorted(clusters)
    random.Random(a.seed).shuffle(reps)
    reps = reps[:a.sample]
    want = set(reps)
    for r in reps:
        want.update(clusters[r])
    sys.stderr.write(f"{len(clusters):,} clusters with members; checking {len(reps):,} "
                     f"({len(want):,} contigs)\n")

    seqs = {}
    for name, seq in fasta(a.catalogue):
        if name in want:
            seqs[name] = np.unique(kmers(seq, a.k))
            if len(seqs) == len(want):
                break
    missing = len(want) - len(seqs)
    if missing:
        sys.stderr.write(f"{missing:,} contigs not in this file -- is it the pre-derep "
                         f"catalogue?\n")

    rows = []
    for r in reps:
        if r not in seqs:
            continue
        for m in clusters[r]:
            if m in seqs:
                rows.append(dict(representative=r, member=m, member_kmers=len(seqs[m]),
                                 held_by_rep=round(contained(seqs[m], seqs[r]), 4)))
    out = pd.DataFrame(rows)
    if a.out:
        out.to_csv(a.out, sep="\t", index=False)
    if not len(out):
        sys.exit("nothing to report")

    h = out["held_by_rep"]
    print(f"\n{len(out):,} removed members checked", file=sys.stderr)
    print(f"  median held by the representative: {h.median():.3f}", file=sys.stderr)
    for lo, hi, lab in ((0.999, 1.01, "fully contained, nothing lost"),
                        (0.95, 0.999, "95-100% held"),
                        (0.8, 0.95, "80-95% held"),
                        (0.0, 0.8, "under 80% held")):
        n = int(((h >= lo) & (h < hi)).sum())
        print(f"  {lab:<30} {n:>7,} ({n / len(h):.1%})", file=sys.stderr)
    lost = (out["member_kmers"] * (1 - h)).sum()
    print(f"  k-mers that left the catalogue: {int(lost):,} of "
          f"{int(out['member_kmers'].sum()):,} ({lost / out['member_kmers'].sum():.1%}) "
          f"in the sampled members", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
