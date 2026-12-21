#!/usr/bin/env python3
"""Every catalogue contig that carries a shared element, not only the ones a paper listed.

The element is defined from the data: the k-mers of --anchor that also occur on at least one
--partners contig. For the mphA case that is the 2.2 kb the pairs have in common, and nothing
else of the anchor. The catalogue is then scanned for contigs holding at least --min-frac of
those k-mers.

Point of the exercise: a pair list is only the carriers somebody happened to report. Checking
whether any carrier is identifiable at all (tools/kmer_redundancy.py on the result) needs all
of them.

    python tools/element_carriers.py --catalogue cat.fasta.gz --anchor 146_TBBIJ6883B_HS \\
        --partners mpha_contigs.txt --out carriers.tsv [--min-frac 0.5] [-k 31]
"""
import argparse
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from kmer_redundancy import fasta, kmers  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--anchor", required=True, help="the contig the element is defined on")
    ap.add_argument("--partners", required=True, help="file of contig names that share it")
    ap.add_argument("-k", type=int, default=31)
    ap.add_argument("--min-frac", type=float, default=0.5,
                    help="fraction of the element's k-mers a contig must hold to count as a carrier")
    ap.add_argument("--out", required=True)
    ap.add_argument("--progress", type=int, default=200_000)
    a = ap.parse_args(argv)

    want = {x.strip() for x in open(a.partners) if x.strip()} | {a.anchor}
    seqs = {}
    for name, seq in fasta(a.catalogue):
        if name in want:
            seqs[name] = seq
            if len(seqs) == len(want):
                break
    if a.anchor not in seqs:
        sys.exit(f"{a.anchor} is not in the catalogue")

    anchor = np.unique(kmers(seqs[a.anchor], a.k))
    others = [np.unique(kmers(s, a.k)) for n, s in seqs.items() if n != a.anchor]
    shared = np.zeros(len(anchor), dtype=bool)
    for o in others:
        shared |= np.isin(anchor, o, assume_unique=True)
    element = anchor[shared]
    if not len(element):
        sys.exit("no k-mers are shared between the anchor and the partners")
    sys.stderr.write(f"element: {len(element):,} of the anchor's {len(anchor):,} {a.k}-mers "
                     f"(about {len(element) + a.k - 1:,} bp)\n")

    rows = []
    for i, (name, seq) in enumerate(fasta(a.catalogue), 1):
        ck = kmers(seq, a.k)
        if ck.size:
            ix = np.searchsorted(element, ck)
            ok = ix < len(element)
            hit = np.unique(ix[ok][element[ix[ok]] == ck[ok]]).size
            if hit >= a.min_frac * len(element):
                rows.append(dict(contig=name, length=len(seq), element_kmers=hit,
                                 frac_of_element=round(hit / len(element), 4)))
        if a.progress and i % a.progress == 0:
            sys.stderr.write(f"  {i:,} contigs, {len(rows)} carriers so far\n")
    out = pd.DataFrame(rows).sort_values("frac_of_element", ascending=False)
    out.to_csv(a.out, sep="\t", index=False)
    sys.stderr.write(f"{len(out)} carriers at >= {a.min_frac:.0%} of the element\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
