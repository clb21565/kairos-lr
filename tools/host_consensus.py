#!/usr/bin/env python3
"""When a junction's host cannot be named, can it still be placed in a taxon?

A shared junction has several candidate host contigs and no way to choose between them, so
insitu.py drops the event as ambiguous_host. But candidates that disagree about which contig
may still agree about what organism: if every contig carrying this junction is Myxococcota,
"the element is joined to a Myxococcota host" is supported even though no contig is.

For each junction class this reports the deepest rank on which its candidate hosts agree. An
event resolved at phylum is a weaker claim than one resolved to a contig, not a failed one.

Two things it does not do, and both matter when reading the output. Candidates are catalogue
contigs: if the junction also occurs in an organism the catalogue never assembled, agreement
here does not rule that organism out, so consensus is conditional on the catalogue (compare
tools/kmer_redundancy.py --sample for how complete yours is). And contigs with no assignment
are counted, not guessed at: a class of one classified contig and nine unclassified ones
agrees trivially, which is why n_unassigned sits next to the rank.

    python tools/host_consensus.py --loci junction_loci.tsv --taxonomy gtdb.tsv \\
        --out class_hosts.tsv [--classes junction_classes.tsv] [--min-assigned 1]
"""
import argparse
import sys

import pandas as pd

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
PREFIX = {"d": "domain", "p": "phylum", "c": "class", "o": "order",
          "f": "family", "g": "genus", "s": "species"}


def parse_lineage(s):
    """'d__Bacteria;p__Myxococcota;...' -> {'domain': 'Bacteria', ...}, empty ranks dropped."""
    out = {}
    if not isinstance(s, str):
        return out
    for part in s.split(";"):
        part = part.strip()
        if len(part) > 3 and part[1:3] == "__":
            rank, name = PREFIX.get(part[0]), part[3:].strip()
            if rank and name:
                out[rank] = name
    return out


def consensus(lineages):
    """Deepest rank on which every lineage agrees -> (rank, name, rank index) or (None, '', -1).

    A lineage that stops short of a rank cannot disagree about it, but it cannot support it
    either, so a rank counts only while every lineage still names it."""
    best = (None, "", -1)
    for i, rank in enumerate(RANKS):
        names = {lin.get(rank) for lin in lineages}
        if len(names) == 1 and None not in names:
            best = (rank, names.pop(), i)
        else:
            break
    return best


def load_taxonomy(path):
    """contig -> lineage dict, from a two-column table or GTDB-tk's summary."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    cols = {c.lower(): c for c in df.columns}
    name = cols.get("user_genome") or cols.get("contig") or df.columns[0]
    lin = cols.get("classification") or cols.get("lineage")
    if lin is None:
        lin = df.columns[1] if len(df.columns) > 1 else None
    if lin is None:
        sys.exit("taxonomy needs a lineage column")
    return {r: parse_lineage(l) for r, l in zip(df[name], df[lin])}


def summarise(out):
    lines = [f"{len(out)} shared junction classes"]
    if not len(out):
        return "\n".join(lines)
    resolved = out[out.consensus_rank.notna()]
    lines.append(f"  {len(resolved)} ({len(resolved) / len(out):.1%}) agree on some rank")
    for rank in RANKS:
        n = int((out.consensus_rank == rank).sum())
        if n:
            lines.append(f"    {rank:<8} {n:>7}  ({n / len(out):.1%})")
    none = out[out.consensus_rank.isna()]
    if len(none):
        lines.append(f"  {len(none)} ({len(none) / len(out):.1%}) have no agreed rank")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci", required=True, help="junction_loci.tsv from junction_classes")
    ap.add_argument("--taxonomy", required=True, help="contig -> GTDB lineage")
    ap.add_argument("--classes", default="", help="junction_classes.tsv, to carry status through")
    ap.add_argument("--min-assigned", type=int, default=1,
                    help="classes with fewer classified candidates report no rank")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    loci = pd.read_csv(a.loci, sep="\t", dtype={"contig": str})
    tax = load_taxonomy(a.taxonomy)

    rows = []
    for cid, g in loci.groupby("junction_class", sort=True):
        contigs = sorted(set(g["contig"]))
        lins = [tax.get(c, {}) for c in contigs]
        assigned = [l for l in lins if l]
        if len(assigned) >= a.min_assigned:
            rank, name, _ = consensus(assigned)
        else:
            rank, name = None, ""
        rows.append({"junction_class": cid, "n_contigs": len(contigs),
                     "n_assigned": len(assigned), "n_unassigned": len(contigs) - len(assigned),
                     "consensus_rank": rank, "consensus_taxon": name})
    out = pd.DataFrame(rows, columns=["junction_class", "n_contigs", "n_assigned",
                                      "n_unassigned", "consensus_rank", "consensus_taxon"])
    if a.classes:
        cl = pd.read_csv(a.classes, sep="\t")
        keep = [c for c in ("junction_class", "status", "n_loci", "n_bps") if c in cl.columns]
        out = out.merge(cl[keep].drop_duplicates("junction_class"), on="junction_class", how="left")
    out.to_csv(a.out, sep="\t", index=False)
    print(summarise(out), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
