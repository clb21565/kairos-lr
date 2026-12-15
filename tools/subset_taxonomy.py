#!/usr/bin/env python3
"""Reuse an mmseqs contig-taxonomy table from an earlier run, for this catalogue.

Assigning a whole catalogue against GTDB is the expensive part of detect, and the result is
keyed on contig names, so it survives anything that does not rename contigs. This keeps the rows
whose contig is in the given FASTA and drops the rest; contigs the table does not have come out
unclassified downstream.

It reports the match rate and refuses a table that matches nothing, so a table from the wrong
catalogue fails loudly here instead of quietly emptying the lineage filter further downstream.

    python tools/subset_taxonomy.py <table> <catalogue.fa> <out.tsv>
"""
import sys


def contig_names(path):
    names = set()
    op = __import__("gzip").open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                names.add(line[1:].split()[0])
    return names


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 3:
        sys.exit(__doc__)
    table, fa, out = argv
    want = contig_names(fa)
    kept = total = 0
    with open(table) as fh, open(out, "w") as o:
        for line in fh:
            if not line.strip():
                continue
            total += 1
            if line.split("\t", 1)[0] in want:
                o.write(line)
                kept += 1
    sys.stderr.write(
        f"{table}: {total:,} rows, {kept:,} for contigs of this catalogue "
        f"({kept / max(len(want), 1):.1%} of its {len(want):,} contigs classified)\n")
    if kept == 0:
        sys.exit("no row matches a contig of this catalogue -- is it the right table?")
    return 0


if __name__ == "__main__":
    sys.exit(main())
