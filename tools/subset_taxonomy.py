#!/usr/bin/env python3
"""Reuse a contig-taxonomy table from an earlier run, for this catalogue.

Assigning a whole catalogue against GTDB is the expensive part of detect, and the result is
keyed on contig names, so it survives everything else about a run having changed. This keeps the
rows whose contig is in the given FASTA and drops the rest; contigs the table does not have come
out unclassified downstream.

The pipeline reads this file as headerless mmseqs assignRes: contig first, lineage last, nine
columns. A table in that shape is passed through filtered. Any other table -- an assembler's or
binner's per-contig summary, with a header and its own columns -- is converted: the contig column
is the one whose values match this catalogue's names, the lineage column is the one holding
rank-prefixed, semicolon-separated lineages, and double rank prefixes (d__Bacteria) are written
single (d_Bacteria) because that is what the pipeline parses.

It reports what it found and what fraction matched, and refuses a table that matches nothing, so
a table from the wrong catalogue fails here instead of quietly emptying the lineage filter.

    python tools/subset_taxonomy.py <table> <catalogue.fa> <out.tsv>
"""
import csv
import gzip
import re
import sys

RANKS = "dpcofgs"
RANK_TOKEN = re.compile(r"^([a-z])_{1,2}(.*)$")
OUT_COLS = 9                       # contig taxid level taxa fragments returned agreed pct lineage


def contig_names(path):
    op = gzip.open if path.endswith(".gz") else open
    names = set()
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                names.add(line[1:].split()[0])
    return names


def looks_like_lineage(value):
    """A rank-prefixed, semicolon-separated lineage, single or double underscore."""
    if not value or ";" not in value:
        return False
    hits = 0
    for part in value.split(";"):
        m = RANK_TOKEN.match(part.strip())
        if m and m.group(1) in RANKS and m.group(2):
            hits += 1
    return hits >= 2


def normalise(lineage):
    """d__Bacteria;p__x -> d_Bacteria;p_x, keeping only ranks the pipeline knows."""
    out = []
    for part in str(lineage).split(";"):
        m = RANK_TOKEN.match(part.strip())
        if m and m.group(1) in RANKS and m.group(2):
            out.append(f"{m.group(1)}_{m.group(2)}")
    return ";".join(out)


def deepest(lineage):
    """(rank letter, name) of the deepest named rank, for the level/taxa columns."""
    best = ("", "")
    for part in lineage.split(";"):
        m = RANK_TOKEN.match(part)
        if m and m.group(1) in RANKS and m.group(2):
            best = (m.group(1), m.group(2))
    return best


LEVEL = {"d": "superkingdom", "p": "phylum", "c": "class", "o": "order",
         "f": "family", "g": "genus", "s": "species"}


def sniff(rows, want):
    """(contig column, lineage column) by looking at the data, not at the header."""
    if not rows:
        return None, None
    width = max(len(r) for r in rows)
    best_contig, best_hits = None, 0
    for i in range(width):
        hits = sum(1 for r in rows if i < len(r) and r[i] in want)
        if hits > best_hits:
            best_contig, best_hits = i, hits
    # the column with the most lineage-looking values; ties go to the rightmost, where a
    # lineage usually sits. A count, not a majority: a header row and a few unclassified
    # contigs are normal, and a two-row table is still readable.
    lineage, best = None, 0
    for i in range(width):
        hits = sum(1 for r in rows if i < len(r) and looks_like_lineage(r[i]))
        if hits >= best and hits > 0:
            lineage, best = i, hits
    return best_contig, lineage


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 3:
        sys.exit(__doc__)
    table, fa, out = argv
    want = contig_names(fa)

    with open(table, newline="") as fh:
        sample = [r for _, r in zip(range(200), csv.reader(fh, delimiter="\t")) if r]
    ci, li = sniff(sample, want)
    if ci is None:
        sys.exit(f"{table}: no column holds contig names of this catalogue -- is it the right "
                 f"table? (looked at {len(sample)} rows against {len(want):,} contigs)")
    if li is None:
        sys.exit(f"{table}: no column holds rank-prefixed lineages (d_...;p_...)")
    passthrough = ci == 0 and li == len(sample[0]) - 1 and len(sample[0]) == OUT_COLS
    sys.stderr.write(f"{table}: contig in column {ci + 1}, lineage in column {li + 1}"
                     + (" (mmseqs assignRes: passed through)\n" if passthrough
                        else " (converted to assignRes layout)\n"))

    kept = total = 0
    with open(table, newline="") as fh, open(out, "w") as o:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or ci >= len(row):
                continue
            total += 1
            if row[ci] not in want:
                continue
            if passthrough:
                o.write("\t".join(row) + "\n")
            else:
                lineage = normalise(row[li]) if li < len(row) else ""
                rank, name = deepest(lineage)
                o.write("\t".join([row[ci], "0", LEVEL.get(rank, "no rank"), name or "unclassified",
                                   "0", "0", "0", "1.0", lineage]) + "\n")
            kept += 1
    sys.stderr.write(f"  {total:,} rows, {kept:,} for contigs of this catalogue "
                     f"({kept / max(len(want), 1):.1%} of its {len(want):,} contigs classified)\n")
    if kept == 0:
        sys.exit("no row matches a contig of this catalogue -- is it the right table?")
    return 0


if __name__ == "__main__":
    sys.exit(main())
