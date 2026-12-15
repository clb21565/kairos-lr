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
import re
import sys

import pandas as pd

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
PREFIX = {"d": "domain", "p": "phylum", "c": "class", "o": "order",
          "f": "family", "g": "genus", "s": "species"}
# GTDB writes d__Bacteria, mmseqs taxonomy writes d_Bacteria; accept either
RANK_RE = re.compile(r"^([dpcofgs])_{1,2}(.*)$")
# GTDB marks a lineage split off from an existing taxon with a trailing capital:
# "Myxococcota A", "Burkholderiaceae C", "Escherichia coli_A". An older release had the
# parent name alone, so two candidates can disagree here only because the clade was split
# after the work being compared with. Placeholder names (UBA10939, CAZWVI01 sp964637165,
# NIC37A-2) end in digits and are left alone.
GTDB_SUFFIX = re.compile(r"(?:[ _][A-Z]{1,2})+$")


def merge_suffix(name):
    """'Myxococcota A' -> 'Myxococcota'; 'CAZWVI01 sp964637165' unchanged."""
    return GTDB_SUFFIX.sub("", name) or name


def parse_lineage(s, merge=False):
    """'d__Bacteria;p__Myxococcota;...' -> {'domain': 'Bacteria', ...}, empty ranks dropped.

    mmseqs truncates the lineage at the rank it could assign, so a short lineage is normal
    and means "not resolved below here", which consensus() already treats as support ending."""
    out = {}
    if not isinstance(s, str):
        return out
    for part in s.split(";"):
        m = RANK_RE.match(part.strip())
        if m:
            rank, name = PREFIX[m.group(1)], m.group(2).strip()
            if name:
                out[rank] = merge_suffix(name) if merge else name
    return out


def looks_like_lineage(v):
    return isinstance(v, str) and RANK_RE.match(v.split(";")[0].strip()) is not None


def depth(lin):
    """How many ranks a lineage names, counting from domain."""
    return sum(1 for r in RANKS if lin.get(r))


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


def load_taxonomy(path, merge=False):
    """contig -> lineage dict.

    Reads a GTDB-tk summary, a plain contig/lineage table, or mmseqs easy-taxonomy's
    assignRes (no header; contig, taxid, rank, name, counts..., lineage). The lineage
    column is found by looking at the data rather than by position, because the layout
    differs between those and a wrong guess reads every row as unclassified -- which
    looks exactly like a real negative result."""
    head = pd.read_csv(path, sep="\t", dtype=str, header=None, nrows=200, keep_default_na=False)
    named = {str(c).lower(): i for i, c in enumerate(head.iloc[0])}
    has_header = "classification" in named or "lineage" in named or "user_genome" in named
    df = pd.read_csv(path, sep="\t", dtype=str, header=0 if has_header else None,
                     keep_default_na=False)
    body = head.iloc[1:] if has_header else head
    hits = {i: body[i].map(looks_like_lineage).mean() for i in body.columns}
    col = max(hits, key=hits.get)
    if hits[col] == 0:
        sys.exit(f"no column of {path} looks like a lineage (d__… or d_…;p_…)")
    name_col = df.columns[0]
    lin_col = df.columns[col]
    sys.stderr.write(f"taxonomy: {len(df):,} rows, lineage from column {col + 1}"
                     f" ({hits[col]:.0%} of sampled rows parse)\n")
    return {r: parse_lineage(l, merge) for r, l in zip(df[name_col], df[lin_col])}


def summarise(out, col="consensus_rank", label=""):
    lines = [f"{len(out)} shared junction classes{label}"]
    if not len(out):
        return "\n".join(lines)
    out = out.rename(columns={col: "consensus_rank"})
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
    ap.add_argument("--merge-gtdb-suffixes", action="store_true",
                    help="treat 'Myxococcota A' as 'Myxococcota': GTDB splits a clade by adding "
                         "a trailing capital, so candidates can disagree only because the split "
                         "postdates the work being compared with. Off by default -- a split is "
                         "a real distinction, not only a renaming")
    ap.add_argument("--informative-rank", choices=RANKS, default="phylum",
                    help="a candidate classified no deeper than this is set aside for the "
                         "second consensus, rather than capping every other candidate")
    ap.add_argument("--min-assigned", type=int, default=1,
                    help="classes with fewer classified candidates report no rank")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    loci = pd.read_csv(a.loci, sep="\t", dtype={"contig": str})
    tax = load_taxonomy(a.taxonomy, a.merge_gtdb_suffixes)
    if a.merge_gtdb_suffixes:
        sys.stderr.write("merging GTDB split suffixes: 'Myxococcota A' counts as 'Myxococcota'\n")

    rows = []
    for cid, g in loci.groupby("junction_class", sort=True):
        contigs = sorted(set(g["contig"]))
        lins = [tax.get(c, {}) for c in contigs]
        assigned = [l for l in lins if l]
        if len(assigned) >= a.min_assigned:
            rank, name, _ = consensus(assigned)
        else:
            rank, name = None, ""
        # a candidate classified no deeper than --informative-rank says nothing about the ranks
        # below it, yet under the rule above it holds every other candidate back to its own
        # depth. Setting those aside asks the different question: among candidates that were
        # classified deeply enough to disagree, do they?
        need = RANKS.index(a.informative_rank) + 1
        deep = [l for l in assigned if depth(l) >= need]
        if len(deep) >= a.min_assigned:
            irank, iname, _ = consensus(deep)
        else:
            irank, iname = None, ""
        rows.append({"junction_class": cid, "n_contigs": len(contigs),
                     "n_assigned": len(assigned), "n_unassigned": len(contigs) - len(assigned),
                     "consensus_rank": rank, "consensus_taxon": name,
                     "n_informative": len(deep), "n_shallow": len(assigned) - len(deep),
                     "consensus_rank_informative": irank, "consensus_taxon_informative": iname})
    out = pd.DataFrame(rows, columns=["junction_class", "n_contigs", "n_assigned",
                                      "n_unassigned", "consensus_rank", "consensus_taxon",
                                      "n_informative", "n_shallow",
                                      "consensus_rank_informative", "consensus_taxon_informative"])
    if a.classes:
        cl = pd.read_csv(a.classes, sep="\t")
        keep = [c for c in ("junction_class", "status", "n_loci", "n_bps") if c in cl.columns]
        out = out.merge(cl[keep].drop_duplicates("junction_class"), on="junction_class", how="left")
    out.to_csv(a.out, sep="\t", index=False)
    print(summarise(out), file=sys.stderr)
    print("\nsetting aside candidates classified no deeper than "
          f"{a.informative_rank} ({int(out.n_shallow.sum()):,} of "
          f"{int(out.n_assigned.sum()):,} candidate slots):", file=sys.stderr)
    print(summarise(out.drop(columns=["consensus_rank"]), "consensus_rank_informative",
                    ", by their informative candidates"), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
