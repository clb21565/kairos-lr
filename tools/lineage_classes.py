#!/usr/bin/env python3
"""The junction classes placed INSIDE one lineage, at any rank.

Why this exists. `select_classes` in tools/class_timecourse.py matches the class's consensus
rank for EQUALITY before it matches the taxon (`ch[rank_col] == rank`), and host_consensus
writes one rank per class: the deepest its candidates agree on. So
`--rank phylum --taxon Myxococcota` selects only the classes whose agreement stops AT phylum.
A class resolved to Polyangia (rank class) or Polyangiales (rank order) is inside Myxococcota
and is never selected. Of the 187 Myxococcota classes of the mphA element, that rule reaches
the 36 at phylum rank and misses the other 151.

This writes the id list the question actually wants, for `class_timecourse.sh`'s `IDS=`.

Membership comes from the taxonomy itself, not from a hardcoded list of names: every taxon
that appears below the named ancestor in some lineage is a member. A name that ALSO appears
outside the ancestor is ambiguous and is refused rather than quietly included, because a
single shared name would silently pull in classes from another phylum.

    python tools/lineage_classes.py \\
        --class-hosts report/class_hosts.sbr_greedy.min2.tsv \\
        --taxonomy results/detect/sbr_greedy.assignRes2.tsv \\
        --within Myxococcota --min-assigned 2 --out myxococcota.ids

Writes the ids one per line, and a breakdown by consensus rank to stderr so the selection can
be read against what was expected before anything is counted.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from host_consensus import RANKS, load_taxonomy, merge_suffix  # noqa: E402


def members_of(tax, ancestor, exact=False):
    """Every taxon name at or below `ancestor`, from the lineages that pass through it.

    Returns (names, ambiguous). `names` includes the ancestor itself and each GTDB split of
    it ("Myxococcota A") unless --exact. `ambiguous` are names that also occur outside the
    ancestor: they cannot identify membership on their own.
    """
    def is_ancestor(name):
        if exact:
            return name == ancestor
        return name == ancestor or merge_suffix(name) == ancestor

    inside, outside = set(), set()
    for lineage in tax.values():
        if not lineage:
            continue
        ranks = [r for r in RANKS if r in lineage]
        hit = next((i for i, r in enumerate(ranks) if is_ancestor(lineage[r])), None)
        if hit is None:
            outside.update(lineage[r] for r in ranks)
            continue
        inside.update(lineage[r] for r in ranks[hit:])
        outside.update(lineage[r] for r in ranks[:hit])
    ambiguous = inside & outside
    return inside - ambiguous, ambiguous


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__)
    ap.add_argument("--class-hosts", required=True, help="class_hosts.tsv from host_consensus")
    ap.add_argument("--taxonomy", required=True,
                    help="the SAME taxonomy host_consensus was given, e.g. <cat>.assignRes2.tsv")
    ap.add_argument("--within", required=True, help="the ancestor taxon, e.g. Myxococcota")
    ap.add_argument("--exact", action="store_true",
                    help="do not treat a GTDB split ('Myxococcota A') as the named taxon")
    ap.add_argument("--rank-column", choices=["informative", "strict"], default="informative",
                    help="consensus_rank_informative (default) or consensus_rank")
    ap.add_argument("--min-assigned", type=int, default=2,
                    help="classes with fewer classified candidates are dropped")
    ap.add_argument("--out", required=True, help="ids, one per line")
    a = ap.parse_args(argv)

    import pandas as pd
    ch = pd.read_csv(a.class_hosts, sep="\t", dtype=str, keep_default_na=False)
    rank_col = ("consensus_rank_informative" if a.rank_column == "informative" and
                "consensus_rank_informative" in ch.columns else "consensus_rank")
    taxon_col = rank_col.replace("rank", "taxon")
    if taxon_col not in ch.columns:
        sys.exit(f"{a.class_hosts} has no {taxon_col} column")

    tax = load_taxonomy(a.taxonomy)
    names, ambiguous = members_of(tax, a.within, a.exact)
    if not names:
        sys.exit(f"no lineage in {a.taxonomy} passes through {a.within!r}; check the spelling "
                 f"and that this is the taxonomy the host table was built from")
    sys.stderr.write(f"{a.within}: {len(names)} member taxa in the taxonomy\n")
    if ambiguous:
        sys.stderr.write(f"  {len(ambiguous)} name(s) occur inside AND outside {a.within} and "
                         f"are not used: {', '.join(sorted(ambiguous)[:5])}\n")

    sel = ch[ch[taxon_col].isin(names)]
    if a.min_assigned:
        sel = sel[pd.to_numeric(sel.get("n_assigned", 0), errors="coerce").fillna(0)
                  >= a.min_assigned]
    if sel.empty:
        sys.exit(f"no class in {a.class_hosts} is placed within {a.within}")

    with open(a.out, "w") as fh:
        for cid in sorted(sel["junction_class"]):
            fh.write(cid + "\n")

    sys.stderr.write(f"\n{len(sel)} classes within {a.within}, by the rank they resolve to:\n")
    for rank in RANKS:
        g = sel[sel[rank_col] == rank]
        if len(g):
            top = g[taxon_col].value_counts()
            shown = ", ".join(f"{n} {t}" for t, n in top.head(4).items())
            sys.stderr.write(f"  {rank:<8} {len(g):>5}   {shown}\n")
    sys.stderr.write(f"\nwrote {a.out}\n")
    sys.stderr.write("Use it with: IDS=%s ... bash benchmarks/sbr_deep/class_timecourse.sh\n"
                     % a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
