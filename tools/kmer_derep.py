#!/usr/bin/env python3
"""Group contigs by shared k-mer content, where containment-based dereplication cannot.

mmseqs easy-cluster asks whether one sequence is contained in another. Copies of one organism
assembled from different samples are mutually overlapping fragments -- each extends a little
past the others -- so none contains any, and all of them survive dereplication to compete for
the same reads. Among the 28 mphA pair-list contigs the highest pairwise containment is 0.907,
under any threshold that would merge them, while they share 60-97% of their k-mers.

This groups on shared content instead: a scaled MinHash sketch per contig (cost proportional
to sequence, not to the square of it), an edge where the shared fraction of the smaller sketch
reaches --containment, then single linkage.

Single linkage is deliberate and is the main thing to watch: it chains, so A~B and B~C put A
with C however different they are. Group sizes and --max-group are there to catch that.

With --junction-loci it also answers the question that decides whether dereplication can stay
simple: if every group were replaced by one representative contig, how many of the junctions
that detect found would no longer be in the catalogue at all?

    python tools/kmer_derep.py --catalogue cat.fasta.gz --contigs event_contigs.txt \\
        --out-groups groups.tsv [--containment 0.8] [--junction-loci junction_loci.tsv] \\
        [--clusters results/detect/sbr_derep.derep/clusters.tsv]
"""
import argparse
import collections
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from kmer_redundancy import fasta, kmers  # noqa: E402

M1 = np.uint64(0xBF58476D1CE4E5B9)
M2 = np.uint64(0x94D049BB133111EB)


def mix(x):
    """splitmix64 finaliser: the k-mers themselves are not uniform enough to threshold on."""
    with np.errstate(over="ignore"):
        x = x.astype(np.uint64, copy=True)
        x ^= x >> np.uint64(30)
        x *= M1
        x ^= x >> np.uint64(27)
        x *= M2
        x ^= x >> np.uint64(31)
    return x


def sketch(seq, k, scale):
    """FracMinHash: every k-mer whose hash falls in the lowest 1/scale of the range."""
    km = kmers(seq, k)
    if not km.size:
        return np.empty(0, dtype=np.uint64)
    h = mix(km)
    return np.unique(h[h < np.uint64((1 << 64) // scale)])


def group(sketches, names, containment, max_postings, max_group):
    """Single-linkage groups over pairs sharing enough of the smaller sketch."""
    posting = collections.defaultdict(list)
    for i, s in enumerate(sketches):
        for h in s:
            posting[h].append(i)
    shared = collections.Counter()
    for h, members in posting.items():
        if len(members) > max_postings:        # a hash in that many contigs is repeat, not identity
            continue
        for a in range(len(members)):
            for b in range(a + 1, len(members)):
                shared[(members[a], members[b])] += 1

    parent = list(range(len(names)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    edges = 0
    for (i, j), n in shared.items():
        small = min(len(sketches[i]), len(sketches[j]))
        if small and n / small >= containment:
            a, b = find(i), find(j)
            if a != b:
                parent[a] = b
                edges += 1
    groups = collections.defaultdict(list)
    for i in range(len(names)):
        groups[find(i)].append(i)
    if max_group:
        for root, members in list(groups.items()):
            if len(members) > max_group:       # chained: leave them ungrouped rather than guess
                for i in members:
                    parent[i] = i
                del groups[root]
                for i in members:
                    groups[i] = [i]
    return groups, edges


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--contigs", required=True, help="one contig name per line")
    ap.add_argument("-k", type=int, default=31)
    ap.add_argument("--scale", type=int, default=50, help="keep 1 k-mer in this many")
    ap.add_argument("--containment", default="0.8",
                    help="shared fraction of the smaller sketch that joins two contigs; a "
                         "comma-separated list sweeps them in one pass over the catalogue")
    ap.add_argument("--write-at", type=float, default=0.0,
                    help="which swept threshold --out-groups holds (default: the first)")
    ap.add_argument("--min-sketch", type=int, default=5,
                    help="contigs with a smaller sketch are left alone: too short to judge")
    ap.add_argument("--max-postings", type=int, default=200)
    ap.add_argument("--max-group", type=int, default=0, help="0: no cap on single-linkage chains")
    ap.add_argument("--junction-loci", default="", help="measure what one representative would lose")
    ap.add_argument("--clusters", default="", help="existing derep clusters.tsv, to compare with")
    ap.add_argument("--out-groups", required=True)
    a = ap.parse_args(argv)

    want = {x.strip() for x in open(a.contigs) if x.strip()}
    names, lens, sk = [], [], []
    for name, seq in fasta(a.catalogue):
        if name in want:
            names.append(name)
            lens.append(len(seq))
            sk.append(sketch(seq, a.k, a.scale))
            if len(names) == len(want):
                break
    sys.stderr.write(f"{len(names):,} of {len(want):,} contigs found, "
                     f"{sum(len(s) for s in sk):,} sketch hashes\n")
    small = [i for i, s in enumerate(sk) if len(s) < a.min_sketch]
    judged = [i for i, s in enumerate(sk) if len(s) >= a.min_sketch]
    sys.stderr.write(f"{len(small):,} contigs too short to judge at scale {a.scale} "
                     f"(sketch < {a.min_sketch}); left in groups of their own\n")

    thresholds = [float(x) for x in str(a.containment).split(",") if x.strip()]
    write_at = a.write_at or thresholds[0]
    sub = [sk[i] for i in judged]

    jl = None
    if a.junction_loci:
        jl = pd.read_csv(a.junction_loci, sep="\t", dtype=str)
        jl = jl[jl["contig"].isin(set(names))]

    if len(thresholds) > 1:
        print(f"\n{'containment':>11} {'groups':>9} {'collapse':>9} {'largest':>8} "
              + (f"{'junctions kept':>15}" if jl is not None else ""), file=sys.stderr)
    chosen = None
    for t in thresholds:
        groups_t, edges_t = group(sub, judged, t, a.max_postings, a.max_group)
        n_groups = len(groups_t) + len(small)
        rep_of = {}
        for members in groups_t.values():
            idx = [judged[m] for m in members]
            rep = names[max(idx, key=lambda i: lens[i])]
            for i in idx:
                rep_of[names[i]] = rep
        for i in small:
            rep_of[names[i]] = names[i]
        if t == write_at or chosen is None:
            chosen = (groups_t, edges_t)
        if len(thresholds) > 1:
            big = max((len(v) for v in groups_t.values()), default=1)
            jtxt = ""
            if jl is not None:
                tot = jl["junction_class"].nunique()
                kpt = jl[jl["contig"].map(rep_of) == jl["contig"]]["junction_class"].nunique()
                jtxt = f"{kpt / max(tot, 1):>14.1%}"
            print(f"{t:>11.2f} {n_groups:>9,} {len(names) / max(n_groups, 1):>8.2f}x "
                  f"{big:>8,} {jtxt}", file=sys.stderr)
    groups, edges = chosen
    rows, gid = [], 0
    for members in groups.values():
        gid += 1
        idx = [judged[m] for m in members]
        rep = max(idx, key=lambda i: lens[i])
        for i in idx:
            rows.append(dict(contig=names[i], length=lens[i], group=f"G{gid:07d}",
                             group_size=len(idx), representative=names[rep]))
    for i in small:
        gid += 1
        rows.append(dict(contig=names[i], length=lens[i], group=f"G{gid:07d}",
                         group_size=1, representative=names[i]))
    out = pd.DataFrame(rows)
    out.to_csv(a.out_groups, sep="\t", index=False)

    sizes = out.groupby("group").size()
    print(f"\n{len(out):,} contigs -> {len(sizes):,} groups ({len(out) / max(len(sizes), 1):.2f}x), "
          f"{edges:,} merging edges", file=sys.stderr)
    print(f"  largest group {int(sizes.max())}, groups of 1: {int((sizes == 1).sum()):,} "
          f"({(sizes == 1).mean():.1%})", file=sys.stderr)
    for lo, hi in ((2, 2), (3, 5), (6, 20), (21, 10 ** 9)):
        n = int(((sizes >= lo) & (sizes <= hi)).sum())
        if n:
            print(f"  groups of {lo}-{hi if hi < 10**9 else '+'}: {n:,}", file=sys.stderr)

    if a.clusters:
        cl = pd.read_csv(a.clusters, sep="\t", header=None, names=["rep", "member"], dtype=str)
        here = cl[cl["member"].isin(set(out["contig"]))]
        print(f"\nexisting derep over the same contigs: {here['rep'].nunique():,} clusters for "
              f"{len(here):,} members ({len(here) / max(here['rep'].nunique(), 1):.2f}x)", file=sys.stderr)

    if jl is not None:
        rep_of = dict(zip(out["contig"], out["representative"]))
        total = jl["junction_class"].nunique()
        kept = jl[jl["contig"].map(rep_of) == jl["contig"]]["junction_class"].nunique()
        print(f"\njunctions: {total:,} classes on these contigs; keeping one representative per "
              f"group leaves {kept:,} ({kept / max(total, 1):.1%})", file=sys.stderr)
        print(f"  {total - kept:,} classes would have no contig left in the catalogue: "
              f"dereplication has to be junction-aware" if kept < total * 0.99 else
              "  almost nothing is lost: a plain representative choice is safe", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
