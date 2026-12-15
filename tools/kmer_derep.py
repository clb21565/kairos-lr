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


def greedy_cover(sketches, order, novelty, min_sketch=5):
    """Keep a contig when enough of its content is not in the reference yet.

    Single linkage asks "is this contig like that one"; transitivity then chains unrelated
    sequences through intermediates, and on the SBR event contigs that produced a group of
    12,039. This asks a different question -- "does this contig add anything" -- which has no
    transitivity to exploit: a contig is kept against the reference built so far, never against
    one neighbour. Longest first, so representatives are the most complete assemblies.

    Returns (kept indices, assignment of every index to a kept index)."""
    covered = set()
    kept, owner = [], {}
    index = collections.defaultdict(list)          # hash -> kept contigs carrying it
    for i in order:
        s = sketches[i]
        if len(s) < min_sketch:
            # too few hashes to judge: folding on 1-4 of them is a coin toss, and a wrong fold
            # silently deletes a contig from the reference. Keep it and say how many.
            kept.append(i)
            owner[i] = i
            continue
        new = sum(1 for h in s if h not in covered)
        if new >= novelty * len(s):
            kept.append(i)
            owner[i] = i
            for h in s:
                covered.add(h)
                index[h].append(i)
        else:                                      # folded in: whichever kept contig holds most of it
            votes = collections.Counter()
            for h in s:
                for j in index[h]:
                    votes[j] += 1
            owner[i] = votes.most_common(1)[0][0] if votes else i
            if owner[i] == i:
                kept.append(i)
    return kept, owner


def junction_topup(jl, names, owner, lens, name_to_i):
    """Add back one carrier for every junction class the kept set no longer holds.

    A contig whose only novelty is a junction can fall under the novelty bar, and losing it
    deletes a detected event from the catalogue outright. Cheap to repair exactly, so repair it
    exactly rather than tuning a threshold until it mostly works."""
    kept = {i for i, o in owner.items() if o == i}
    added = 0
    for cls, g in jl.groupby("junction_class"):
        idx = [name_to_i[c] for c in g["contig"] if c in name_to_i]
        if idx and not any(owner[i] == i for i in idx):
            best = max(idx, key=lambda i: lens[i])
            owner[best] = best
            kept.add(best)
            added += 1
    return added


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--contigs", default="", help="one contig name per line")
    ap.add_argument("--all", action="store_true",
                    help="every contig in the catalogue, not a named subset. The subset only "
                         "removes competitors inside itself: reads are mapped against the whole "
                         "catalogue, so only this measures what a read actually competes with")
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
    ap.add_argument("--method", choices=["greedy", "linkage"], default="greedy",
                    help="greedy: keep a contig when it adds content the reference lacks. "
                         "linkage: single-linkage clustering by --containment (it chains)")
    ap.add_argument("--novelty", default="0.2",
                    help="greedy: fraction of a contig's content that must be new to keep it; "
                         "a comma-separated list sweeps them")
    ap.add_argument("--junction-loci", default="", help="measure what one representative would lose")
    ap.add_argument("--clusters", default="", help="existing derep clusters.tsv, to compare with")
    ap.add_argument("--progress", type=int, default=200_000)
    ap.add_argument("--out-groups", default="")
    ap.add_argument("--out-fasta", default="",
                    help="the kept contigs, as a dereplicated catalogue")
    ap.add_argument("--out-clusters", default="",
                    help="representative<TAB>member for every contig, mmseqs cluster.tsv layout")
    a = ap.parse_args(argv)

    if bool(a.contigs) == bool(a.all):
        sys.exit("give either --contigs or --all")
    want = None if a.all else {x.strip() for x in open(a.contigs) if x.strip()}
    names, lens, sk = [], [], []
    for i, (name, seq) in enumerate(fasta(a.catalogue), 1):
        if want is None or name in want:
            names.append(name)
            lens.append(len(seq))
            sk.append(sketch(seq, a.k, a.scale))
            if want is not None and len(names) == len(want):
                break
        if a.progress and i % a.progress == 0:
            sys.stderr.write(f"  {i:,} contigs read\n")
    sys.stderr.write(f"{len(names):,} of {len(want) if want else len(names):,} contigs found, "
                     f"{sum(len(s) for s in sk):,} sketch hashes\n")
    small = [i for i, s in enumerate(sk) if len(s) < a.min_sketch]
    judged = [i for i, s in enumerate(sk) if len(s) >= a.min_sketch]
    sys.stderr.write(f"{len(small):,} of {len(names):,} contigs "
                     f"({len(small) / max(len(names), 1):.0%}) are too short to judge at scale "
                     f"{a.scale} (sketch < {a.min_sketch}) and are kept as they are. A finer "
                     f"--scale judges more of them; collapse is only measured over the rest.\n")

    par = a.novelty if a.method == "greedy" else a.containment
    thresholds = [float(x) for x in str(par).split(",") if x.strip()]
    write_at = a.write_at or thresholds[0]
    sub = [sk[i] for i in judged]

    jl = None
    if a.junction_loci:
        jl = pd.read_csv(a.junction_loci, sep="\t", dtype=str)
        jl = jl[jl["contig"].isin(set(names))]

    name_to_i = {n: i for i, n in enumerate(names)}
    label = "novelty" if a.method == "greedy" else "containment"
    if len(thresholds) > 1:
        print(f"\n{label:>11} {'kept':>9} {'collapse':>9} {'largest':>8} "
              + (f"{'junctions':>11} {'top-up':>8}" if jl is not None else ""), file=sys.stderr)
    chosen = None
    for t in thresholds:
        if a.method == "greedy":
            order = sorted(range(len(names)), key=lambda i: -lens[i])
            _, owner = greedy_cover(sk, order, t, a.min_sketch)
            before = sum(1 for i, o in owner.items() if o == i)
            added = junction_topup(jl, names, owner, lens, name_to_i) if jl is not None else 0
            rep_of = {names[i]: names[owner[i]] for i in range(len(names))}
            n_groups = before + added
            big = max(collections.Counter(owner.values()).values(), default=1)
        else:
            groups_t, _ = group(sub, judged, t, a.max_postings, a.max_group)
            rep_of, added = {}, 0
            for members in groups_t.values():
                idx = [judged[m] for m in members]
                rep = names[max(idx, key=lambda i: lens[i])]
                for i in idx:
                    rep_of[names[i]] = rep
            for i in small:
                rep_of[names[i]] = names[i]
            n_groups = len(groups_t) + len(small)
            big = max((len(v) for v in groups_t.values()), default=1)
        if t == write_at or chosen is None:
            chosen = rep_of
        if len(thresholds) > 1:
            jtxt = ""
            if jl is not None:
                tot = jl["junction_class"].nunique()
                kpt = jl[jl["contig"].map(rep_of) == jl["contig"]]["junction_class"].nunique()
                jtxt = f"{kpt / max(tot, 1):>10.1%} {added:>8,}"
            print(f"{t:>11.2f} {n_groups:>9,} {len(names) / max(n_groups, 1):>8.2f}x "
                  f"{big:>8,} {jtxt}", file=sys.stderr)
    rep_of = chosen
    rows = []
    size = collections.Counter(rep_of.values())
    for i, n in enumerate(names):
        rows.append(dict(contig=n, length=lens[i], representative=rep_of[n],
                         group_size=size[rep_of[n]], kept=int(rep_of[n] == n)))
    out = pd.DataFrame(rows)
    out["group"] = out["representative"]
    if not (a.out_groups or a.out_fasta or a.out_clusters):
        sys.exit("give at least one of --out-groups, --out-fasta, --out-clusters")

    if a.out_clusters:
        with open(a.out_clusters, "w") as fh:
            for n in names:                      # the representative's own row first, as mmseqs writes it
                if rep_of[n] == n:
                    fh.write(f"{n}\t{n}\n")
            for n in names:
                if rep_of[n] != n:
                    fh.write(f"{rep_of[n]}\t{n}\n")

    if a.out_fasta:
        keep = {n for n in names if rep_of[n] == n}
        written = 0
        with open(a.out_fasta, "w") as fh:
            for name, seq in fasta(a.catalogue):
                if name in keep:
                    fh.write(f">{name}\n{seq.decode()}\n")
                    written += 1
        sys.stderr.write(f"wrote {written:,} contigs to {a.out_fasta}\n")
    if a.out_groups:
        out.to_csv(a.out_groups, sep="\t", index=False)

    sizes = out.groupby("group").size()
    print(f"\n{len(out):,} contigs -> {len(sizes):,} kept "
          f"({len(out) / max(len(sizes), 1):.2f}x)", file=sys.stderr)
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
