#!/usr/bin/env python3
"""How much of a contig is sequence that also sits on other catalogue contigs?

Exact canonical k-mers, two questions:

  between the chosen contigs   containment matrix: the fraction of A's k-mers that are also in B
                               (containment, not Jaccard: these contigs differ a lot in length)
  against the whole catalogue  for every k-mer of a chosen contig, how many catalogue contigs
                               carry it. A contig whose k-mers all sit elsewhere cannot take a
                               read at MAPQ > 0, so its own depth and breadth stay near zero and
                               detect_state calls it not_detected however abundant it is.

Reported per contig: the fraction of its k-mers found on another contig, how many other contigs
carry any of them, and the fraction of its `--read-len` windows in which *every* k-mer is shared
(no unique anchor: a read from there cannot be placed on this contig rather than its copies).

With --sample N a random N contigs stand in for the catalogue and --out-summary describes the
whole of it: what share of it can carry an attributable read at all. Worth knowing before an
analysis that depends on attribution, not after.

Exact k-mers are a lower bound on the problem: at 99% identity only 0.99^k of k-mers survive
intact, while an aligner still places (and ties) the read. Compare tools/compare_pairs.py and the
minimap2 check in the sbr_deep README for the alignment-level view.

    python tools/kmer_redundancy.py --catalogue cat.fasta.gz --contigs names.txt \\
        --out-contigs red.tsv --out-matrix containment.tsv [-k 31] [--read-len 150]
    python tools/kmer_redundancy.py --catalogue cat.fasta.gz --sample 5000 \\
        --out-contigs profile.tsv --out-summary profile.summary.tsv
"""
import argparse
import gzip
import io
import random
import sys

import numpy as np

CODE = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    CODE[b] = i
    CODE[b + 32] = i


def opener(path):
    return gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")


def fasta(path):
    """(name, sequence bytes) for every record; name is the header up to the first space."""
    name, buf = None, []
    with opener(path) as fh:
        for line in io.BufferedReader(fh, 1 << 20):
            if line[:1] == b">":
                if name is not None:
                    yield name, b"".join(buf)
                name, buf = line[1:].split()[0].decode(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, b"".join(buf)


def kmers(seq, k):
    """Canonical k-mers of one sequence as uint64, k <= 32; windows with N are dropped."""
    c = CODE[np.frombuffer(seq, dtype=np.uint8)]
    m = len(c) - k + 1
    if m <= 0:
        return np.empty(0, dtype=np.uint64)
    cu = c.astype(np.uint64)
    rc = (np.uint64(3) - cu) & np.uint64(3)          # complement; invalid handled by the mask
    fwd = np.zeros(m, dtype=np.uint64)
    rev = np.zeros(m, dtype=np.uint64)
    four = np.uint64(4)
    for j in range(k):                                # fwd: base j of the window, most significant
        fwd = fwd * four + cu[j:j + m]
    for t in range(k - 1, -1, -1):                    # rev: the window read on the other strand
        rev = rev * four + rc[t:t + m]
    ok = np.ones(m, dtype=bool)
    bad = np.flatnonzero(c == 4)
    if bad.size:                                      # a window is bad if it holds any non-ACGT
        cum = np.cumsum(c == 4)                       # window i is c[i:i+k]
        ok = (cum[k - 1:] - np.concatenate(([0], cum[:m - 1]))) == 0
    return np.minimum(fwd, rev)[ok]


def reservoir(path, n, seed=0, min_length=0):
    """A uniform random n contigs of the catalogue, in one read-only pass."""
    rng = random.Random(seed)
    keep, seen = [], 0
    for name, seq in fasta(path):
        if len(seq) < min_length:
            continue
        seen += 1
        if len(keep) < n:
            keep.append((name, seq))
        else:
            j = rng.randrange(seen)
            if j < n:
                keep[j] = (name, seq)
    return keep, seen


def summarise(df, read_len):
    """One row describing the catalogue the sample was drawn from."""
    bp = df["length"].sum()
    w = df["length"] / bp if bp else df["length"]
    blind = df["frac_windows_no_unique_anchor"]
    return {
        "contigs_sampled": len(df),
        "bases_sampled": int(bp),
        "median_frac_shared": round(float(df["frac_shared"].median()), 4),
        "frac_of_bases_shared": round(float((df["frac_shared"] * w).sum()), 4),
        "contigs_fully_blind": int((blind >= 0.999).sum()),
        "frac_contigs_fully_blind": round(float((blind >= 0.999).mean()), 4),
        "frac_contigs_mostly_blind": round(float((blind > 0.5).mean()), 4),
        "frac_bases_blind": round(float((blind * w).sum()), 4),
        "median_contigs_on_a_kmer": int(df["median_contigs_on_a_kmer"].median()),
        "read_len": read_len,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", required=True, help="FASTA (.gz allowed) of every contig")
    ap.add_argument("--contigs", help="file with one contig name per line")
    ap.add_argument("--sample", type=int, help="instead: profile this many random contigs")
    ap.add_argument("--seed", type=int, default=0, help="for --sample")
    ap.add_argument("--min-length", type=int, default=0, help="for --sample: skip shorter contigs")
    ap.add_argument("-k", type=int, default=31, help="k-mer size, at most 32")
    ap.add_argument("--read-len", type=int, default=150, help="window for the no-unique-anchor fraction")
    ap.add_argument("--out-contigs", required=True)
    ap.add_argument("--out-summary", default="", help="one row describing the whole catalogue")
    ap.add_argument("--out-matrix", default="", help="containment matrix between the chosen contigs")
    ap.add_argument("--out-fasta", default="", help="write the chosen contigs out as well")
    ap.add_argument("--progress", type=int, default=200_000, help="catalogue contigs between messages")
    a = ap.parse_args(argv)
    if not 1 <= a.k <= 32:
        sys.exit("k must be between 1 and 32")
    if bool(a.contigs) == bool(a.sample):
        sys.exit("give either --contigs or --sample")

    # pass 1: the chosen contigs
    seqs, km = {}, {}
    if a.sample:
        if a.out_matrix and a.sample > 200:
            sys.exit("--out-matrix is n x n; not with a sample this large")
        picked, seen = reservoir(a.catalogue, a.sample, a.seed, a.min_length)
        print(f"sampled {len(picked)} of {seen:,} contigs"
              + (f" at least {a.min_length} bp" if a.min_length else ""), file=sys.stderr)
        names = []
        for name, seq in picked:
            seqs[name], km[name] = seq, kmers(seq, a.k)
            names.append(name)
    else:
        want = [x.strip() for x in open(a.contigs) if x.strip()]
        wset = set(want)
        for name, seq in fasta(a.catalogue):
            if name in wset:
                seqs[name] = seq
                km[name] = kmers(seq, a.k)
                if len(seqs) == len(wset):
                    break
        missing = [c for c in want if c not in seqs]
        if missing:
            print(f"not in the catalogue: {', '.join(missing)}", file=sys.stderr)
        names = [c for c in want if c in seqs]
    if a.out_fasta:
        with open(a.out_fasta, "w") as fh:
            for n in names:
                fh.write(f">{n}\n{seqs[n].decode()}\n")

    # every distinct k-mer of the chosen set, sorted: the lookup table for pass 2
    allk = np.unique(np.concatenate([km[n] for n in names])) if names else np.empty(0, np.uint64)
    ncontigs = np.zeros(len(allk), dtype=np.int32)    # catalogue contigs carrying it
    print(f"{len(names)} contigs, {len(allk):,} distinct {a.k}-mers", file=sys.stderr)

    # pass 2: how many catalogue contigs carry each of them
    for i, (name, seq) in enumerate(fasta(a.catalogue), 1):
        if len(seq) < a.k:
            continue
        ck = kmers(seq, a.k)
        if ck.size:
            ix = np.searchsorted(allk, ck)
            ok = ix < len(allk)
            ix = ix[ok]
            ix = ix[allk[ix] == ck[ok]]               # keep real matches, drop near misses
            if ix.size:                               # one vote per contig, not per copy
                ncontigs[np.unique(ix)] += 1
        if a.progress and i % a.progress == 0:
            print(f"  {i:,} catalogue contigs", file=sys.stderr)

    rows = []
    for n in names:
        q = km[n]
        cnt = ncontigs[np.searchsorted(allk, q)]
        shared = cnt > 1                              # also on at least one other contig
        win = max(1, a.read_len - a.k + 1)
        if len(shared) >= win:                        # windows whose k-mers are all shared
            cs = np.concatenate(([0], np.cumsum(~shared)))
            no_anchor = float(np.mean((cs[win:] - cs[:-win]) == 0))
        else:
            no_anchor = float(np.all(shared)) if len(shared) else float("nan")
        rows.append(dict(contig=n, length=len(seqs[n]), n_kmers=len(q),
                         frac_shared=round(float(shared.mean()), 4) if len(q) else float("nan"),
                         max_contigs_on_a_kmer=int(cnt.max()) if len(q) else 0,
                         median_contigs_on_a_kmer=int(np.median(cnt)) if len(q) else 0,
                         frac_windows_no_unique_anchor=round(no_anchor, 4)))
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(a.out_contigs, sep="\t", index=False)
    if a.out_summary:
        s = summarise(df, a.read_len)
        pd.DataFrame([s]).to_csv(a.out_summary, sep="\t", index=False)
        print(f"{s['frac_of_bases_shared']:.1%} of the sampled bases sit on another contig too; "
              f"{s['frac_contigs_fully_blind']:.1%} of contigs have no unique "
              f"{a.read_len} bp window anywhere", file=sys.stderr)

    if a.out_matrix:
        sets = {n: np.unique(km[n]) for n in names}
        mat = pd.DataFrame(index=names, columns=names, dtype=float)
        for x in names:
            for y in names:
                mat.loc[x, y] = (round(float(np.isin(sets[x], sets[y], assume_unique=True).mean()), 4)
                                 if len(sets[x]) else float("nan"))
        mat.to_csv(a.out_matrix, sep="\t")
    return 0


if __name__ == "__main__":
    sys.exit(main())
