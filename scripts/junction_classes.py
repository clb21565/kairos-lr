#!/usr/bin/env python3
"""
kairos junction-classes | breakpoints whose junction sequence occurs more than once in the catalogue

A junction read can only say "this junction sequence is in the sample". When the same sequence
(host flank + start of the shared segment) occurs in several catalogue contigs, the aligner
places each read on one copy at random, or ties it (MAPQ 0), so per-contig counts lose reads
and an "absent" call can be wrong. The original kairos assess avoided this by dereplicating its
150 bp windows before salmon; this is the same idea, applied to the BAM kairos-lr already has.

For every breakpoint the window of +-(--half) bp around it is aligned back to the whole
catalogue (mappy, secondary hits kept). Every full-length hit with identity >=
--min-identity is a locus that carries the same junction: contig, junction position, strand.
Loci within --snap bp on one contig are merged, and breakpoints sharing a locus are joined, so
a junction class is a set of breakpoints plus every locus of their windows. count_features.py
then counts spanning reads at all loci of a class, ties included (they can only tie between
copies of the class), and detect_state.py uses the class count for its breakpoints.

  status  unique   the window occurs once (its own locus): nothing changes for it
          shared   the window occurs at >= 2 loci
          repeat   the window's own locus was not found (seeds too repetitive for minimap2) or it
                   had more than --max-loci hits: the class is incomplete; treated as shared

Outputs:
  junction_classes.tsv  bp_id, junction_class, status, n_loci, n_contigs, n_bps
  junction_loci.tsv     junction_class, contig, pos, strand, bp_ids (only classes with >= 2 loci;
                        what count_features.py counts at)

The window should be the read's scale, because a class claims "a read across this junction cannot
tell these loci apart". For 150 bp short reads that is +-75 bp. A long read crossing the junction
carries kilobases of flank and is placed uniquely (MAPQ > 0) wherever the copies differ within
that reach, so +-75 bp windows join loci the reads never confused: pooled counts lose the host
resolution long reads exist for, and call.shared_junction blocks absent calls for nothing. Long-read
runs therefore use a wider window (assess.junction_class_half.long); --preset auto aligns windows
up to 500 bp with the sr preset and longer ones with asm5 (assembly-to-reference, < 1% divergence).

Coordinates are 0-based; a junction at pos lies between bases pos-1 and pos.
"""

import argparse
import collections
import sys
from concurrent.futures import ThreadPoolExecutor

import mappy
import pandas as pd
import pysam


def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Group breakpoints whose junction windows occur at the same loci.",
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--catalogue", required=True, help="catalogue FASTA (indexed, .fai next to it)")
    p.add_argument("--breakpoints", required=True, help="breakpoints.tsv from build_features.py")
    p.add_argument("--half", type=int, default=75,
                   help="window half width around each breakpoint: the read's scale (75 short, ~1000 long)")
    p.add_argument("--preset", default="auto",
                   help="mappy preset for the windows; auto: sr up to a 500 bp window, asm5 beyond")
    p.add_argument("--min-identity", type=float, default=0.99, help="identity of a full-length window hit")
    p.add_argument("--end-tolerance", type=int, default=3, help="query bp a full-length hit may leave unaligned")
    p.add_argument("--max-loci", type=int, default=500, help="hits kept per window (more: status repeat)")
    p.add_argument("--snap", type=int, default=10, help="loci within this distance on one contig are one")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--out-classes", required=True)
    p.add_argument("--out-loci", required=True)
    return p.parse_args(argv)


def hit_loci(aligner, seq, jq, a, buf=None):
    """Full-length, high-identity hits of a window -> ([(contig, junction pos, strand)], saturated)."""
    out = []
    for h in aligner.map(seq, buf=buf):
        if h.q_st > a.end_tolerance or h.q_en < len(seq) - a.end_tolerance:
            continue
        if h.blen == 0 or h.mlen / h.blen < a.min_identity:
            continue
        off = jq - h.q_st
        pos = h.r_st + off if h.strand == 1 else h.r_en - off
        out.append((h.ctg, pos, "+" if h.strand == 1 else "-"))
    return out, len(out) > a.max_loci


class UnionFind:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def classify(bps, hits, saturated, snap):
    """bps: DataFrame (bp_id, contig, pos); hits: bp_id -> [(contig, pos, strand)].

    Returns (classes per breakpoint, loci rows)."""
    # every breakpoint's own locus is a locus, found or not
    own = {r.bp_id: (r.contig, int(r.pos)) for r in bps.itertuples(index=False)}
    raw = collections.defaultdict(list)           # contig -> [(pos, strand, bp_id or None, source bp)]
    for b, (c, p) in own.items():
        raw[c].append((p, "+", b, b))
    for b, hs in hits.items():
        for c, p, s in hs:
            raw[c].append((p, s, None, b))
    uf = UnionFind()
    loci = {}                                     # locus key -> dict(contig, pos, strand, bp_ids)
    for c, items in raw.items():
        items.sort(key=lambda it: (it[0], it[2] or "", it[3]))
        group, last = [], None
        for it in items + [None]:
            if it is not None and (last is None or it[0] - last <= snap):
                group.append(it)
                last = it[0]
                continue
            if group:
                key = (c, group[0][0])
                ps = sorted(g[0] for g in group)
                strands = collections.Counter(g[1] for g in group if g[2] is None) or collections.Counter("+")
                loci[key] = {"contig": c, "pos": ps[len(ps) // 2], "strand": strands.most_common(1)[0][0],
                             "bp_ids": sorted({g[2] for g in group if g[2]})}
                for g in group:
                    uf.union(("L",) + key, ("B", g[3]))
                    if g[2]:
                        uf.union(("L",) + key, ("B", g[2]))
            group, last = ([it], it[0]) if it is not None else ([], None)
    members = collections.defaultdict(lambda: {"bps": set(), "loci": []})
    for key in loci:
        members[uf.find(("L",) + key)]["loci"].append(key)
    for b in own:
        members[uf.find(("B", b))]["bps"].add(b)
    rows, lrows = [], []
    order = sorted(members.values(), key=lambda m: min(m["bps"]))
    for i, m in enumerate(order, 1):
        cid = f"JC{i:07d}"
        n_loci = len(m["loci"])
        found = all(any(h[0] == own[b][0] and abs(h[1] - own[b][1]) <= snap for h in hits.get(b, ()))
                    for b in m["bps"])
        sat = any(saturated.get(b) for b in m["bps"])
        status = "repeat" if (sat or not found) else ("shared" if n_loci > 1 else "unique")
        n_contigs = len({k[0] for k in m["loci"]})
        for b in sorted(m["bps"]):
            rows.append({"bp_id": b, "junction_class": cid, "status": status, "n_loci": n_loci,
                         "n_contigs": n_contigs, "n_bps": len(m["bps"])})
        if n_loci > 1:
            for k in sorted(m["loci"]):
                l = loci[k]
                lrows.append({"junction_class": cid, "contig": l["contig"], "pos": l["pos"],
                              "strand": l["strand"], "bp_ids": ",".join(l["bp_ids"])})
    return (pd.DataFrame(rows, columns=["bp_id", "junction_class", "status", "n_loci", "n_contigs", "n_bps"]),
            pd.DataFrame(lrows, columns=["junction_class", "contig", "pos", "strand", "bp_ids"]))


def main(argv=None):
    a = parse_args(argv)
    bps = pd.read_csv(a.breakpoints, sep="\t", dtype={"bp_id": str})
    fa = pysam.FastaFile(a.catalogue)
    lens = dict(zip(fa.references, fa.lengths))
    sys.stderr.write(f"indexing {a.catalogue}\n")
    preset = a.preset if a.preset != "auto" else ("sr" if 2 * a.half <= 500 else "asm5")
    aligner = mappy.Aligner(a.catalogue, preset=preset, best_n=a.max_loci + 1, n_threads=a.threads)
    if not aligner:
        sys.exit(f"could not index {a.catalogue}")
    sys.stderr.write(f"mapping {len(bps)} junction windows (+-{a.half} bp, preset {preset})\n")

    # pysam FastaFile is not thread-safe: read all windows first
    rows = []
    for r in bps[["bp_id", "contig", "pos"]].itertuples(index=False):
        s0, s1 = max(0, r.pos - a.half), min(lens[r.contig], r.pos + a.half)
        rows.append((r.bp_id, fa.fetch(r.contig, s0, s1).upper(), r.pos - s0))

    def work(chunk):
        buf = mappy.ThreadBuffer()
        return {b: hit_loci(aligner, seq, jq, a, buf) for b, seq, jq in chunk}

    size = max(1, len(rows) // (a.threads * 8) + 1)
    chunks = [rows[i:i + size] for i in range(0, len(rows), size)]
    hits, saturated = {}, {}
    with ThreadPoolExecutor(max_workers=a.threads) as ex:
        for res in ex.map(work, chunks):
            for b, (hs, sat) in res.items():
                hits[b], saturated[b] = hs, sat
    classes, loci = classify(bps, hits, saturated, a.snap)
    classes.to_csv(a.out_classes, sep="\t", index=False)
    loci.to_csv(a.out_loci, sep="\t", index=False)
    st = classes["status"].value_counts()
    sys.stderr.write(f"{len(classes)} breakpoints in {classes['junction_class'].nunique()} junction classes: "
                     + ", ".join(f"{k} {v}" for k, v in st.items())
                     + f"; {len(loci)} loci counted in shared classes\n")


if __name__ == "__main__":
    main()
