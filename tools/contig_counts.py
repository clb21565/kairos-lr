#!/usr/bin/env python3
"""
Only the contig table of count_features.py, in parallel: <sample>.contig_counts.tsv.

For a count_features job that wrote its breakpoint, junction-class and empty-site tables and was
then killed in the contig step (AAAS11, 2026-12-20: the 48 h limit, 11 h of it the empty sites).
It calls count_features.py's own Counter.contig_own on every contigs.bed group, in the same order,
and writes the same columns with the same float format, so the table is the one the full job
would have written. Contigs are split across --threads processes, each with its own BAM handle.

  python tools/contig_counts.py --bam results/assess/AAAS11/AAAS11.bam --sample AAAS11 \\
      --read-type ont --contigs results/detect/aalborg_w.features/contigs.bed --min-mapq 20 \\
      --threads 16 --out results/assess/AAAS11/AAAS11.contig_counts.tsv

--min-mapq must be the run's assess.min_mapq (20 unless the config changes it).
"""

import argparse
import os
import sys
from multiprocessing import Pool
from types import SimpleNamespace

import pandas as pd
import pysam

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import count_features as cf  # noqa: E402

COLS = ["sample", "read_type", "contig", "own_bp", "reads", "depth", "breadth"]
_counter = None


def _init(bam, min_mapq):
    global _counter
    _counter = cf.Counter(pysam.AlignmentFile(bam), SimpleNamespace(min_mapq=min_mapq, junctions="",
                                                                    read_type="ont"))


def _work(chunk):
    return [_counter.contig_own(contig, iv) for contig, iv in chunk]


def groups(contigs_bed):
    own = pd.read_csv(contigs_bed, sep="\t", header=None, names=["contig", "start", "end"])
    return [(c, list(zip(d["start"], d["end"]))) for c, d in own.groupby("contig", sort=False)]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bam", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--read-type", required=True, choices=["short_pe", "short_se", "ont", "hifi"])
    p.add_argument("--contigs", required=True, help="contigs.bed from build_features.py")
    p.add_argument("--min-mapq", type=int, required=True, help="the run's assess.min_mapq")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--chunk", type=int, default=200, help="contigs per task")
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)

    g = groups(a.contigs)
    chunks = [g[i:i + a.chunk] for i in range(0, len(g), a.chunk)]
    print(f"{a.sample}: {len(g)} contigs in {len(chunks)} chunks, {a.threads} processes", file=sys.stderr)
    stats = []
    with Pool(a.threads, initializer=_init, initargs=(a.bam, a.min_mapq)) as pool:
        for i, res in enumerate(pool.imap(_work, chunks)):       # imap keeps contigs.bed order
            stats += res
            if (i + 1) % max(1, len(chunks) // 20) == 0:
                print(f"  {i + 1}/{len(chunks)} chunks", file=sys.stderr, flush=True)
    rows = [{"sample": a.sample, "read_type": a.read_type, "contig": c, **s} for (c, _), s in zip(g, stats)]
    tmp = a.out + ".tmp"
    pd.DataFrame(rows, columns=COLS).to_csv(tmp, sep="\t", index=False, float_format="%.4f")
    os.replace(tmp, a.out)                                        # never a half-written table
    print(f"{a.sample}: {len(rows)} contigs -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
