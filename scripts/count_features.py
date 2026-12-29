#!/usr/bin/env python3
"""
kairos count-features | read counts at breakpoints, flanks and empty sites for one sample

Input is the sample's reads mapped to the whole catalogue (sorted, indexed BAM) and the
features from build_features.py. For each breakpoint:

  span         reads aligned across the breakpoint with at least --overhang bp on both sides
  bridge       read pairs with one mate in the contig's own flank and the other in the shared
               segment, neither spanning the breakpoint (paired-end only)
  window_reads reads with >= --window-min-aligned bp aligned inside the window of +-
               --window-half bp around the breakpoint (kairos assess: 150 bp windows, 75 bp of
               context + 75 bp of shared sequence, reads aligned >= 100 bp, so >= 25 bp on each
               side). Counted from the same catalogue alignments; reported, not used in calls.
  window_reads_tied  reads that pass the same window rule but have MAPQ < --junction-min-mapq
               (MAPQ 0 by default): the aligner found equally good placements elsewhere, e.g. a
               sister contig identical across the junction. Primary only, so each tied read lands
               on one of its equal copies at random. Metadata; not used in calls.
  flank_depth  mean depth over the breakpoint's own flank (sets the detection limit)

for each event contig (contigs.bed: the contig minus all its regions and shared segments):

  own_bp       length of that own sequence
  reads        reads with an alignment start in it (MAPQ >= --min-mapq)
  depth        mean depth over it
  breadth      fraction of its bases covered by at least one read

for each shared junction class (--junction-loci, from junction_classes.py: the same junction
window at several catalogue loci):

  span         reads spanning the junction at any locus of the class, ties (MAPQ 0) included:
               the copies are identical over the window, so a tie can only be between them
  loci_with_reads  loci of the class with at least one such read

and for each empty site (contig with its shared segment removed):

  empty_split  reads whose alignment jumps from the left flank straight to the right flank,
               as one large deletion or as a split (supplementary, SA tag) alignment
               (long reads; short reads from aligners that report SA, e.g. bwa-mem2)
  empty_pairs  read pairs with one mate in each flank and an insert that is the segment
               length longer than normal (paired-end only)
  empty_remap  second pass (short reads, --junctions): reads near the segment ends that are
               soft-clipped by at least --overhang bp, or unmapped with the mate nearby, are
               realigned (mappy, sr preset) to the junction windows and empty-site sequences
               together; those aligned across the empty-site junction count here. This gives
               split-read evidence for aligners that only soft-clip (strobealign).
  empty        templates with any of the above, each counted once

Junction evidence (span, bridge, empty_*) uses --junction-min-mapq; flank depth uses --min-mapq.
Junction reads lie partly in shared sequence, so aligners give them modest MAPQ (strobealign:
~15 for a read with 50 bp of own flank) even when the placement is clear; the junction threshold
only has to exclude ties (MAPQ 0). Only primary alignments (and, for empty sites, supplementary
pieces) are used; secondary, duplicate and QC-fail reads are skipped.
Coordinates are 0-based, half-open, as in build_features.py.

--threads N splits the breakpoints, classes, empty sites and contigs into chunks of --chunk
features and counts them in N processes, each with its own BAM handle. Results are put back in
input order, so the tables are byte-identical whatever N and --chunk are.
"""

import argparse
import multiprocessing
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import mappy
import numpy as np
import pandas as pd
import pysam

SHORT_TYPES = {"short_pe", "short_se"}
REF_OPS = {0, 2, 3, 7, 8}            # M, D, N, =, X consume the reference
MAX_LENGTHS = 100000                  # reads that set mean_read_len
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Count reads at breakpoints, flanks and empty sites for one sample.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--read-type", required=True, choices=["short_pe", "short_se", "ont", "hifi"])
    parser.add_argument("--breakpoints", required=True, help="breakpoints.tsv from build_features.py")
    parser.add_argument("--flanks", required=True, help="flanks.bed from build_features.py")
    parser.add_argument("--empty-sites", required=True, help="empty_sites.tsv from build_features.py")
    parser.add_argument("--contigs", required=True, help="contigs.bed from build_features.py")
    parser.add_argument("--overhang", type=int, default=25,
                        help="aligned bp needed on each side of a breakpoint / empty-site junction")
    parser.add_argument("--min-mapq", type=int, default=20, help="MAPQ for flank depth")
    parser.add_argument("--junction-min-mapq", type=int, default=1,
                        help="MAPQ for junction evidence (spanning reads, bridging pairs, empty sites)")
    parser.add_argument("--max-insert", type=int, default=1000,
                        help="largest insert size for a bridging read pair")
    parser.add_argument("--max-gap", type=int, default=10,
                        help="deletions up to this size do not break a spanning alignment")
    parser.add_argument("--empty-tolerance", type=int, default=50,
                        help="how far (bp) an alignment break may be from the empty-site junction")
    parser.add_argument("--window-half", type=int, default=75,
                        help="half width of the kairos assess window around each breakpoint")
    parser.add_argument("--window-min-aligned", type=int, default=100,
                        help="aligned bp inside the window for a read to count in window_reads")
    parser.add_argument("--junctions", default="",
                        help="junctions.fa from build_features.py; enables the second pass (short reads)")
    parser.add_argument("--junction-loci", default="",
                        help="junction_loci.tsv from junction_classes.py; counts each shared class")
    parser.add_argument("--threads", type=int, default=1,
                        help="processes; the output does not depend on it")
    parser.add_argument("--chunk", type=int, default=200, help="features per task")
    parser.add_argument("--out-classes", default="", help="junction_class_counts.tsv (with --junction-loci)")
    parser.add_argument("--out-breakpoints", required=True)
    parser.add_argument("--out-empty-sites", required=True)
    parser.add_argument("--out-contigs", required=True)
    return parser.parse_args(argv)


def usable(read, min_mapq, supplementary=False):
    if read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail:
        return False
    if read.is_supplementary and not supplementary:
        return False
    return read.mapping_quality >= min_mapq


def merged_blocks(read, max_gap):
    """Aligned reference blocks, with deletions of up to max_gap bp bridged."""
    out = []
    for s, e in read.get_blocks():
        if out and s - out[-1][1] <= max_gap:
            out[-1][1] = e
        else:
            out.append([s, e])
    return out


def spans(read, pos, overhang, max_gap):
    return any(s <= pos - overhang and e >= pos + overhang for s, e in merged_blocks(read, max_gap))


def ref_len(cigar):
    return sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in "MDN=X")


def mate_end(read):
    """Reference end of the mate: from the MC tag when present, else assume an ungapped mate."""
    if read.has_tag("MC"):
        return read.next_reference_start + ref_len(read.get_tag("MC"))
    return read.next_reference_start + read.query_length


class Counter:
    def __init__(self, bam, args):
        self.bam = bam
        self.a = args
        self.paired = args.read_type == "short_pe"
        self.read_lengths = []
        self.remapper = None
        if args.junctions and args.read_type in SHORT_TYPES:
            self.remapper = mappy.Aligner(args.junctions, preset="sr")
            if not self.remapper:
                sys.exit(f"could not load {args.junctions}")

    def note_length(self, read):
        if len(self.read_lengths) < MAX_LENGTHS:
            self.read_lengths.append(read.infer_read_length() or read.query_length)

    def breakpoint(self, contig, pos, side):
        a = self.a
        span = 0
        for read in self.bam.fetch(contig, max(0, pos - 1), pos + 1):
            if usable(read, a.junction_min_mapq) and spans(read, pos, a.overhang, a.max_gap):
                span += 1
        bridge = self.bridges(contig, pos, side) if self.paired else 0
        return span, bridge

    def class_span(self, loci):
        """Spanning reads over all loci [(contig, pos), ...] of a junction class, MAPQ 0 included."""
        a = self.a
        span = with_reads = 0
        for contig, pos in loci:
            n = 0
            for read in self.bam.fetch(contig, max(0, pos - 1), pos + 1):
                if usable(read, 0) and spans(read, pos, a.overhang, a.max_gap):
                    n += 1
            span += n
            with_reads += n > 0
        return span, with_reads

    def window(self, contig, pos):
        """(reads, tied reads) with >= window_min_aligned bp aligned inside [pos - half, pos + half).

        Tied reads are primary alignments below --junction-min-mapq (ambiguous placement)."""
        a = self.a
        s, e = max(0, pos - a.window_half), pos + a.window_half
        n = tied = 0
        for read in self.bam.fetch(contig, s, e):
            if not usable(read, 0):
                continue
            inside = sum(max(0, min(b1, e) - max(b0, s)) for b0, b1 in read.get_blocks())
            if inside >= a.window_min_aligned:
                if read.mapping_quality >= a.junction_min_mapq:
                    n += 1
                else:
                    tied += 1
        return n, tied

    def bridges(self, contig, pos, side):
        """Pairs with the flank mate on the contig's own side and the other mate in the shared segment."""
        a = self.a
        n = 0
        if side == "L":    # own flank left of pos, shared segment from pos on
            start, end = max(0, pos - a.max_insert), pos
        else:              # shared segment ends at pos, own flank from pos on
            start, end = pos, pos + a.max_insert
        for read in self.bam.fetch(contig, start, end):
            if not usable(read, a.junction_min_mapq) or not read.is_paired or read.mate_is_unmapped:
                continue
            if read.next_reference_id != read.reference_id or abs(read.template_length) > a.max_insert:
                continue
            if side == "L":
                ok = (not read.is_reverse and read.mate_is_reverse and
                      read.reference_end <= pos and read.next_reference_start >= pos)
            else:
                ok = (read.is_reverse and not read.mate_is_reverse and
                      read.reference_start >= pos and mate_end(read) <= pos)
            n += ok
        return n

    def flank_depth(self, intervals):
        a = self.a
        total = sum(e - s for _, s, e in intervals)
        if total == 0:
            return float("nan")
        bases = 0
        for contig, s, e in intervals:
            for read in self.bam.fetch(contig, s, e):
                if not usable(read, a.min_mapq):
                    continue
                self.note_length(read)
                for b0, b1 in read.get_blocks():
                    bases += max(0, min(b1, e) - max(b0, s))
        return bases / total

    def contig_own(self, contig, intervals):
        """Reads, mean depth and breadth over a contig's own intervals [(s, e), ...]."""
        a = self.a
        lo, hi = min(s for s, _ in intervals), max(e for _, e in intervals)
        diff = np.zeros(hi - lo + 1, dtype=np.int32)
        mask = np.zeros(hi - lo, dtype=bool)
        for s, e in intervals:
            mask[s - lo:e - lo] = True
        reads = 0
        for read in self.bam.fetch(contig, lo, hi):
            if not usable(read, a.min_mapq):
                continue
            rs = read.reference_start
            if lo <= rs < hi and mask[rs - lo]:
                reads += 1
            for b0, b1 in read.get_blocks():
                b0, b1 = max(b0, lo), min(b1, hi)
                if b1 > b0:
                    diff[b0 - lo] += 1
                    diff[b1 - lo] -= 1
        depth = np.cumsum(diff[:-1])[mask]
        own = int(mask.sum())
        return {"own_bp": own, "reads": reads,
                "depth": float(depth.mean()) if own else float("nan"),
                "breadth": float((depth > 0).mean()) if own else float("nan")}

    def empty_site(self, es_id, contig, s, e, junction_pos):
        """Evidence (template names) for the contig without its segment [s, e)."""
        split = self.empty_split(contig, s, e)
        pairs = self.empty_pairs(contig, s, e) if self.paired else set()
        remap = (self.empty_remap(es_id, contig, s, e, junction_pos, split | pairs)
                 if self.remapper else set())
        return {"empty_split": len(split), "empty_pairs": len(pairs), "empty_remap": len(remap),
                "empty": len(split | pairs | remap)}

    def empty_pairs(self, contig, s, e):
        """Pairs with the forward mate in the left flank and the reverse mate in the right flank."""
        a = self.a
        tol, seg = a.empty_tolerance, e - s
        names = set()
        for read in self.bam.fetch(contig, max(0, s - a.max_insert), s + tol):
            if (not usable(read, a.junction_min_mapq) or not read.is_paired or read.mate_is_unmapped
                    or read.is_reverse or not read.mate_is_reverse
                    or read.next_reference_id != read.reference_id):
                continue
            if read.reference_end <= s + tol and read.next_reference_start >= e - tol \
                    and 0 < read.template_length - seg <= a.max_insert:
                names.add(read.query_name)
        return names

    def remap_candidates(self, contig, s, e):
        """Reads at the segment ends clipped towards it, or unmapped with the mate nearby."""
        a = self.a
        tol, ov = a.empty_tolerance, a.overhang
        for start, end, at_left in ((max(0, s - a.max_insert), s + tol, True),
                                    (max(0, e - tol), e + a.max_insert, False)):
            for read in self.bam.fetch(contig, start, end):
                if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
                    continue
                if read.is_unmapped:
                    yield read
                    continue
                if read.mapping_quality < a.junction_min_mapq:
                    continue
                cig = read.cigartuples
                if at_left and cig[-1][0] == 4 and cig[-1][1] >= ov and abs(read.reference_end - s) <= tol:
                    yield read
                elif not at_left and cig[0][0] == 4 and cig[0][1] >= ov and abs(read.reference_start - e) <= tol:
                    yield read

    def empty_remap(self, es_id, contig, s, e, junction_pos, seen):
        """Second pass: candidates that align across the empty-site junction of es_id."""
        a = self.a
        names = set()
        for read in self.remap_candidates(contig, s, e):
            if read.query_name in seen or read.query_name in names or not read.query_sequence:
                continue
            for h in self.remapper.map(read.query_sequence):
                if not h.is_primary:
                    continue
                if (h.ctg == es_id and h.mapq >= a.junction_min_mapq
                        and h.r_st <= junction_pos - a.overhang and h.r_en >= junction_pos + a.overhang):
                    names.add(read.query_name)
                break
        return names

    def empty_split(self, contig, s, e):
        """Reads that jump from just before s to just after e (deletion or split alignment)."""
        a = self.a
        tol, ov = a.empty_tolerance, a.overhang
        names = set()
        for read in self.bam.fetch(contig, max(0, s - tol - 1), s + tol):
            if not usable(read, a.junction_min_mapq, supplementary=True):
                continue
            # one alignment with a large deletion over the segment
            ref = read.reference_start
            for op, length in read.cigartuples:
                if op in (2, 3) and abs(ref - s) <= tol and abs(ref + length - e) <= tol:
                    if read.reference_start <= ref - ov and read.reference_end >= ref + length + ov:
                        names.add(read.query_name)
                if op in REF_OPS:
                    ref += length
            # split alignment: this piece ends at s, an SA piece starts at e on the same strand
            if (abs(read.reference_end - s) <= tol and read.reference_start <= s - ov
                    and read.has_tag("SA")):
                strand = "-" if read.is_reverse else "+"
                for sa in read.get_tag("SA").rstrip(";").split(";"):
                    rname, spos, sstrand, cigar, mapq, _ = sa.split(",")
                    sa_start = int(spos) - 1
                    if (rname == contig and sstrand == strand and int(mapq) >= a.junction_min_mapq
                            and abs(sa_start - e) <= tol and ref_len(cigar) >= ov):
                        names.add(read.query_name)
        return names


# ── one function per kind of feature: (counter, item) -> its row's counts ──────

def count_breakpoint(counter, item):
    contig, pos, side, flank = item
    span, bridge = counter.breakpoint(contig, pos, side)
    window, window_tied = counter.window(contig, pos)
    return {"span": span, "bridge": bridge, "window_reads": window, "window_reads_tied": window_tied,
            "flank_depth": counter.flank_depth(flank)}


def count_class(counter, loci):
    span, with_reads = counter.class_span(loci)
    return {"span": span, "loci_with_reads": with_reads}


def count_empty_site(counter, item):
    return counter.empty_site(*item)


def count_contig(counter, item):
    return counter.contig_own(*item)


COUNT = {"breakpoints": count_breakpoint, "classes": count_class,
         "empty sites": count_empty_site, "contigs": count_contig}

# Set before the worker processes are forked, so they share the feature lists and the second-pass
# index instead of each getting a copy; only (kind, start, end) is sent to a worker.
_items = {}
_counter = None


def _open_bam(path):
    """Each worker needs its own handle: a forked one would share its file position."""
    _counter.bam = pysam.AlignmentFile(path)


def _count_chunk(task):
    """-> (one dict per item, lengths of the reads met in flanks), both in item order."""
    kind, start, end = task
    _counter.read_lengths = []
    rows = [COUNT[kind](_counter, item) for item in _items[kind][start:end]]
    return rows, _counter.read_lengths


def count_all(kind, args, executor):
    """Counts for every item of a kind, in input order, and the first MAX_LENGTHS read lengths."""
    n, t0 = len(_items[kind]), time.time()
    tasks = [(kind, i, min(i + args.chunk, n)) for i in range(0, n, args.chunk)]
    rows, lengths = [], []
    step = max(1, len(tasks) // 10)
    for i, (r, ln) in enumerate((executor.map if executor else map)(_count_chunk, tasks), start=1):
        rows += r
        lengths += ln[:MAX_LENGTHS - len(lengths)]
        if i % step == 0 or i == len(tasks):
            print(f"{args.sample}: {kind} {len(rows)}/{n}, {(time.time() - t0) / 60:.1f} min",
                  file=sys.stderr, flush=True)
    return rows, lengths


def main(argv=None):
    global _counter, _items
    args = parse_args(argv)
    if args.threads < 1 or args.chunk < 1:
        sys.exit("--threads and --chunk must be at least 1")
    if args.junction_loci and not args.out_classes:
        sys.exit("--junction-loci needs --out-classes")
    bps = pd.read_csv(args.breakpoints, sep="\t")
    flanks = pd.read_csv(args.flanks, sep="\t", header=None, names=["contig", "start", "end", "bp_id"])
    flank_iv = {bp: list(zip(d["contig"], d["start"], d["end"])) for bp, d in flanks.groupby("bp_id")}
    es = pd.read_csv(args.empty_sites, sep="\t")
    own = [(contig, list(zip(d["start"], d["end"])))
           for contig, d in pd.read_csv(args.contigs, sep="\t", header=None,
                                        names=["contig", "start", "end"]).groupby("contig", sort=False)]
    classes = []
    if args.junction_loci:
        jl = pd.read_csv(args.junction_loci, sep="\t", dtype={"junction_class": str})
        classes = [(cid, list(zip(d["contig"], d["pos"])))
                   for cid, d in jl.groupby("junction_class", sort=False)]

    _items = {
        "breakpoints": [(r.contig, r.pos, r.side, flank_iv.get(r.bp_id, []))
                        for r in bps.itertuples(index=False)],
        "classes": [loci for _, loci in classes],
        "empty sites": [(r.es_id, r.contig, r.shared_start, r.shared_end, r.junction_pos)
                        for r in es.itertuples(index=False)],
        "contigs": own}
    del flanks, flank_iv
    _counter = Counter(None, args)

    executor = None
    if args.threads > 1:
        # an executor, not multiprocessing.Pool: when a worker is killed (out of memory) it raises
        # BrokenProcessPool, where a Pool would wait for the lost chunk until the job's time limit
        executor = ProcessPoolExecutor(args.threads, mp_context=multiprocessing.get_context("fork"),
                                       initializer=_open_bam, initargs=(args.bam,))
    else:
        _open_bam(args.bam)
    try:
        write_tables(args, bps, classes, es, own, executor)
    except BaseException:
        if executor:
            executor.shutdown(wait=False, cancel_futures=True)
        raise
    if executor:
        executor.shutdown()


def write_tables(args, bps, classes, es, own, executor):
    head = {"sample": args.sample, "read_type": args.read_type}
    counts, lengths = count_all("breakpoints", args, executor)
    out = pd.DataFrame([{**head, "bp_id": r.bp_id, **c, "flank_bp": r.flank_bp}
                        for r, c in zip(bps.itertuples(index=False), counts)],
                       columns=["sample", "read_type", "bp_id", "span", "bridge", "window_reads",
                                "window_reads_tied", "flank_depth", "flank_bp"])
    out["mean_read_len"] = round(sum(lengths) / len(lengths), 1) if lengths else float("nan")
    out["overhang"] = args.overhang
    out.to_csv(args.out_breakpoints, sep="\t", index=False, float_format="%.3f")

    if args.junction_loci:
        counts, _ = count_all("classes", args, executor)
        pd.DataFrame([{"sample": args.sample, "junction_class": cid, **c}
                      for (cid, _), c in zip(classes, counts)],
                     columns=["sample", "junction_class", "span", "loci_with_reads"]).to_csv(
            args.out_classes, sep="\t", index=False)

    counts, _ = count_all("empty sites", args, executor)
    pd.DataFrame([{**head, "es_id": e, **c} for e, c in zip(es["es_id"], counts)],
                 columns=["sample", "read_type", "es_id", "empty_split", "empty_pairs",
                          "empty_remap", "empty"]).to_csv(args.out_empty_sites, sep="\t", index=False)

    counts, _ = count_all("contigs", args, executor)
    pd.DataFrame([{**head, "contig": contig, **c} for (contig, _), c in zip(own, counts)],
                 columns=["sample", "read_type", "contig", "own_bp", "reads", "depth", "breadth"]
                 ).to_csv(args.out_contigs, sep="\t", index=False, float_format="%.4f")

    print(f"{args.sample}: {len(out)} breakpoints, {len(es)} empty sites, {len(own)} contigs, "
          f"mean read length {out['mean_read_len'].iloc[0] if len(out) else 'NA'}", file=sys.stderr)


if __name__ == "__main__":
    main()
