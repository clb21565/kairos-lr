# ─────────────────────────────────────────────────────────────────────────────
# assess.smk
# Map each sample's reads to the whole catalogue (competitive mapping) and count
# reads at every breakpoint, its flank, its empty site and its contig's own sequence
# (count_features.py).
#
#   short reads (short_pe, short_se): strobealign (default) or bwa-mem2
#   long reads  (ont, hifi):          minimap2, preset per read type
#
# Expects the following to already be defined by the top-level Snakefile:
#   THREADS, DET, SAMPLES, ASSESS, count_features
# ─────────────────────────────────────────────────────────────────────────────

import os

ASM = "results/assess"
SHORT_TYPES = {"short_pe", "short_se"}


def sample_reads(wc):
    return [r.strip() for r in SAMPLES.loc[wc.sample, "reads"].split(",")]

def read_type(wc):
    return SAMPLES.loc[wc.sample, "read_type"]

def aligner_index(wc):
    if read_type(wc) not in SHORT_TYPES:
        return []    # minimap2 indexes the catalogue on the fly
    if ASSESS["short_aligner"] == "bwa-mem2":
        return f"{DET}.fa.bwt.2bit.64"
    return f"{DET}.fa.r{ASSESS['short_read_length']}.sti"


# Memory scales with catalogue size. Measured peaks (40 Mbp test catalogue):
# strobealign index ~4.2 B/bp, minimap2 map-ont index ~8 B/bp; bwa-mem2 index
# build is documented at ~28 B/bp. Requests below are about 2x those peaks, plus
# a fixed allowance for samtools sort (SORT_THREADS x SORT_MEM).
# Real 4.4 Gbp catalogue (2026-11-02): strobealign index 6.2 B/bp; strobealign and
# minimap2 align jobs peaked at their 9 and 16 B/bp requests, so align has more headroom.
# SBR deep (2026-12-13, 1.17 GB catalogue, 6-23 GB gz read files): strobealign align jobs
# peaked at 21.4-21.6 GiB against a 12 B/bp request (21.7 GiB); one was OOM-killed at 21.6 GiB.
# Short-read align now requests 20 B/bp (~31 GB here, 2x on the retry).
# SBR deep 2026-12-28 (sbr_greedy, a smaller catalogue): that formula fell to the 16 GB floor
# and the 2 x 23.3 GB gz sample was OOM-killed at 15.6 GiB (25 min) and 31.2 GiB (28 min).
# The output strobealign buffers depends on the reads, not the catalogue, so its request
# also gets 1 MB per MB of read files (~63 GB for that sample, 2x on the retry).
SORT_THREADS = 4
SORT_MEM_MB = int(config["sort_mem_mb"])   # per sort thread
# Where samtools sort writes its temp files (about the size of the final BAM). Default: next
# to the BAM. SBR deep 2026-12-14: with temp files on CephFS, sort stopped reading after 33
# temp files (42 min) while strobealign kept mapping and buffered its SAM output in RAM at
# ~80 MB/s until OOM-killed, at 31 and 63 GB alike. Point this at node-local disk on clusters
# with network storage; shell variables such as $TMPDIR are expanded on the node.
# SBR deep rerun 2026-12-14: with temp files on node-local /tmp the same sample was killed
# again. In the first run samtools' own memory jumped (4.7 -> 7.9 GiB) at the moment it
# stopped writing temp files, so the pause is inside samtools sort, whatever the disk.
# strobealign has no backpressure (it buffers output it cannot write), so the aligner now
# writes a fast-compressed unsorted BAM (samtools view never pauses) and sorting runs after
# it.
# Aalborg West 2026-12-17: small writes to CephFS ran at 2 MB/s, 16 MB writes at 44 MB/s, and
# /tmp (261 GB free) is too small for both copies of a deep long-read sample. So the unsorted
# BAM always goes next to the final one and both are written through dd in 16 MB blocks; only
# the sort parts (about 1x the final BAM) go to align_tmpdir.
SORT_TMPDIR = config.get("align_tmpdir") or ""

def _cat_mb(input):
    import os
    return os.path.getsize(input.ref if hasattr(input, "ref") else input[0]) / 1e6

def _mem(bytes_per_bp, extra_mb=0):
    def f(wc, input, attempt):
        return int(max(16000, bytes_per_bp * _cat_mb(input) + extra_mb) * attempt)
    return f

def align_mem(wc, input, attempt):
    if read_type(wc) not in SHORT_TYPES:
        bpb = 20                         # minimap2 index + mapping buffers
    elif ASSESS["short_aligner"] == "bwa-mem2":
        bpb = 12
    else:
        bpb = 20                         # strobealign: see SBR deep note above
    extra = SORT_THREADS * SORT_MEM_MB + 4000
    if read_type(wc) in SHORT_TYPES and ASSESS["short_aligner"] == "strobealign":
        extra += sum(os.path.getsize(r) for r in input.reads) / 1e6
    return _mem(bpb, extra)(wc, input, attempt)


rule index_strobealign:
    input:
        f"{DET}.fa"
    output:
        f"{DET}.fa.r{{rl}}.sti"
    threads: THREADS
    resources:
        mem_mb=_mem(9)
    conda:
        "../envs/align.yaml"
    shell:
        "strobealign --create-index -t {threads} -r {wildcards.rl} {input}"


rule index_bwamem2:
    input:
        f"{DET}.fa"
    output:
        f"{DET}.fa.bwt.2bit.64"
    resources:
        mem_mb=_mem(56)
    conda:
        "../envs/align.yaml"
    shell:
        "bwa-mem2 index {input}"


def align_command(wc, input, threads):
    rt = read_type(wc)
    reads = " ".join(input.reads)
    if rt in SHORT_TYPES:
        if ASSESS["short_aligner"] == "bwa-mem2":
            return f"bwa-mem2 mem -t {threads} {input.ref} {reads}"
        return (f"strobealign -t {threads} --use-index -r {ASSESS['short_read_length']}"
                f" {input.ref} {reads}")
    preset = ASSESS["long_read_presets"][rt]
    # -I keeps the index in one part. minimap2 splits it every 8 Gbp by default and maps each read
    # to each part on its own: no @SQ header (samtools view rejects the stream), and one primary
    # per part, so mapping is no longer competitive. Aalborg West (11.3 Gbp) failed on this.
    return f"minimap2 -ax {preset} -I 1000G --secondary=yes -N 5 -t {threads} {input.ref} {reads}"


rule align:
    input:
        ref=f"{DET}.fa",
        index=aligner_index,
        reads=sample_reads
    output:
        bam=f"{ASM}/{{sample}}/{{sample}}.bam",
        bai=f"{ASM}/{{sample}}/{{sample}}.bam.bai"
    params:
        cmd=lambda wc, input, threads: align_command(wc, input, threads),
        sort_threads=lambda wc, threads: min(threads, SORT_THREADS),
        tmpbase=lambda wc: SORT_TMPDIR or f"{ASM}/{wc.sample}"
    threads: THREADS
    resources:
        mem_mb=align_mem
    conda:
        "../envs/align.yaml"
    shell:
        """
        mkdir -p {params.tmpbase}
        T=$(mktemp -d {params.tmpbase}/{wildcards.sample}.sort.XXXXXX)
        U={output.bam}.unsorted
        trap 'rm -rf "$T" "$U"' EXIT
        {params.cmd} | samtools view -1 -@ {params.sort_threads} - \
            | dd of="$U" bs=16M iflag=fullblock status=none
        samtools sort -@ {params.sort_threads} -m {SORT_MEM_MB}M -T "$T/part" -O bam "$U" \
            | dd of={output.bam} bs=16M iflag=fullblock status=none
        rm -f "$U"
        samtools index {output.bam}
        """


rule contig_coverage:
    input:
        bam=f"{ASM}/{{sample}}/{{sample}}.bam",
        bai=f"{ASM}/{{sample}}/{{sample}}.bam.bai"
    output:
        f"{ASM}/{{sample}}/{{sample}}.coverage.tsv"
    params:
        mapq=ASSESS["min_mapq"]
    conda:
        "../envs/align.yaml"
    shell:
        "samtools coverage -q {params.mapq} {input.bam} > {output}"


rule count_features:
    input:
        bam=f"{ASM}/{{sample}}/{{sample}}.bam",
        bai=f"{ASM}/{{sample}}/{{sample}}.bam.bai",
        breakpoints=f"{DET}.features/breakpoints.tsv",
        flanks=f"{DET}.features/flanks.bed",
        empty_sites=f"{DET}.features/empty_sites.tsv",
        contigs=f"{DET}.features/contigs.bed",
        junctions=f"{DET}.features/junctions.fa",
        loci=[f"{DET}.features/junction_loci.tsv"] if JCLASS else []
    output:
        breakpoints=f"{ASM}/{{sample}}/{{sample}}.breakpoint_counts.tsv",
        empty_sites=f"{ASM}/{{sample}}/{{sample}}.empty_site_counts.tsv",
        contigs=f"{ASM}/{{sample}}/{{sample}}.contig_counts.tsv",
        classes=[f"{ASM}/{{sample}}/{{sample}}.junction_class_counts.tsv"] if JCLASS else []
    params:
        read_type=read_type,
        overhang=lambda wc: ASSESS["overhang"]["short" if read_type(wc) in SHORT_TYPES else "long"],
        window_half=ASSESS.get("window_half", 75),
        window_min_aligned=ASSESS.get("window_min_aligned", 100),
        junctions=lambda wc, input: f"--junctions {input.junctions}" if ASSESS["second_pass"] else "",
        classes=lambda wc, input, output: (f"--junction-loci {input.loci[0]} --out-classes {output.classes[0]}"
                                           if JCLASS else "")
    threads: THREADS
    conda:
        "../envs/python.yaml"
    shell:
        "python {count_features}"
        " --bam {input.bam}"
        " --threads {threads}"
        " --sample {wildcards.sample}"
        " --read-type {params.read_type}"
        " --breakpoints {input.breakpoints}"
        " --flanks {input.flanks}"
        " --empty-sites {input.empty_sites}"
        " --contigs {input.contigs}"
        " --overhang {params.overhang}"
        " --min-mapq {ASSESS[min_mapq]}"
        " --junction-min-mapq {ASSESS[junction_min_mapq]}"
        " --max-insert {ASSESS[max_insert]}"
        " --empty-tolerance {ASSESS[empty_tolerance]}"
        " --window-half {params.window_half}"
        " --window-min-aligned {params.window_min_aligned}"
        " {params.junctions}"
        " {params.classes}"
        " --out-breakpoints {output.breakpoints}"
        " --out-empty-sites {output.empty_sites}"
        " --out-contigs {output.contigs}"
