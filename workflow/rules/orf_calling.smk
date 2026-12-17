# ─────────────────────────────────────────────────────────────────────────────
# orf_calling.smk
# Stage the catalogue, split it for parallel ORF calling, run Prodigal, and merge
# results back into single .faa / .ffn / .gff files.
#
# Expects the following to already be defined by the top-level Snakefile:
#   THREADS, CATALOGUE, CAT, DET
# ─────────────────────────────────────────────────────────────────────────────

# ── Optional: dereplicate the catalogue first (original kairos derep-detect) ───
# mmseqs easy-cluster of whole contigs; the representatives become the catalogue. Defaults are
# the original kairos settings (modules/mmseqs_contigs: --min-seq-id 0.99 -c 0.6 --cov-mode 1:
# a contig joins a longer one it matches at >= 99% over >= 60% of its own length). Contigs that
# differ by an internal insert of >= 100 bp do not merge (mmseqs does not align across the gap),
# so carrier and empty versions of a site stay apart; contig-end inserts can merge.
# clusters.tsv (representative, member) maps every input contig to the contig it became.
DEREP = config.get("derep", {}) or {}

if DEREP.get("tool", "mmseqs") == "kmer":
    ruleorder: derep_catalogue_kmer > derep_catalogue
else:
    ruleorder: derep_catalogue > derep_catalogue_kmer

# derep.tool picks how redundancy is judged.
#   mmseqs (default): one sequence contained in another. Cheap, and on a multi-sample
#     catalogue it removes short contigs that sit inside longer ones. At the default
#     coverage 0.6 a removed contig may keep up to 40% of itself outside its
#     representative, and that part leaves the catalogue before detect runs, so a
#     junction in it is never looked for. tools/derep_loss.py measures how much.
#   kmer: keep a contig when at least derep.novelty of its content is not in the
#     reference yet. Folds the contained case too, and also merges the mutually
#     overlapping contigs that containment structurally cannot reach -- on the SBR
#     catalogue mmseqs merged 1 of 42,972 event-bearing contigs. Slower, single
#     threaded, and it never drops sequence it has not already seen elsewhere.
rule derep_catalogue_kmer:
    input:
        CATALOGUE
    output:
        fa=f"{DET}.derep/rep_seq.fasta",
        clusters=f"{DET}.derep/clusters.tsv"
    params:
        k=DEREP.get("k", 31),
        scale=DEREP.get("scale", 50),
        novelty=DEREP.get("novelty", 0.1)
    conda:
        "../envs/python.yaml"
    shell:
        """
        python tools/kmer_derep.py --catalogue {input} --all -k {params.k} \
            --scale {params.scale} --novelty {params.novelty} \
            --out-fasta {output.fa} --out-clusters {output.clusters}
        """


rule derep_catalogue:
    input:
        CATALOGUE
    output:
        fa=f"{DET}.derep/rep_seq.fasta",
        clusters=f"{DET}.derep/clusters.tsv"
    params:
        prefix=f"{DET}.derep/derep",
        tmp=f"{DET}.derep/tmp",
        method=DEREP.get("method", "easy-cluster"),
        min_seq_id=DEREP.get("min_seq_id", 0.99),
        coverage=DEREP.get("coverage", 0.6),
        cov_mode=DEREP.get("cov_mode", 1),
        mem=f"--split-memory-limit {config['mmseqs_split_memory']}" if config.get("mmseqs_split_memory") else ""
    threads: THREADS
    conda:
        "../envs/mmseqs.yaml"
    shell:
        """
        mmseqs {params.method} {input} {params.prefix} {params.tmp} --min-seq-id {params.min_seq_id} \
            -c {params.coverage} --cov-mode {params.cov_mode} --threads {threads} {params.mem}
        mv {params.prefix}_rep_seq.fasta {output.fa}
        mv {params.prefix}_cluster.tsv {output.clusters}
        rm -rf {params.tmp} {params.prefix}_all_seqs.fasta
        """


# ── Copy the catalogue into results/ so split/ORF names follow catalogue_name ──
rule stage_catalogue:
    input:
        f"{DET}.derep/rep_seq.fasta" if DEREP.get("enabled") else CATALOGUE
    output:
        f"{DET}.fa"
    conda:
        "../envs/orfs.yaml"
    shell:
        # seqkit seq -i keeps only the ID (first word) of each header; duplicate IDs fail
        "seqkit seq -i {input} | seqkit rmdup -n -D {output}.dups > {output}"
        " && if [ -s {output}.dups ]; then echo 'Duplicate contig IDs in catalogue:' >&2;"
        " cat {output}.dups >&2; rm {output}; exit 1; fi; rm -f {output}.dups"


# ── Split catalogue for parallel prodigal ─────────────────────────────────────
checkpoint split_fasta:
    input:
        f"{DET}.fa"
    output:
        directory(f"results/detect/split_{CAT}")
    params:
        nparts = THREADS
    conda:
        "../envs/orfs.yaml"
    shell:
        "seqkit split2 -p {params.nparts} -O {output} {input}"


# ── Index catalogue ────────────────────────────────────────────────────────────
rule index_fasta:
    input:
        f"{DET}.fa"
    output:
        f"{DET}.fa.fai"
    conda:
        "../envs/orfs.yaml"
    shell:
        "samtools faidx {input} -o {output}"


# ── ORF calling on each split part ─────────────────────────────────────────────
rule prodigal:
    input:
        f"results/detect/split_{CAT}/{CAT}.part_{{splitnum}}.fa"
    output:
        faa=f"results/detect/split_{CAT}/{CAT}.part_{{splitnum}}.faa",
        ffn=f"results/detect/split_{CAT}/{CAT}.part_{{splitnum}}.ffn",
        gff=f"results/detect/split_{CAT}/{CAT}.part_{{splitnum}}.gff"
    conda:
        "../envs/orfs.yaml"
    shell:
        "prodigal -i {input} -a {output.faa} -d {output.ffn} -f gff -o {output.gff} -p meta"


# ── Helpers to resolve the dynamic split parts from the split_fasta checkpoint ─
def get_split_parts(wildcards, ext):
    split_dir = checkpoints.split_fasta.get().output[0]
    splitnums, = glob_wildcards(f"{split_dir}/{CAT}.part_{{splitnum}}.fa")  # always glob .fa
    return expand(f"results/detect/split_{CAT}/{CAT}.part_{{splitnum}}.{ext}",
                  splitnum=splitnums)

def get_split_parts_faa(wildcards):
    return get_split_parts(wildcards, "faa")

def get_split_parts_ffn(wildcards):
    return get_split_parts(wildcards, "ffn")

def get_split_parts_gff(wildcards):
    return get_split_parts(wildcards, "gff")


# ── Merge per-part outputs back into single files ─────────────────────────────
rule merge_results:
    input:
        faa = get_split_parts_faa,
        ffn = get_split_parts_ffn,
        gff = get_split_parts_gff
    output:
        faa=f"{DET}.faa",
        ffn=f"{DET}.ffn",
        gff=f"{DET}.gff"
    # dd collects cat's 128 KB writes into 16 MB ones: on BioCloud's CephFS that is 44 MB/s, not 2
    shell:
        """
        cat {input.faa} | dd of={output.faa} bs=16M iflag=fullblock status=none
        cat {input.ffn} | dd of={output.ffn} bs=16M iflag=fullblock status=none
        cat {input.gff} | dd of={output.gff} bs=16M iflag=fullblock status=none
        """


# ── Generate ORF coordinate table from Prodigal headers ───────────────────────
rule generate_coords:
    input:
        ffn=f"{DET}.ffn"
    output:
        f"{DET}.ffn_coords.tsv"
    shell:
        """
        grep ">" {input.ffn} | sed "s,>,,g" | cut -d " " -f 1,3,5,7,9 | sed "s, ,\t,g" > {output}
        """
