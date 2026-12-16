# ─────────────────────────────────────────────────────────────────────────────
# features.smk
# Junction, flank and empty-site features for every pair of shared regions
# (build_features.py). These are what assess counts reads against.
#
# Expects the following to already be defined by the top-level Snakefile:
#   DET, FEATURES, ASSESS, THREADS, build_features, junction_classes
# ─────────────────────────────────────────────────────────────────────────────

rule build_features:
    input:
        fasta=f"{DET}.fa",
        fai=f"{DET}.fa.fai",
        region_metadata=f"{DET}.kairos_region_metadata.tsv",
        region_overlaps=f"{DET}.kairos_region_overlaps.tsv"
    output:
        events=f"{DET}.features/events.tsv",
        breakpoints=f"{DET}.features/breakpoints.tsv",
        flanks=f"{DET}.features/flanks.bed",
        empty_sites=f"{DET}.features/empty_sites.tsv",
        junctions=f"{DET}.features/junctions.fa",
        contigs=f"{DET}.features/contigs.bed",
        summary=f"{DET}.features/summary.tsv"
    log:
        f"{DET}.features/build_features.log"
    params:
        outdir=f"{DET}.features",
        max_gap=FEATURES.get("max_gap", 1000),
        max_indel=FEATURES.get("max_indel", 200)
    conda:
        "../envs/python.yaml"
    shell:
        "python {build_features}"
        " --catalogue {input.fasta}"
        " --region-metadata {input.region_metadata}"
        " --region-overlaps {input.region_overlaps}"
        " --outdir {params.outdir}"
        " --window {FEATURES[window]}"
        " --min-identity {FEATURES[min_identity]}"
        " --min-flank {FEATURES[min_flank]}"
        " --flank-len {FEATURES[flank_len]}"
        " --junction-flank {FEATURES[junction_flank]}"
        " --snap {FEATURES[snap]}"
        " --max-gap {params.max_gap}"
        " --max-indel {params.max_indel}"
        " 2> {log}"


# Junction windows (+-assess.window_half bp, the kairos assess windows) aligned back to the whole
# catalogue: breakpoints whose window occurs at several loci form one junction class, counted
# together in assess (junction_classes.py). Memory: the mappy sr index of the catalogue.
rule junction_classes:
    input:
        fasta=f"{DET}.fa",
        fai=f"{DET}.fa.fai",
        breakpoints=f"{DET}.features/breakpoints.tsv"
    output:
        classes=f"{DET}.features/junction_classes.tsv",
        loci=f"{DET}.features/junction_loci.tsv"
    log:
        f"{DET}.features/junction_classes.log"
    params:
        half=ASSESS.get("window_half", 75),
        identity=ASSESS.get("junction_class_identity", 0.99),
        max_loci=ASSESS.get("junction_class_max_loci", 500)
    threads: THREADS
    resources:
        mem_mb=lambda wc, input, attempt: int(max(8000, 16 * os.path.getsize(input.fasta) / 1e6) * attempt)
    conda:
        "../envs/python.yaml"
    shell:
        "python {junction_classes}"
        " --catalogue {input.fasta}"
        " --breakpoints {input.breakpoints}"
        " --half {params.half}"
        " --min-identity {params.identity}"
        " --max-loci {params.max_loci}"
        " --snap {FEATURES[snap]}"
        " --threads {threads}"
        " --out-classes {output.classes}"
        " --out-loci {output.loci}"
        " 2> {log}"
