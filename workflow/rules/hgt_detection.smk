# ─────────────────────────────────────────────────────────────────────────────
# hgt_detection.smk
# Detect putative HGT regions from clustered ORFs, merge nearby hits, and
# extract/classify the candidate regions (regions-v2.py).
#
# Expects the following to already be defined by the top-level Snakefile:
#   DET, MIN_CONTIG_ORFS, MAX_OVERLAP, MIN_UNSHARED, MERGE_DISTANCE, EDGE_PADDING, SLOP, kairos_dd, regions
# ─────────────────────────────────────────────────────────────────────────────

# max_overlap calls a contig pair redundant when it shares at least that fraction of the
# SMALLER contig's ORF clusters, and removes it before regions are called. At 1.0, the
# default and what kairos has always run, only a pair whose smaller contig is entirely
# contained in the larger is removed -- the ORF-level twin of the containment blindness in
# derep_catalogue. On the SBR catalogue 12.6% of the surviving pairs share 90% or more of
# the smaller contig's ORFs.
# It cuts both ways: a short contig that is nothing but a mobile element shares all of its
# ORFs with every carrier, so it is already called redundant at 1.0 and the event with it.
# min_unshared_orfs says the same thing as a count: a pair is also redundant when the smaller
# contig has at most this many ORFs the pair does not share. On the SBR catalogue the pairs a
# fraction of 0.9 would remove have a median of 17 ORFs of their own, so the fraction and the
# count disagree sharply there; 0, the default, is exactly max_overlap 1 and changes nothing.
rule run_derep_detect:
    input:
        coords = f"{DET}.ffn_coords.tsv",
        clusts = f"{DET}.ffn.clusts_cluster.tsv",
        fai    = f"{DET}.fa.fai"
    params:
        out_prefix = f"{DET}.kairos"
    output:
        f"{DET}.kairos_potential_hgts.bed",
        f"{DET}.kairos_deduplicated_overlaps.tsv"
    conda:
        "../envs/python.yaml"
    shell:
        """
        python {kairos_dd} --input_clust_file {input.clusts} --minimum_orfs {MIN_CONTIG_ORFS} --max_overlap {MAX_OVERLAP} --min_unshared_orfs {MIN_UNSHARED} --out_prefix {params.out_prefix} --coords_file {input.coords} --contigMD {input.fai}
        """


rule get_merged_bed:
    input:
        f"{DET}.kairos_potential_hgts.bed"
    output:
        f"{DET}.kairos_merged_potential_hgts.bed"
    conda:
        "../envs/python.yaml"
    shell:
        """
        bedtools sort -i {input} | bedtools merge -c 1,5 -o count,collapse -d {MERGE_DISTANCE} > {output}
        """


rule run_regions:
    input:
        fasta=f"{DET}.fa",
        hgt_bed=f"{DET}.kairos_merged_potential_hgts.bed",
        contig_overlaps=f"{DET}.kairos_deduplicated_overlaps.tsv",
        fai=f"{DET}.fa.fai"
    output:
        region_overlaps=f"{DET}.kairos_region_overlaps.tsv",
        filtered_overlaps=f"{DET}.kairos_filtered_overlaps.tsv",
        region_metadata=f"{DET}.kairos_region_metadata.tsv",
        fasta=f"{DET}.potential_hgt_regions.fasta",
        bed=f"{DET}.potential_hgt_regions.bed"
    conda:
        "../envs/python.yaml"
    shell:
        "python {regions}"
        " -b {input.hgt_bed}"
        " -o {input.contig_overlaps}"
        " -f {input.fai}"
        " -p {EDGE_PADDING}"
        " --region-overlaps-output {output.region_overlaps}"
        " --filtered-overlaps-output {output.filtered_overlaps}"
        " --region-metadata-output {output.region_metadata}"
        " --filter-reciprocals"
        " --input-fasta {input.fasta}"
        " --extract-regions"
        " --extracted-fasta {output.fasta}"
        " --bed-output {output.bed}"
        " --slop {SLOP}"
