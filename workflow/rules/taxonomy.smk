# ─────────────────────────────────────────────────────────────────────────────
# taxonomy.smk
# Assign taxonomy to whole contigs and to individual candidate HGT regions
# using mmseqs taxonomy against a GTDB-formatted database.
#
# Expects the following to already be defined by the top-level Snakefile:
#   THREADS, DET, GTDB_DB   (path to the mmseqs-formatted GTDB database)
# ─────────────────────────────────────────────────────────────────────────────

MMSEQS_TAXONOMY_OPTS = "--tax-lineage 1 --majority 0.5 --vote-mode 1 --lca-mode 3 --orf-filter 1"

# contig_taxonomy: an mmseqs assignRes table from an earlier run, reused instead of assigning
# the whole catalogue against GTDB again. Safe because it is keyed on contig names: rows for
# contigs this catalogue does not have are dropped, and contigs the table does not have come out
# unclassified. The rule says how many matched, so a table from the wrong catalogue is visible
# rather than silently emptying the lineage filter.
# Region taxonomy is NOT reusable this way. Region names come from the detect run that made them,
# so a table from an earlier run describes different regions. It is also cheap: a few thousand
# regions against GTDB, not 1.35 million contigs.
if config.get("contig_taxonomy"):
    ruleorder: reuse_contig_taxonomy > taxonomy_contigs
else:
    ruleorder: taxonomy_contigs > reuse_contig_taxonomy


rule reuse_contig_taxonomy:
    input:
        table=config.get("contig_taxonomy") or f"{DET}.fa",
        fa=f"{DET}.fa"
    output:
        f"{DET}.assignRes2.tsv"
    conda:
        "../envs/python.yaml"
    shell:
        "python tools/subset_taxonomy.py {input.table} {input.fa} {output}"


rule taxonomy_contigs:
    input:
        f"{DET}.fa"
    output:
        f"{DET}.assignRes2.tsv"
    threads: THREADS
    params:
        database=GTDB_DB,
        outname=f"{DET}.mmseqs_taxonomy",
        tmp=f"{DET}.mmseqs_taxonomy_contigs_tmp"
    conda:
        "../envs/mmseqs.yaml"
    shell:
        """
        # clear databases left by an earlier run; mmseqs will not overwrite them
        rm -rf {params.tmp} {params.outname}.contigs {params.outname}.contigs.* {params.outname}.contigs_h*
        rm -f {params.outname}.assignments {params.outname}.assignments.*
        mmseqs createdb {input} {params.outname}.contigs
        mmseqs taxonomy {params.outname}.contigs {params.database} {params.outname}.assignments {params.tmp} {MMSEQS_TAXONOMY_OPTS} --threads {threads}
        mmseqs createtsv {params.outname}.contigs {params.outname}.assignments {output}
        rm -rf {params.tmp}
        """


rule taxonomy_regions:
    input:
        f"{DET}.potential_hgt_regions.fasta"
    output:
        f"{DET}.potential_hgt_regions.taxonomy.tsv"
    threads: THREADS
    params:
        database=GTDB_DB,
        outname=f"{DET}.mmseqs_taxonomy",
        tmp=f"{DET}.mmseqs_taxonomy_regions_tmp"
    conda:
        "../envs/mmseqs.yaml"
    shell:
        """
        # clear databases left by an earlier run; mmseqs will not overwrite them
        rm -rf {params.tmp} {params.outname}.regions {params.outname}.regions.* {params.outname}.regions_h*
        rm -f {params.outname}.regions.assignments {params.outname}.regions.assignments.*
        mmseqs createdb {input} {params.outname}.regions
        mmseqs taxonomy {params.outname}.regions {params.database} {params.outname}.regions.assignments {params.tmp} {MMSEQS_TAXONOMY_OPTS} --threads {threads}
        mmseqs createtsv {params.outname}.regions {params.outname}.regions.assignments {output}
        rm -rf {params.tmp}
        """
