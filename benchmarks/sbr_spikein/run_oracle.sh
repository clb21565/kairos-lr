#!/bin/bash
# Stages 1 and 1b of the SBR spike-in: the oracle catalogue (planted contigs only), no
# background reads. Cheap: runs on a login/interactive node or a small VM.
#
# Run from benchmarks/sbr_spikein, after fetch_zenodo.sh:
#   bash run_oracle.sh 1        # build, simulate reads, run kairos, score -> build/score.tsv
#   bash run_oracle.sh 1b       # + chimeric decoys, reusing stage 1's reads -> build_chim/score.tsv
#
# SMK_ARGS: extra snakemake arguments (default --use-conda; e.g. "" if the tools are on PATH,
#   or "--use-conda --profile ../../profiles/slurm" to send the rules to SLURM).
# Run stage 1 and 1b BEFORE the stage 2 reads job: that one rewrites build/reads in place.
set -euo pipefail
STAGE=${1:?usage: bash run_oracle.sh 1|1b}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
SPIKE="$REPO/tools/spikein.py"
SMK_ARGS=${SMK_ARGS---use-conda}
THREADS=${THREADS:-4}
cd "$HERE"
[ -s data/plasmids/IS_to_introduce.single.fasta ] || { echo "run fetch_zenodo.sh first" >&2; exit 1; }

TIMEPOINTS=2020-03-20,2020-03-22,2020-03-24,2020-03-27,2020-03-29,2020-03-31,2020-04-03,2020-04-07,2020-04-10

run_kairos() {  # build dir: oracle catalogue + its samples, no GTDB, planted lineages afterwards
    local b=$1
    : > "$b/gtdb"                       # empty: no taxonomy on the oracle catalogue
    printf 'call:\n  use_taxonomy: false\n  lineage_filter: none\n  observed_compartments: [ML]\n' \
        > "$b/oracle_config.yaml"
    # shellcheck disable=SC2086
    snakemake assess call -s "$REPO/Snakefile" -d "$b" \
        --configfile "$REPO/config/config.yaml" "$b/oracle_config.yaml" \
        --config catalogue=oracle_catalogue.fa samples=samples.tsv gtdb_db=gtdb ripdb= card= \
                 threads="$THREADS" cluster_method=easy-linclust \
        -c "$THREADS" $SMK_ARGS
    local c=$b/results/call
    # call again with the planted lineages, as the taxonomy step would provide them
    python "$REPO/scripts/insitu.py" --states "$c/states.tsv" --segments "$c/segments.tsv" \
        --event-segments "$c/event_segments.tsv" --observed ML \
        --contig-taxonomy "$b/oracle_lineages.tsv" --lineage-filter discordant \
        --out "$c/insitu_events.lineage.tsv" --excluded "$c/insitu_excluded.lineage.tsv"
    python "$SPIKE" score --truth "$b/truth.tsv" --events "$c/insitu_events.lineage.tsv" \
        --excluded "$c/insitu_excluded.lineage.tsv" --out "$b/score.tsv"
}

case "$STAGE" in
1)
    python "$SPIKE" build \
        --events events.tsv --genomes genomes.tsv --elements elements.tsv --replicons replicons.tsv \
        --out-dir build --window 300000 --timepoints "$TIMEPOINTS" \
        --timepoint-days 0,2,4,7,9,11,14,18,21 --transfer-index 4 \
        --compartments ML,INF --observed ML --group SBR
    for s in $(awk -F'\t' 'NR > 1 {print $1}' build/samples.tsv); do
        echo "reads: $s"
        python "$SPIKE" reads --build-dir build --sample "$s" --threads "$THREADS" > /dev/null
    done
    run_kairos build
    ;;
1b)
    [ -s build/score.tsv ] || { echo "run stage 1 first (bash run_oracle.sh 1)" >&2; exit 1; }
    python "$SPIKE" chimeras --pairs chimera_pairs.tsv --out-dir chimeras \
        --element data/plasmids/IS_to_introduce.single.fasta
    mkdir -p build_chim
    for f in composition.tsv truth.tsv samples.tsv oracle_lineages.tsv variants.fa; do
        cp build/$f build_chim/
    done
    ln -sfn ../build/reads build_chim/reads     # same reads: the decoys have none of their own
    cat build/oracle_catalogue.fa chimeras/chimeras.fa > build_chim/oracle_catalogue.fa
    run_kairos build_chim
    ;;
*) echo "stage must be 1 or 1b" >&2; exit 1 ;;
esac
