#!/bin/bash
# Rescue a count_features job killed in its contig step (tools/contig_counts.py): compute only
# <sample>.contig_counts.tsv, in parallel, into RESCUE, then put all four tables back into
# results/assess/<sample>/. The other three must already be saved in RESCUE (copied before the
# job died: Snakemake deletes a failed job's outputs). Run from the run directory, with the
# driver stopped. Afterwards clear Snakemake's incomplete mark (docs/handoff.md has the command).
#
# Usage:
#   SAMPLE=AAAS11 CATALOGUE_NAME=aalborg_w sbatch slurm/contig_counts.sbatch
# Optional: RESCUE=rescue/<sample>, READ_TYPE=ont, MIN_MAPQ=20 (the run's assess.min_mapq),
#   PYENV=/path/to/env (pysam + mappy + pandas: count_features imports mappy)
#SBATCH --job-name=kairos_contig_rescue
#SBATCH --output=kairos_contig_rescue_%j.out
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00

set -euo pipefail
: "${SAMPLE:?set SAMPLE, e.g. AAAS11}"
: "${CATALOGUE_NAME:?set CATALOGUE_NAME, e.g. aalborg_w}"
RESCUE=${RESCUE:-rescue/$SAMPLE}
REPO=${REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}
DEST=results/assess/$SAMPLE
TABLES="breakpoint empty_site junction_class"

for t in $TABLES; do
    [ -s "$RESCUE/$SAMPLE.${t}_counts.tsv" ] || { echo "missing $RESCUE/$SAMPLE.${t}_counts.tsv: save it first" >&2; exit 1; }
done

eval "$(conda shell.bash hook)"
if [ -z "${PYENV:-}" ]; then
    for e in .snakemake/conda/*/; do
        if conda run -p "$e" python -c "import mappy, pysam, pandas" 2>/dev/null; then PYENV=${e%/}; break; fi
    done
fi
: "${PYENV:?no env with mappy + pysam + pandas under .snakemake/conda; set PYENV}"

echo "== contigs $(date)"
"$PYENV/bin/python" "$REPO/tools/contig_counts.py" --bam "$DEST/$SAMPLE.bam" --sample "$SAMPLE" \
    --read-type "${READ_TYPE:-ont}" --contigs "results/detect/$CATALOGUE_NAME.features/contigs.bed" \
    --min-mapq "${MIN_MAPQ:-20}" --threads "${SLURM_CPUS_PER_TASK:-1}" \
    --out "$RESCUE/$SAMPLE.contig_counts.tsv"

echo "== restore $(date)"
for t in $TABLES contig; do
    cp -p "$RESCUE/$SAMPLE.${t}_counts.tsv" "$DEST/"
done
ls -l "$DEST"/*_counts.tsv
echo "== done $(date)"
