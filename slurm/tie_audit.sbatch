#!/bin/bash
# Tie audit (tools/tie_audit.py): which junction-class window W the reads of one sample support.
# Run from the kairos run directory after count_features. Needs mappy, pysam and pandas: uses the
# Snakemake-built python env (.snakemake/conda/*) that has them, or PYENV if set.
#
# Usage (from the run directory):
#   SAMPLE=AAI9 CATALOGUE_NAME=aalborg_w sbatch slurm/tie_audit.sbatch
#   ... optional: SLUDGE=AAAS11 (adds the acceptance bar; needs its breakpoint_counts.tsv),
#       OUTDIR=results/tie_audit, PYENV=/path/to/env; extra args pass through to tie_audit.py
#       (e.g. --n-bps 20000 --windows 75,250,1000,4000)
# Re-summarise later, once the sludge counts exist (seconds, no BAM work):
#   SAMPLE=AAI9 CATALOGUE_NAME=aalborg_w SLUDGE=AAAS11 sbatch slurm/tie_audit.sbatch --reuse
#SBATCH --job-name=kairos_tie_audit
#SBATCH --output=kairos_tie_audit_%j.out
#SBATCH --partition=shared
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00

set -euo pipefail
: "${SAMPLE:?set SAMPLE, e.g. AAI9}"
CAT=${CATALOGUE_NAME:-catalogue}
OUTDIR=${OUTDIR:-results/tie_audit}
REPO=${REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}

eval "$(conda shell.bash hook)"
if [ -z "${PYENV:-}" ]; then
    for e in .snakemake/conda/*/; do
        if conda run -p "$e" python -c "import mappy, pysam, pandas" 2>/dev/null; then PYENV=$e; break; fi
    done
fi
: "${PYENV:?no env with mappy + pysam + pandas under .snakemake/conda; set PYENV}"
conda activate "$PYENV"

SLUDGE_ARGS=()
if [ -n "${SLUDGE:-}" ]; then
    SLUDGE_ARGS=(--sludge-counts "results/assess/$SLUDGE/$SLUDGE.breakpoint_counts.tsv")
fi

python "$REPO/tools/tie_audit.py" \
    --bam "results/assess/$SAMPLE/$SAMPLE.bam" \
    --catalogue "results/detect/$CAT.fa" \
    --features "results/detect/$CAT.features" \
    "${SLUDGE_ARGS[@]}" \
    --out-prefix "$OUTDIR/$SAMPLE" "$@"
