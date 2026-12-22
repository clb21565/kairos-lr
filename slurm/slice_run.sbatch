#!/bin/bash
# A slice of a finished run (tools/slice_run.py): make it, count it, verify it against the full
# run, call it. Run from the full run directory; the BAMs must exist, the full counts need not
# (a sample without them is counted but not verified, with its own mean read length).
#
# Usage (from the run directory):
#   CATALOGUE_NAME=aalborg_w SAMPLES=benchmarks/wwtp_lr/samples.tsv CONFIG=benchmarks/wwtp_lr/config.yaml \
#   BPS=results/tie_audit/AAI9.breakpoints.tsv RANDOM_UNIQUE=5000 OUT=slices/tie sbatch slurm/slice_run.sbatch
# Seed with the full run's in situ calls: EVENTS=results/call/insitu_events.tsv (with or without BPS).
# Optional: RANDOM_SHARED=n, PAD=5000, PYENV=/path/to/env (pysam + mappy + pandas, for the
# pipeline scripts). The tool itself also needs pyyaml: it runs in the submitting environment
# (sbatch passes it on) if that has pandas, pysam and yaml, else in PYENV.
# Re-count and re-verify only (minutes), e.g. after a code change:
#   STEPS="count verify call verify-calls" OUT=slices/tie CONFIG=... sbatch slurm/slice_run.sbatch
# verify-calls needs the full run's results/call (detect_state + insitu finished).
#SBATCH --job-name=kairos_slice
#SBATCH --output=kairos_slice_%j.out
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00

set -euo pipefail
: "${OUT:?set OUT, e.g. slices/tie}"
STEPS=${STEPS:-make count verify call verify-calls}
REPO=${REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}
THREADS=${SLURM_CPUS_PER_TASK:-1}

TOOLPY=$(command -v python || true)
if [ -z "$TOOLPY" ] || ! "$TOOLPY" -c "import pandas, pysam, yaml" 2>/dev/null; then TOOLPY=""; fi
eval "$(conda shell.bash hook)"
if [ -z "${PYENV:-}" ]; then
    for e in .snakemake/conda/*/; do
        if conda run -p "$e" python -c "import mappy, pysam, pandas" 2>/dev/null; then PYENV=${e%/}; break; fi
    done
fi
: "${PYENV:?no env with mappy + pysam + pandas under .snakemake/conda; set PYENV}"
SCRIPTPY=$PYENV/bin/python
if [ -z "$TOOLPY" ]; then
    "$SCRIPTPY" -c "import yaml" 2>/dev/null || { echo "the slice tool needs a python with pandas + pysam + yaml: activate kairos-lr, python -m pip install pysam if it is missing, and resubmit from that shell" >&2; exit 1; }
    TOOLPY=$SCRIPTPY
fi
echo "tool: $TOOLPY   scripts: $SCRIPTPY"
CFG=()
for c in ${CONFIG:-}; do CFG+=(--configfile "$c"); done

for step in $STEPS; do
    echo "== $step $(date)"
    case $step in
    make)
        : "${CATALOGUE_NAME:?set CATALOGUE_NAME}"; : "${SAMPLES:?set SAMPLES}"
        ARGS=()
        for b in ${BPS:-}; do ARGS+=(--bps "$b"); done
        for e in ${EVENTS:-}; do ARGS+=(--events "$e"); done
        "$TOOLPY" "$REPO/tools/slice_run.py" make --catalogue-name "$CATALOGUE_NAME" --samples "$SAMPLES" \
            "${ARGS[@]}" --random-unique "${RANDOM_UNIQUE:-0}" --random-shared "${RANDOM_SHARED:-0}" \
            --pad "${PAD:-5000}" --threads "$THREADS" --out "$OUT" ;;
    count)  "$TOOLPY" "$REPO/tools/slice_run.py" count --slice "$OUT" "${CFG[@]}" --python "$SCRIPTPY" \
            --threads "$THREADS" ;;
    verify) "$TOOLPY" "$REPO/tools/slice_run.py" verify --slice "$OUT" ;;
    call)   "$TOOLPY" "$REPO/tools/slice_run.py" call --slice "$OUT" "${CFG[@]}" --python "$SCRIPTPY" ;;
    verify-calls) "$TOOLPY" "$REPO/tools/slice_run.py" verify-calls --slice "$OUT" "${CFG[@]}" ;;
    *) echo "unknown step $step" >&2; exit 1 ;;
    esac
done
echo "== done $(date)"
