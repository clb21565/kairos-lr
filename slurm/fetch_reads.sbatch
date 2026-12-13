#!/bin/bash
# Download the SBR spike-in background runs (benchmarks/sbr_spikein/runs.tsv) from ENA as a
# SLURM array, one task per run. Needs internet on the compute nodes; each task checks first
# and fails fast if ENA is unreachable.
#
# Usage (from anywhere inside the repo):
#   n=$(( $(wc -l < benchmarks/sbr_spikein/runs.tsv) - 2 ))
#   sbatch --array=0-$n%6 slurm/fetch_reads.sbatch      # %6: at most 6 downloads at once
# Re-submitting is safe: verified files are skipped and partial ones resumed. To redo only
# some runs, give the array the matching row indices (0 = first run in runs.tsv).
# Without --array the job fetches every run, one after another.
# RUNS_FILE: another run table with the run accession in column 6, e.g. the SBR deep samples:
#   RUNS_FILE=benchmarks/sbr_deep/runs.tsv sbatch --array=0-5 slurm/fetch_reads.sbatch
# Large files go as FETCH_SEGMENTS (default 8) parallel byte ranges (see fetch_reads.sh);
# sbatch passes the environment, so FETCH_SEGMENTS=4 sbatch ... works.
# FETCH_STAGE=<node-local dir>: download + md5 there, then copy to reads/ and md5 again
# (separates a bad node/network from bad shared storage), e.g. FETCH_STAGE=/tmp/$USER/kairos_fetch
# Reads always land in benchmarks/sbr_spikein/reads.
#SBATCH --job-name=kairos_fetch_reads
#SBATCH --output=kairos_fetch_reads_%A_%a.out
#SBATCH --partition=shared
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=2-00:00:00

set -euo pipefail
SUBMIT=${SLURM_SUBMIT_DIR:-$(pwd)}
REPO=${REPO:-$(git -C "$SUBMIT" rev-parse --show-toplevel)}
DIR=$REPO/benchmarks/sbr_spikein
[ -f "$DIR/fetch_reads.sh" ] || { echo "no benchmarks/sbr_spikein/fetch_reads.sh under $REPO; set REPO" >&2; exit 1; }
RUNS_FILE=${RUNS_FILE:-$DIR/runs.tsv}
case $RUNS_FILE in /*) ;; *) RUNS_FILE=$REPO/$RUNS_FILE ;; esac
[ -f "$RUNS_FILE" ] || { echo "no run table $RUNS_FILE" >&2; exit 1; }
cd "$DIR"

echo "host $(hostname): checking internet"
curl -sS -o /dev/null --connect-timeout 15 -m 30 https://www.ebi.ac.uk/ena/portal/api/ \
    || { echo "cannot reach ENA from $(hostname): no internet on this node?" >&2; exit 1; }

if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    run=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR == i + 2 {print $6}' "$RUNS_FILE")
    [ -n "$run" ] || { echo "no row $SLURM_ARRAY_TASK_ID in $RUNS_FILE" >&2; exit 1; }
    # ENA has bad hours: retry the whole run (segments resume) for up to FETCH_ROUNDS rounds
    for round in $(seq 1 "${FETCH_ROUNDS:-12}"); do
        bash fetch_reads.sh "$run" && exit 0
        echo "round $round incomplete; waiting 10 min, then resuming"; sleep 600
    done
    exit 1
else
    mapfile -t runs < <(awk -F'\t' 'NR > 1 {print $6}' "$RUNS_FILE")
    bash fetch_reads.sh "${runs[@]}"
fi
