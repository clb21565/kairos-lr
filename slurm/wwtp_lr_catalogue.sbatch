#!/bin/bash
# Build the paired Aalborg West catalogue (benchmarks/wwtp_lr/build_catalogue.sh) as a SLURM
# job. The assemblies are large enough that filtering them is real work, and the login node is
# not the place for it.
#
# Usage (from the repo root):
#   sbatch slurm/wwtp_lr_catalogue.sbatch
#   RESULT=~/projects/kairos-lr/kairos-lr/result sbatch slurm/wwtp_lr_catalogue.sbatch
#   MINLEN=0 sbatch slurm/wwtp_lr_catalogue.sbatch          # keep every contig
#   SAMPLES="AAI9 AAAS11" OUT=results/catalogues/aalborg_w.fa sbatch slurm/wwtp_lr_catalogue.sbatch
#
# sbatch passes the environment through, so every variable build_catalogue.sh reads works here:
# RESULT (one subdirectory per sample), FASTA_DIRS (where the assembly FASTA is, if not beside
# its assignRes2 table; %s stands for the sample), OUT, MINLEN, SAMPLES, TAX.
#
# It streams one contig at a time, so memory stays flat whatever the assemblies weigh; the cost
# is a single pass over each FASTA. Resubmitting rebuilds from scratch -- OUT is truncated at
# the start, so a partial file from a killed job is never mistaken for a finished one.
# Check on it with: squeue --me ; tail -f kairos_wwtp_catalogue_<jobid>.out
#SBATCH --job-name=kairos_wwtp_catalogue
#SBATCH --output=kairos_wwtp_catalogue_%j.out
#SBATCH --partition=shared
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00

set -euo pipefail
REPO=${SLURM_SUBMIT_DIR:-$(pwd)}
SCRIPT=$REPO/benchmarks/wwtp_lr/build_catalogue.sh
[ -f "$SCRIPT" ] || { echo "no benchmarks/wwtp_lr/build_catalogue.sh under $REPO" >&2; exit 1; }

eval "$(conda shell.bash hook)"
conda activate kairos-lr

cd "$REPO"
bash "$SCRIPT"

OUT=${OUT:-results/catalogues/aalborg_w.fa}
TAX=${TAX:-${OUT%.fa}.contig_taxonomy.tsv}
echo
echo "catalogue: $OUT ($(du -h "$OUT" | cut -f1))"
echo "taxonomy:  $TAX ($(wc -l < "$TAX") rows)"
echo
echo "next:"
echo "  EXTRA_CONFIG=benchmarks/wwtp_lr/config.yaml sbatch slurm/kairos_driver.sbatch detect assess call"
