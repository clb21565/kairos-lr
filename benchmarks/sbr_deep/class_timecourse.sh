#!/bin/bash
# The class-level time course: does a junction class placed in one group of organisms appear
# during the sampled weeks? Aligner-free, because at shared junctions the aligner credits
# 13-36x fewer reads than carry the junction, and a class is a set of exactly such loci.
#
# Uses ONLY reads already downloaded: the 18 regular SBR runs of benchmarks/sbr_spikein
# (9 ML + 9 INF, 2020-03-20 .. 2020-04-10) and the 6 deep runs of benchmarks/sbr_deep.
# Nothing is fetched. Samples whose FASTQ files are missing are skipped with a warning, and
# the report says which, so a partial series is visible rather than silent.
#
# One pass over a sample's reads runs at roughly 50k reads/s, so a regular SBR run takes
# ~10 min and a deep one over an hour: the whole series is ~11 h in one task. Run it as an
# array instead -- one sample per task -- then collect:
#
#   sbatch --array=1-24 benchmarks/sbr_deep/class_timecourse.sh    # count, one sample each
#   REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh          # the series, when they finish
#
# or in one task, counting every sample in turn:
#
#   sbatch benchmarks/sbr_deep/class_timecourse.sh                 # the 187 Myxococcota classes
#   TAXON=Pseudomonadota sbatch benchmarks/sbr_deep/class_timecourse.sh
#   IDS=my_classes.txt   sbatch benchmarks/sbr_deep/class_timecourse.sh
#
# Counting is resumable: a sample whose counts are already written is skipped, so a job that
# runs out of time can simply be resubmitted.
#
# Outputs under $OUT (default results/class_timecourse):
#   patterns.tsv, kmers.txt           the k-mers searched
#   counts/<sample>.tsv, .total       counts and reads searched, per sample
#   timecourse.tsv / .txt             the series and what it supports
#
#SBATCH --job-name=class_tc
#SBATCH --output=class_tc_%j.out
#SBATCH --partition=shared
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"

CAT=${CAT:-results/detect/sbr_derep}            # the catalogue the classes were built on
CLASS_HOSTS=${CLASS_HOSTS:-class_hosts.min2.tsv}
TAXON=${TAXON:-Myxococcota}
RANK=${RANK:-phylum}
IDS=${IDS:-}
OUT=${OUT:-results/class_timecourse}
EARLY=${EARLY:-2}                                # timepoints that must be clean
MIN_READS=${MIN_READS:-2}
COMPARTMENT=${COMPARTMENT:-ML}                   # where a recipient is looked for
PY=${PY:-python}

COUNTS="$OUT/counts"      # kept apart so */*.tsv cannot sweep up patterns.tsv
mkdir -p "$OUT" "$COUNTS"

# ── the sample sheet: every series sample whose reads are on disk ────────────
SHEET="$OUT/samples.tsv"
{
  printf 'sample\ttimepoint\tcompartment\treads\n'
  awk -F'\t' 'NR>1 && $1!="" {print $1"\t"$2"\t"$5"\tbenchmarks/sbr_spikein/reads/"$6}' \
      benchmarks/sbr_spikein/runs.tsv
  awk -F'\t' 'NR>1 && $1!="" {print $1"\t"$2"\t"$5"\tbenchmarks/sbr_spikein/reads/"$6}' \
      benchmarks/sbr_deep/runs.tsv
} > "$SHEET.all"

: > "$SHEET"
head -1 "$SHEET.all" >> "$SHEET"
missing=0
while IFS=$'\t' read -r s t c prefix; do
    [ "$s" = "sample" ] && continue
    if [ -s "${prefix}_1.fastq.gz" ]; then
        printf '%s\t%s\t%s\t%s\n' "$s" "$t" "$c" "$prefix" >> "$SHEET"
    else
        echo "no reads for $s (${prefix}_1.fastq.gz), skipped" >&2
        missing=$((missing + 1))
    fi
done < "$SHEET.all"
echo "samples with reads on disk: $(( $(wc -l < "$SHEET") - 1 )), skipped: $missing"

# ── the k-mers ───────────────────────────────────────────────────────────────
if [ -n "$IDS" ]; then
    SELECT=(--ids "$IDS")
else
    SELECT=(--class-hosts "$CLASS_HOSTS" --rank "$RANK" --taxon "$TAXON")
fi
if [ -s "$OUT/patterns.tsv" ] && [ -s "$OUT/kmers.txt" ]; then
    echo "k-mers already built in $OUT, reusing them"
else
$PY tools/class_timecourse.py make \
    --classes "$CAT.features/junction_classes.tsv" \
    --breakpoints "$CAT.features/breakpoints.tsv" \
    --fasta "$CAT.fa" "${SELECT[@]}" --out "$OUT"
fi

# ── one pass over each sample's reads ────────────────────────────────────────
# grep -F with a pattern file builds one automaton, so the cost is one read of the FASTQ.
row=0
while IFS=$'\t' read -r s t c prefix; do
    [ "$s" = "sample" ] && continue
    row=$((row + 1))
    # in an array job each task takes one sample; otherwise one task takes them all
    if [ -n "${SLURM_ARRAY_TASK_ID:-}" ] && [ "$row" != "$SLURM_ARRAY_TASK_ID" ]; then
        continue
    fi
    [ -n "${REPORT:-}" ] && continue
    if [ -s "$COUNTS/$s.tsv" ] && [ -s "$COUNTS/$s.total" ]; then
        echo "$s: already counted, skipping"
        continue
    fi
    echo "=== $s ($t $c) $(date +%H:%M:%S)"
    zcat "${prefix}_1.fastq.gz" "${prefix}_2.fastq.gz" \
        | awk 'NR%4==2 {n++; print} END {print n > "'"$COUNTS/$s.total.raw"'"}' \
        | { LC_ALL=C grep -F -f "$OUT/kmers.txt" || true; } \
        | $PY tools/class_timecourse.py count --patterns "$OUT/patterns.tsv" \
              --out "$COUNTS/$s.tsv.part"
    mv "$COUNTS/$s.tsv.part" "$COUNTS/$s.tsv"
    printf '%s %s\n' "$s" "$(cat "$COUNTS/$s.total.raw")" > "$COUNTS/$s.total"
    rm -f "$COUNTS/$s.total.raw"
done < "$SHEET"

if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    echo "array task ${SLURM_ARRAY_TASK_ID} done; run REPORT=1 bash $0 when all have finished"
    exit 0
fi

# ── the time course ──────────────────────────────────────────────────────────
missing_counts=0
while IFS=$'\t' read -r s t c prefix; do
    [ "$s" = "sample" ] && continue
    [ -s "$COUNTS/$s.tsv" ] || { echo "no counts for $s" >&2; missing_counts=$((missing_counts + 1)); }
done < "$SHEET"
if [ "$missing_counts" -gt 0 ]; then
    echo "$missing_counts samples have not been counted yet; report would be partial" >&2
    exit 1
fi

cat "$COUNTS"/*.total > "$OUT/totals.txt"

$PY tools/class_timecourse.py report \
    --counts "$COUNTS"/*.tsv --samples "$SHEET" --patterns "$OUT/patterns.tsv" --totals "$OUT/totals.txt" \
    --compartment "$COMPARTMENT" --early "$EARLY" --min-reads "$MIN_READS" \
    --out "$OUT/timecourse"

echo "done $(date +%H:%M:%S): $OUT/timecourse.txt"
