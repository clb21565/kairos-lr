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
# EXCLUDE drops samples from the series by name, space separated. The array size must then
# match the shortened sheet, and the task -> sample mapping is positional, so every task's
# sample shifts: counting is keyed by sample name and resumable, so tasks whose sample is
# already counted simply skip.
#
#   EXCLUDE='SBR_2020-04-10_INF' sbatch --array=1-23 benchmarks/sbr_deep/class_timecourse.sh
#   EXCLUDE='SBR_2020-04-10_INF' REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh
#
# or in one task, counting every sample in turn:
#
#   sbatch benchmarks/sbr_deep/class_timecourse.sh                 # Myxococcota at PHYLUM rank only
#   TAXON=Pseudomonadota sbatch benchmarks/sbr_deep/class_timecourse.sh
#   IDS=my_classes.txt   sbatch benchmarks/sbr_deep/class_timecourse.sh
#
# Counting is resumable: a sample whose counts are already written is skipped, so a job that
# runs out of time can simply be resubmitted.
#
# Outputs under $OUT (default results/class_timecourse):
#   samples.tsv, samples.<task>.tsv   the series, and each array task's private copy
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
# NOTE (audit, 2026-12-28): RANK is matched for EQUALITY against the class's single consensus
# rank, before the taxon is matched (tools/class_timecourse.py:105). host_consensus writes the
# DEEPEST agreeing rank, so a class resolving to Polyangia (class) or Polyangiales (order) is
# NOT selected by RANK=phylum. Of the 187 Myxococcota classes only the 36 at phylum rank are
# reachable this way. Fix the selection before re-running: docs/handoff.md, "an audit of the
# time-course write-up".
TAXON=${TAXON:-Myxococcota}
RANK=${RANK:-phylum}
IDS=${IDS:-}
OUT=${OUT:-results/class_timecourse}
EARLY=${EARLY:-2}                                # timepoints that must be clean
MIN_READS=${MIN_READS:-2}
COMPARTMENT=${COMPARTMENT:-ML}                   # where a recipient is looked for
EXCLUDE=${EXCLUDE:-}                             # sample names to leave out, space separated
PY=${PY:-python}

COUNTS="$OUT/counts"      # kept apart so */*.tsv cannot sweep up patterns.tsv
mkdir -p "$OUT" "$COUNTS"

# Tags this task's scratch files. Two tasks counting one sample used to write the same
# .part and .total.raw, so one could move the other's half-written file into place.
TAG=${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}_${SLURM_ARRAY_TASK_ID:-0}_$$

# Is a counts file whole? cmd_count writes a header, three columns, and each (class, kind)
# exactly once, so a repeated key or a malformed row means two writers interleaved. Prints the
# reason and returns non-zero when it is not; prints nothing and returns 0 when it is.
check_counts() {
    local f="$COUNTS/$1.tsv" t="$COUNTS/$1.total"
    awk -F'\t' -v tot="$t" '
        function fail(msg) { print msg; bad = 1; exit 1 }
        NR == 1 { if ($0 != "junction_class\tkind\treads") fail("bad header"); next }
        NF != 3 { fail(sprintf("malformed row %d", NR)) }
        $3 !~ /^[0-9]+$/ { fail(sprintf("non-numeric count at row %d", NR)) }
        {
            key = $1 SUBSEP $2
            if (key in seen) fail(sprintf("duplicate cell %s/%s", $1, $2))
            seen[key] = 1
        }
        END {
            if (bad) exit 1
            if (NR < 1) fail("empty counts file")
            n = 0
            while ((getline line < tot) > 0) n++
            if (n != 1) fail("total file is not one line")
            if (line !~ /^[^ ]+ [0-9]+$/) fail("malformed total")
        }' "$f"
}

# ── the sample sheet: every series sample whose reads are on disk ────────────
# Every array task builds this, so it MUST be task-private: when all 24 wrote the one path,
# each truncated it while the others were reading it, SLURM_ARRAY_TASK_ID resolved to a
# different sample in each task, and ten samples were never counted while others were counted
# twice. It is derived from runs.tsv and what is on disk, so every task builds the same copy.
SHEET="$OUT/samples${SLURM_ARRAY_TASK_ID:+.$SLURM_ARRAY_TASK_ID}.tsv"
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
dropped=0
while IFS=$'\t' read -r s t c prefix; do
    [ "$s" = "sample" ] && continue
    case " $EXCLUDE " in
        *" $s "*)
            echo "$s: excluded by EXCLUDE, not counted" >&2
            dropped=$((dropped + 1))
            continue
            ;;
    esac
    if [ -s "${prefix}_1.fastq.gz" ]; then
        printf '%s\t%s\t%s\t%s\n' "$s" "$t" "$c" "$prefix" >> "$SHEET"
    else
        echo "no reads for $s (${prefix}_1.fastq.gz), skipped" >&2
        missing=$((missing + 1))
    fi
done < "$SHEET.all"
echo "samples with reads on disk: $(( $(wc -l < "$SHEET") - 1 )), skipped: $missing, excluded: $dropped"

# An excluded sample must not come back through the counts directory: the report globs
# counts/*.tsv, and a file left by an earlier run would otherwise be read again. The grid is
# built from this sheet, so the row is dropped on the join -- but say so, rather than relying
# on it silently.
for s in $EXCLUDE; do
    if [ -s "$COUNTS/$s.tsv" ]; then
        echo "note: $COUNTS/$s.tsv exists and will be ignored" >&2
    fi
done

# ── the k-mers ───────────────────────────────────────────────────────────────
# Which catalogue the classes came from is the one thing a later reader needs and the logs did
# not have: the 2026-12-16 series could not be attributed to a catalogue after the fact. Write
# it both to the log and beside the results, where it outlives the job output.
printf 'CAT=%s\nCLASS_HOSTS=%s\nTAXON=%s\nRANK=%s\nIDS=%s\nCOMPARTMENT=%s\nEXCLUDE=%s\n' \
    "$CAT" "$CLASS_HOSTS" "$TAXON" "$RANK" "${IDS:-}" "$COMPARTMENT" "${EXCLUDE:-}" \
    | tee "$OUT/provenance.$TAG.txt"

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
        # A counts file left by the racing version may be two tasks' output interleaved, so
        # being present is not enough to trust it. Damaged ones are recounted, not skipped.
        if reason=$(check_counts "$s"); then
            echo "$s: already counted, skipping"
            continue
        fi
        echo "$s: counted but $reason -- recounting" >&2
    fi
    echo "=== $s ($t $c) $(date +%H:%M:%S)"
    zcat "${prefix}_1.fastq.gz" "${prefix}_2.fastq.gz" \
        | awk 'NR%4==2 {n++; print} END {print n > "'"$COUNTS/$s.total.$TAG.raw"'"}' \
        | { LC_ALL=C grep -F -f "$OUT/kmers.txt" || true; } \
        | $PY tools/class_timecourse.py count --patterns "$OUT/patterns.tsv" \
              --out "$COUNTS/$s.tsv.$TAG.part"
    mv "$COUNTS/$s.tsv.$TAG.part" "$COUNTS/$s.tsv"
    printf '%s %s\n' "$s" "$(cat "$COUNTS/$s.total.$TAG.raw")" > "$COUNTS/$s.total"
    rm -f "$COUNTS/$s.total.$TAG.raw"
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
