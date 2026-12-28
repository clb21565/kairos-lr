#!/bin/bash
# The SBR deep run of record: one command, one catalogue, one documented config, provenance
# written beside the results.
#
# Why this exists. The SBR analysis is scientifically finished and its result is a negative:
# on these data the elements are already in place at t0 and the libraries are too shallow to
# establish absence, measured five independent ways (docs/handoff.md). What is NOT finished is
# the provenance -- seven call dirs built by layering four config files, some stages run by
# hand, the catalogue and the counting rule moving between them. This script produces the one
# run a methods section can cite. It is paper hygiene, not a new question: do not expect it to
# change a single conclusion, and in particular do not expect more mphA calls. The power
# arithmetic ruled those out in advance and was right the last two times it was tested.
#
#   bash benchmarks/sbr_deep/final_run.sh --submit     # submit it, from the repo root
#   sbatch benchmarks/sbr_deep/final_run.sh            # the same thing
#   bash benchmarks/sbr_deep/final_run.sh --dry-run    # preflight + snakemake -n, no jobs
#
# It runs, in one driver job that outlives the whole thing:
#   0. preflight: repo state, catalogue, reads, and a refusal if anything is missing
#   1. detect + assess + call on the greedy catalogue   (config_final.yaml)
#   2. call again under block_absent                    (+ config_final_strict.yaml)
#   3. the reports, into results/call_deep_final/report/
#   4. the junction-class host table the time course needs, built on THIS catalogue
#
# The class time course itself is an array job over 23 samples and is not run here; step 4
# prints its command. That separation is deliberate: it is the one piece of SBR compute that
# must actually be redone (see CHECK 1 below), and it should be submitted knowingly.
#
# ─────────────────────────────────────────────────────────────────────────────────────────
# BEFORE THIS IS THE RUN OF RECORD, two open issues touch exactly what it turns on:
#   #5  an unresolved event's tier comes from segment_1 alone (can only lower a tier)
#   #6  a resolved ambiguous host can stop being discordant with the donor (keeps an event
#       that should go) -- live for every event this config resolves
# Neither is fixed in code. Running before they are is FINE, and is the recommended order:
# `rule insitu` consumes only detect/assess outputs (workflow/rules/call.smk:49-66), so a fix to
# scripts/insitu.py invalidates that one leaf rule and nothing else -- the alignment and junction
# counting over the 36 Gbp libraries do not repeat. Re-deriving the event tables afterwards is
#     EXTRA_CONFIG=benchmarks/sbr_deep/config_final.yaml snakemake -s Snakefile \
#         --profile profiles/slurm --forcerun insitu
# and the same with config_final_strict.yaml layered: minutes, not hours. Launch, then fix.
# The script warns and continues; set ISSUES_FIXED=1 to silence the warning.
#
# Reviewed independently 2026-12-28 and both are worse than the tracker says -- #5 goes in BOTH
# tier directions and its suggested fix is backwards, and #6's proposed flag is scoped too
# narrowly to catch the case this config can produce (a resolved host that IS the donor's
# species). docs/handoff.md, "an independent review of insitu.py". Until insitu.py is fixed and
# that one rule re-run, do not quote unresolved tier-A counts from this run; directed ones are
# unaffected.
#
# CHECK 1, the one real re-run. The 2026-12-16 class time course reported 79 classes where the
# deck has 187, which is consistent with it having been built on results/detect/sbr_derep while
# the Myxococcota classes were placed by host_consensus on sbr_greedy -- in which case those
# class IDs are not the deck's and the null is about the wrong classes. Step 4 rebuilds the
# host table on sbr_greedy so the series can be re-run on the catalogue it belongs to. Settle
# the old run first, it is two lines on a login node:
#   awk -F'\t' 'NR>1 && $3=="junction"{print $2}' results/class_timecourse/patterns.tsv \
#       | sort -u | wc -l
#   grep -h -E 'class_timecourse: |not in --fasta|already built' logs/class_tc_*.out | sort -u
#
# (An earlier version of this header gave `cut -f1 patterns.tsv` and `grep '^CAT'`. Both are
# wrong: column 1 is the k-mer, not the class, and CAT is never echoed. See docs/handoff.md.)
#
# CHECK 2. JC0043729's 5 late reads: time, or depth? The deep ML libraries are ~36 Gbp against
# ~5 Gbp for the regular ones, and deep ML sits at both ends of the window. Read
# junction_per_10M per sample in timecourse.tsv, never the raw counts.
# ─────────────────────────────────────────────────────────────────────────────────────────
#
#SBATCH --job-name=sbr_final
#SBATCH --output=sbr_final_%j.out
#SBATCH --partition=shared
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00

set -euo pipefail

if [ "${1:-}" = "--submit" ]; then
    exec sbatch "$0" "${@:2}"
fi
DRY=""
if [ "${1:-}" = "--dry-run" ]; then DRY=1; fi

REPO=${SLURM_SUBMIT_DIR:-$(pwd)}
cd "$REPO"

CONF=benchmarks/sbr_deep/config_final.yaml
CONF_STRICT=benchmarks/sbr_deep/config_final_strict.yaml
CAT_NAME=sbr_greedy
CATALOGUE=results/derep_remap/greedy_n0.2.fa
DET=results/detect/$CAT_NAME
CALLDIR=results/call_deep_final
CALLDIR_STRICT=results/call_deep_final_strict
REPORT=$CALLDIR/report
SAMPLES=benchmarks/sbr_deep/samples.tsv
PAIRS=benchmarks/sbr_deep/brown2024/potential_pairs.tsv

say() { printf '\n── %s %s\n' "$1" "$(date +%F' '%H:%M:%S)"; }
die() { printf 'STOP: %s\n' "$1" >&2; exit 1; }

# ── 0. preflight ────────────────────────────────────────────────────────────────────────
say "preflight"
[ -f Snakefile ] || die "run this from the repo root (no Snakefile here)"
for f in "$CONF" "$CONF_STRICT" "$SAMPLES"; do [ -s "$f" ] || die "missing $f"; done

# The catalogue is built by tools/kmer_derep.py and needs ~120 GB, which this 4 GB driver job
# does not have. Refuse rather than fail three hours in.
[ -s "$CATALOGUE" ] || die "no $CATALOGUE. Build it first (benchmarks/sbr_deep/derep_remap.sh
  builds and measures it), or on its own:
    sbatch -p shared -c 16 --mem 120G -t 12:00:00 --wrap 'python tools/kmer_derep.py \\
        --catalogue results/detect/sbr_derep.fa --all --novelty 0.2 \\
        --out-fasta $CATALOGUE --out-clusters results/derep_remap/clusters.tsv'"

# every deep sample's reads, by the paths the sample sheet gives
missing=0
while IFS=$'\t' read -r s reads _rest; do
    [ "$s" = "sample" ] && continue
    for r in ${reads//,/ }; do
        [ -s "$r" ] || { echo "  missing reads for $s: $r" >&2; missing=$((missing + 1)); }
    done
done < "$SAMPLES"
[ "$missing" -eq 0 ] || die "$missing read files missing; fetch them with
    RUNS_FILE=benchmarks/sbr_deep/runs.tsv sbatch --array=0-5 slurm/fetch_reads.sbatch"

if [ -z "${ISSUES_FIXED:-}" ]; then
    cat >&2 <<'WARN'
  WARNING: issues #5 and #6 are not fixed in code, and both touch what this run turns on.
  This is NOT a reason to stop: only `rule insitu` is re-run afterwards (minutes), not
  detect or assess. But until that happens, do not quote unresolved tier-A counts from this
  run -- see docs/handoff.md, the 2026-12-28 review. Set ISSUES_FIXED=1 to silence this.
WARN
fi

# A run of record is worth nothing if nobody can say which code produced it. Written before
# anything runs, so a job that dies halfway still says what it was.
# the driver (slurm/kairos_driver.sbatch) reads WORKDIR/config.yaml when it exists and
# config/config.yaml otherwise, then layers EXTRA_CONFIG on top. Resolve it the same way, so
# provenance records the layer the run is actually built on.
BASE_CONF="${WORKDIR:-$REPO}/config.yaml"
[ -f "$BASE_CONF" ] || BASE_CONF="$REPO/config/config.yaml"
[ -s "$BASE_CONF" ] || die "no base config at $BASE_CONF"

mkdir -p "$CALLDIR" "$REPORT"
{
    echo "run:        $(date -Is)"
    echo "job:        ${SLURM_JOB_ID:-local}"
    echo "host:       $(hostname)"
    echo "repo:       $REPO"
    echo "commit:     $(git rev-parse HEAD 2>/dev/null || echo 'not a git checkout')"
    echo "branch:     $(git rev-parse --abbrev-ref HEAD 2>/dev/null || echo '-')"
    echo "tracking:   $(git status -sb 2>/dev/null | head -1)"
    echo "catalogue:  $CATALOGUE ($(grep -c '^>' "$CATALOGUE") contigs)"
    echo "config:     $BASE_CONF (base) + $CONF (+ $CONF_STRICT for the strict call)"
    echo "issues:     #5, #6 ${ISSUES_FIXED:+declared fixed}${ISSUES_FIXED:-NOT fixed at run time}"
    echo
    echo "── modified tracked files (these change the code; none expected) ──"
    git status --porcelain --untracked-files=no 2>/dev/null || true
    echo
    echo "── untracked files (run artefacts; listed, not a blocker) ──"
    git status --porcelain --untracked-files=normal 2>/dev/null | grep '^??' || echo "  none"
    echo
    echo "── $BASE_CONF (base layer: the driver reads WORKDIR/config.yaml when it exists,"
    echo "   else config/config.yaml; it is NOT necessarily tracked, hence this copy) ──"
    cat "$BASE_CONF"
    echo
    echo "── $CONF ──"
    cat "$CONF"
    echo
    echo "── $CONF_STRICT ──"
    cat "$CONF_STRICT"
} > "$REPORT/provenance.txt"
echo "provenance: $REPORT/provenance.txt"
# Only TRACKED modifications are a problem: they mean the recorded commit does not describe
# the code that ran. Untracked files are run artefacts -- logs, results, out_dir/, a workdir
# config.yaml -- and a working HPC checkout always has them. Blocking on those (as this did
# on 2026-12-28) is a false alarm that teaches people to pass ALLOW_DIRTY by reflex, which
# would then hide a real tracked edit.
if [ -n "$(git status --porcelain --untracked-files=no 2>/dev/null)" ] && [ -z "${ALLOW_DIRTY:-}" ]; then
    die "tracked files are modified, so commit $(git rev-parse --short HEAD) does not describe
  the code this would run:
$(git status --porcelain --untracked-files=no)
  Commit them, or set ALLOW_DIRTY=1 if they are deliberately uncommitted."
fi

eval "$(conda shell.bash hook)"
conda activate kairos-lr
PY=${PY:-python}

if [ -n "$DRY" ]; then
    say "dry run: what snakemake would do"
    EXTRA_CONFIG="$CONF" bash slurm/kairos_driver.sbatch detect assess call -n
    exit 0
fi

# ── 1. detect + assess + call, the run of record ────────────────────────────────────────
# The driver is reused rather than copied so this cannot drift from the way every other run
# on this project was launched. Its #SBATCH lines are comments when it is run with bash: it
# executes inside THIS allocation, which is why this job holds a 7-day limit.
say "1/4  detect + assess + call -> $CALLDIR"
EXTRA_CONFIG="$CONF" bash slurm/kairos_driver.sbatch detect assess call

# ── 2. the same call under block_absent ─────────────────────────────────────────────────
say "2/4  call under block_absent -> $CALLDIR_STRICT"
EXTRA_CONFIG="$CONF $CONF_STRICT" bash slurm/kairos_driver.sbatch call

# ── 3. the reports ──────────────────────────────────────────────────────────────────────
# Each is wrapped: a report that fails must not lose the run. Failures are listed at the end.
say "3/4  reports -> $REPORT"
failed=""
run_report() {
    local name=$1; shift
    echo "  $name"
    if ! "$@" > "$REPORT/$name" 2> "$REPORT/$name.err"; then
        echo "    FAILED, see $REPORT/$name.err" >&2
        failed="$failed $name"
    fi
}

run_report insitu_summary.txt $PY tools/insitu_summary.py --call-dir "$CALLDIR" --states \
    --junction-classes "$DET.features/junction_classes.tsv"
run_report insitu_summary_strict.txt $PY tools/insitu_summary.py --call-dir "$CALLDIR_STRICT" --states \
    --junction-classes "$DET.features/junction_classes.tsv"

# where candidates drop out, and what the two relaxed readings would have given
run_report call_funnel.txt $PY tools/call_funnel.py --call-dir "$CALLDIR" --observed ML

# the state table, the insitu_* files with their reasons and tiers, and pool vs block_absent
# as a state-change table: the honest size of what pooling buys
run_report call_report.txt $PY tools/call_report.py --call-dir "$CALLDIR" \
    --features "$DET.features" --compare "$CALLDIR_STRICT" --pairs "$PAIRS"

# the taxon-level reading -- the claim this config is built to support
run_report taxon_movement.txt $PY tools/taxon_movement.py --events "$CALLDIR/insitu_events.tsv" \
    --taxonomy "$DET.assignRes2.tsv" --rank p --min-assigned 2 \
    --out "$REPORT/taxon_movement.tsv"

# Brown et al.'s published pairs through this run, both counting rules side by side
if [ -s "$PAIRS" ]; then
    run_report brown2024_pairs.txt $PY tools/compare_pairs.py --pairs "$PAIRS" \
        --features "$DET.features" --fai "$DET.fa.fai" --call-dir "$CALLDIR" \
        --insitu "pool=$CALLDIR/insitu_events.tsv" \
        --insitu "block_absent=$CALLDIR_STRICT/insitu_events.tsv" \
        --flag mphA --out "$REPORT/brown2024_pairs.tsv"
fi

# ── 4. the junction-class host table, on THIS catalogue ─────────────────────────────────
# CHECK 1 in the header: class IDs belong to the catalogue they were built on, and the time
# course must use the same one as the classes it follows. --min-assigned 2 is the deck's
# table (class_hosts.min2.tsv); it barely bites (195 classes catalogue-wide have fewer than
# two classified candidates) but it is what the 61-83% bracket was computed under.
say "4/4  junction-class hosts on $CAT_NAME"
HOSTS=$REPORT/class_hosts.$CAT_NAME.min2.tsv
if $PY tools/host_consensus.py --loci "$DET.features/junction_loci.tsv" \
        --taxonomy "$DET.assignRes2.tsv" --classes "$DET.features/junction_classes.tsv" \
        --min-assigned 2 --out "$HOSTS" 2> "$REPORT/class_hosts.err"; then
    n=$(awk -F'\t' 'NR>1 && $0 ~ /Myxococcota/' "$HOSTS" | wc -l)
    echo "  $HOSTS: $n rows mentioning Myxococcota (the deck's figure is 187 classes)"
else
    echo "  FAILED, see $REPORT/class_hosts.err" >&2
    failed="$failed class_hosts"
fi

say "done"
if [ -n "$failed" ]; then echo "reports that failed:$failed" >&2; fi
cat <<EOF

results    $CALLDIR   (pool + resolve + sequence, the run of record)
           $CALLDIR_STRICT   (block_absent, the conservative companion)
reports    $REPORT
commit     $(git rev-parse --short HEAD 2>/dev/null || echo '-')

The class time course is NOT run here. On this catalogue, with this host table:

    CAT=$DET CLASS_HOSTS=$HOSTS OUT=results/class_timecourse_greedy \\
    EXCLUDE='SBR_2020-04-10_INF' sbatch --array=1-23 benchmarks/sbr_deep/class_timecourse.sh

    CAT=$DET CLASS_HOSTS=$HOSTS OUT=results/class_timecourse_greedy \\
    EXCLUDE='SBR_2020-04-10_INF' REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh

Pass EXCLUDE to both steps and keep the array size matched to the sheet: the task -> sample
mapping is positional. Read junction_per_10M in timecourse.tsv, not raw counts (CHECK 2).
EOF
