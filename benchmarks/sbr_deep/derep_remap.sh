#!/bin/bash
#SBATCH -p shared -c 16 --mem 120G -t 12:00:00 -J derep_remap -o derep_remap_%j.log
# Does dereplicating the mapping reference give the mphA contigs their reads back?
#
# Everything measured so far says the competition a read faces is mostly biological: the same
# mobile element genuinely sits on many different contigs, and content-based grouping collapses
# the catalogue only ~1.5x. From that we estimated ~25% fewer competitors at the median shared
# junction, hence ~33% more reads -- not enough to lift the mphA receivers (0.37-1.55 expected
# spanning reads) over the ~4.7 that calling `absent` needs. That is arithmetic over group
# structure, not a measurement of reads, so this measures it.
#
# One sample, one remap. Build a reduced reference with tools/kmer_derep.py, map the sample
# against it with the pipeline's own aligner and settings, and compare depth at MAPQ 0 and at
# assess.min_mapq on the mphA contigs against the same numbers from the full reference
# (benchmarks/sbr_deep/brown2024 / results/call_deep_derep/mpha_mapq_depth.tsv).
#
# `kept` is the share of coverage surviving the MAPQ bar. On the full reference the donor
# 146_TBBIJ6883B_HS keeps 0.897 and the receivers keep 0.04-0.47. If dereplication helps, the
# receivers' `kept` rises; if the competition is other organisms rather than other assemblies,
# it barely moves. Either way the donor should stay near 0.9 -- it is the control.
#
# Run from the repo root, no environment activated:
#
#     sbatch benchmarks/sbr_deep/derep_remap.sh
#
# It needs strobealign+samtools (workflow/envs/align.yaml) and python with pandas
# (workflow/envs/python.yaml), and finds both among the envs snakemake already built under
# .snakemake/conda. Override with SAMTOOLS=, PY=, STROBE=. Build them once if missing:
#     snakemake assess --use-conda --conda-create-envs-only -s Snakefile
set -euo pipefail
SAMPLE=${SAMPLE:-DEEP_2020-03-20_ML}           # the deep ML sample the mphA states came from
NOVELTY=${NOVELTY:-0.2}
Q=${Q:-20}                                     # assess.min_mapq
READ_LEN=${READ_LEN:-150}                      # assess.short_read_length
CATALOGUE=${CATALOGUE:-results/detect/sbr_derep.fa}
SAMPLES=${SAMPLES:-benchmarks/sbr_deep/samples.tsv}
CONTIGS=${CONTIGS:-benchmarks/sbr_deep/brown2024/mpha_contigs.txt}
BEFORE=${BEFORE:-results/call_deep_derep/mpha_mapq_depth.tsv}
WORK=${WORK:-results/derep_remap}
OUT=${OUT:-$WORK/mpha_depth_compare.tsv}
THREADS=${SLURM_CPUS_PER_TASK:-8}

PY=${PY:-$(for e in .snakemake/conda/*/; do [ -x "$e/bin/python" ] && "$e/bin/python" -c 'import pandas' 2>/dev/null \
     && echo "$e/bin/python" && break; done)}
[ -n "${PY:-}" ] || PY=$(command -v python3 || true)
[ -n "$PY" ] && "$PY" -c 'import pandas' 2>/dev/null || {
    echo "no python with pandas: build workflow/envs/python.yaml or set PY=" >&2; exit 1; }
SAMTOOLS=${SAMTOOLS:-$(for e in .snakemake/conda/*/; do [ -x "$e/bin/samtools" ] \
     && echo "$e/bin/samtools" && break; done || true)}
[ -n "${SAMTOOLS:-}" ] || SAMTOOLS=$(command -v samtools || true)
[ -n "$SAMTOOLS" ] || { echo "no samtools: build workflow/envs/align.yaml or set SAMTOOLS=" >&2; exit 1; }
STROBE=${STROBE:-$(for e in .snakemake/conda/*/; do [ -x "$e/bin/strobealign" ] \
     && echo "$e/bin/strobealign" && break; done || true)}
[ -n "${STROBE:-}" ] || STROBE=$(command -v strobealign || true)
[ -n "$STROBE" ] || { echo "no strobealign: build workflow/envs/align.yaml or set STROBE=" >&2; exit 1; }
echo "samtools:    $SAMTOOLS" >&2
echo "strobealign: $STROBE" >&2
echo "python:      $PY" >&2
mkdir -p "$WORK"

READS=$(awk -F'\t' -v s="$SAMPLE" '$1==s{print $2}' "$SAMPLES" | tr ',' ' ')
[ -n "$READS" ] || { echo "sample $SAMPLE not in $SAMPLES" >&2; exit 1; }
for r in $READS; do [ -s "$r" ] || { echo "missing reads: $r" >&2; exit 1; }; done
echo "sample $SAMPLE: $READS" >&2

# ── 1. the reduced reference ────────────────────────────────────────────────────────────────
REF=$WORK/greedy_n$NOVELTY.fa
if [ ! -s "$REF" ]; then
    echo "building the reduced reference at novelty $NOVELTY ..." >&2
    "$PY" tools/kmer_derep.py --catalogue "$CATALOGUE" --all --novelty "$NOVELTY" \
        --out-fasta "$REF" --out-clusters "$WORK/clusters.tsv"
fi
grep -c '^>' "$CATALOGUE" > "$WORK/n_before.txt"
echo "reference: $(grep -c '^>' "$REF") contigs, from $(cat "$WORK/n_before.txt")" >&2

# ── 2. map the one sample ───────────────────────────────────────────────────────────────────
BAM=$WORK/$SAMPLE.bam
if [ ! -s "$BAM" ]; then
    T=$(mktemp -d "$WORK/sort.XXXXXX"); trap 'rm -rf "$T"' EXIT
    "$STROBE" -t "$THREADS" -r "$READ_LEN" "$REF" $READS \
        | "$SAMTOOLS" view -1 -@ 4 -o "$T/unsorted.bam" -
    "$SAMTOOLS" sort -@ 4 -m 2G -T "$T/part" -o "$BAM" "$T/unsorted.bam"
    "$SAMTOOLS" index "$BAM"
fi

# ── 3. depth on the mphA contigs, at MAPQ 0 and at the pipeline's bar ───────────────────────
# A contig folded into a representative is not in this reference; look it up in clusters.tsv,
# as mapq_depth.sh does. Regions must go in header order or samtools coverage refuses them.
"$SAMTOOLS" view -H "$BAM" | awk -F'\t' '$1=="@SQ"{for(i=2;i<=NF;i++) if($i ~ /^SN:/) print substr($i,4)}' \
    > "$WORK/header.txt"
"$PY" - "$CONTIGS" "$WORK/header.txt" "$WORK/clusters.tsv" "$WORK/regions.txt" <<'PYEOF'
import sys
want = [x.strip() for x in open(sys.argv[1]) if x.strip()]
header = [x.strip() for x in open(sys.argv[2]) if x.strip()]
hset, order = set(header), {c: i for i, c in enumerate(header)}
rep = {}
for line in open(sys.argv[3]):
    r, m = line.rstrip("\n").split("\t")[:2]
    rep[m] = r
keep, renamed, lost = [], [], []
for c in want:
    if c in hset:
        keep.append(c)
    elif rep.get(c) in hset:
        keep.append(rep[c])
        renamed.append((c, rep[c]))
    else:
        lost.append(c)
keep = sorted(set(keep), key=lambda c: order[c])
open(sys.argv[4], "w").write("".join(c + "\n" for c in keep))
print(f"{len(keep)} of {len(want)} contigs in the reduced reference", file=sys.stderr)
for c, r in renamed:
    print(f"  {c} -> folded into {r}", file=sys.stderr)
for c in lost:
    print(f"  {c} -- not in the reference and not in clusters.tsv", file=sys.stderr)
PYEOF

"$SAMTOOLS" view -b -o "$WORK/subset.bam" "$BAM" $(tr '\n' ' ' < "$WORK/regions.txt")
"$SAMTOOLS" sort -o "$WORK/subset.sorted.bam" "$WORK/subset.bam"
"$SAMTOOLS" index "$WORK/subset.sorted.bam"
"$SAMTOOLS" coverage -q 0  "$WORK/subset.sorted.bam" > "$WORK/cov_q0.txt"
"$SAMTOOLS" coverage -q "$Q" "$WORK/subset.sorted.bam" > "$WORK/cov_qN.txt"

# ── 4. before and after ─────────────────────────────────────────────────────────────────────
"$PY" - "$WORK/cov_q0.txt" "$WORK/cov_qN.txt" "$BEFORE" "$OUT" "$SAMPLE" "$WORK/regions.txt" <<'PYEOF'
import sys
import pandas as pd

# samtools coverage reports every sequence in the BAM header, not just the regions the
# subset holds, so cut it back to the contigs actually asked for.
want = [x.strip() for x in open(sys.argv[6]) if x.strip()]
q0 = pd.read_csv(sys.argv[1], sep="\t").set_index("#rname").reindex(want)
qN = pd.read_csv(sys.argv[2], sep="\t").set_index("#rname").reindex(want)
now = pd.DataFrame({"q0": q0.meandepth, "qN": qN.meandepth,
                    "breadth_q0": q0.coverage})
now["kept"] = (now.qN / now.q0).where(now.q0 > 0).round(3)
now.index.name = "contig"

before = None
try:
    before = pd.read_csv(sys.argv[3], sep="\t")
    before = before.set_index("contig" if "contig" in before.columns else before.columns[0])
    print(f"baseline {sys.argv[3]}: {len(before)} rows, columns "
          f"{list(before.columns)}", file=sys.stderr)
except (OSError, KeyError, ValueError) as e:
    print(f"no usable baseline ({e}); reporting the new run alone", file=sys.stderr)

if before is not None:
    # kept is derived, so derive it here too rather than demanding the column
    if "kept" not in before.columns and {"q0", "qN"} <= set(before.columns):
        before["kept"] = (before.qN / before.q0).where(before.q0 > 0).round(3)
    cols = [c for c in ("q0", "qN", "kept") if c in before.columns]
    if not cols:
        print("baseline has none of q0, qN, kept; reporting the new run alone", file=sys.stderr)
        before = None

if before is not None:
    out = now.add_suffix("_derep").join(before[cols].add_suffix("_full"), how="outer")
    if "kept_full" in out.columns:
        out["kept_change"] = (out["kept_derep"] - out["kept_full"]).round(3)
    out = out.sort_values("kept_full" if "kept_full" in out.columns else "kept_derep")
else:
    out = now.sort_values("kept")
out.to_csv(sys.argv[4], sep="\t")

pd.set_option("display.width", 200)
print(f"\n{sys.argv[5]}, mphA contigs: full reference vs dereplicated", file=sys.stderr)
print(out.round(3).to_string(), file=sys.stderr)
if "kept_change" in out.columns:
    d = out["kept_change"].dropna()
    if len(d):
        print(f"\nkept: median change {d.median():+.3f}, {int((d > 0.05).sum())} of {len(d)} "
              f"contigs up by more than 0.05", file=sys.stderr)
print(f"\nwrote {sys.argv[4]}", file=sys.stderr)
PYEOF
