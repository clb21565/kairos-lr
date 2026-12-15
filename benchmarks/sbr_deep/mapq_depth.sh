#!/bin/bash
#SBATCH -p shared -c 4 --mem 16G -t 2:00:00 -J mapq_depth -o mapq_depth_%j.log
# Are the mphA recipient contigs absent, or just unmappable?
#
# tools/kmer_redundancy.py showed that 48-99.6% of their 150 bp windows hold no 31-mer that is
# unique in the catalogue, so their reads can only tie (MAPQ 0) and count_features drops them
# (assess.min_mapq 20) -> contig_state not_detected. This measures the other half: coverage of
# the same contigs with every read counted (MAPQ 0) against the pipeline's own MAPQ bar, in each
# deep sample. A contig that is abundant but unattributable has q0 depth >> q20 depth ~ 0; a
# contig that is really absent has both near zero. The donor 146_TBBIJ6883B_HS is the control:
# unique, so its two numbers should agree.
#
# Run from the repo root, with no environment activated:
#
#     sbatch benchmarks/sbr_deep/mapq_depth.sh
#
# It needs samtools (workflow/envs/align.yaml) and python with pandas (workflow/envs/python.yaml)
# -- two different envs -- and finds both among the ones snakemake already built under
# .snakemake/conda, so the pipeline's own versions are used. Either can be overridden:
# SAMTOOLS=/path/to/samtools PY=/path/to/python. Anything already on PATH is used as a fallback,
# so an activated env that has them works too. If neither is there, build them once with
#     snakemake assess --use-conda --conda-create-envs-only -s Snakefile
set -euo pipefail
Q=${Q:-20}                                     # assess.min_mapq
SAMPLES=${SAMPLES:-benchmarks/sbr_deep/samples.tsv}
CONTIGS=${CONTIGS:-benchmarks/sbr_deep/brown2024/mpha_contigs.txt}
ASM=${ASM:-results/assess}
OUT=${OUT:-results/call_deep_derep/mpha_mapq_depth.tsv}
# derep renames a merged contig to its cluster representative; used only if it is there
CLUSTERS=${CLUSTERS:-results/detect/sbr_derep.derep/clusters.tsv}
[ -s "$CLUSTERS" ] || CLUSTERS=""
TMP=$(mktemp -d "${TMPDIR:-/tmp}/mapq_depth.XXXXXX"); trap 'rm -rf "$TMP"' EXIT
# python with pandas, and samtools: usually in two different .snakemake/conda envs
PY=${PY:-$(for e in .snakemake/conda/*/; do [ -x "$e/bin/python" ] && "$e/bin/python" -c 'import pandas' 2>/dev/null \
     && echo "$e/bin/python" && break; done)}
[ -n "${PY:-}" ] || PY=$(command -v python3 || true)
[ -n "$PY" ] && "$PY" -c 'import pandas' 2>/dev/null || {
    echo "no python with pandas: build workflow/envs/python.yaml or set PY=" >&2; exit 1; }
SAMTOOLS=${SAMTOOLS:-$(for e in .snakemake/conda/*/; do [ -x "$e/bin/samtools" ] \
     && echo "$e/bin/samtools" && break; done)}
[ -n "${SAMTOOLS:-}" ] || SAMTOOLS=$(command -v samtools || true)
[ -n "$SAMTOOLS" ] || { echo "no samtools: build workflow/envs/align.yaml or set SAMTOOLS=" >&2; exit 1; }
echo "samtools: $SAMTOOLS" >&2; echo "python:   $PY" >&2
mkdir -p "$(dirname "$OUT")"

# Which of the wanted contigs are actually in the BAM? Dereplication renames a merged contig to
# its cluster representative, so look the missing ones up in clusters.tsv (representative, member)
# before giving up on them. Regions must also be passed in header order: samtools view writes them
# in the order given, and samtools coverage then refuses the result as unsorted.
FIRST_BAM=$(while IFS=$'\t' read -r s _; do [ -s "$ASM/$s/$s.bam" ] && { echo "$ASM/$s/$s.bam"; break; }; \
            done < <(tail -n +2 "$SAMPLES"))
[ -n "$FIRST_BAM" ] || { echo "no BAM under $ASM for any sample in $SAMPLES" >&2; exit 1; }
"$SAMTOOLS" view -H "$FIRST_BAM" | awk -F'\t' '$1=="@SQ"{for(i=2;i<=NF;i++) if($i ~ /^SN:/) print substr($i,4)}' \
    > "$TMP/header.txt"
$PY - "$CONTIGS" "$TMP/header.txt" "${CLUSTERS:-}" "$TMP/regions.txt" "$TMP/renamed.tsv" <<'PYEOF'
import sys
want = [x.strip() for x in open(sys.argv[1]) if x.strip()]
header = [x.strip() for x in open(sys.argv[2]) if x.strip()]
hset, order = set(header), {c: i for i, c in enumerate(header)}
rep = {}
if len(sys.argv) > 3 and sys.argv[3]:
    try:
        for line in open(sys.argv[3]):
            r, m = line.rstrip("\n").split("\t")[:2]
            rep[m] = r
    except OSError as e:
        print(f"--clusters: {e}", file=sys.stderr)
keep, renamed, lost = [], [], []
for c in want:
    if c in hset:
        keep.append(c)
    elif rep.get(c) in hset:
        keep.append(rep[c])
        renamed.append((c, rep[c]))
    else:
        lost.append(c)
keep = sorted(set(keep), key=order.__getitem__)     # header order, or coverage calls it unsorted
open(sys.argv[4], "w").write("\n".join(keep) + "\n")
open(sys.argv[5], "w").write("".join(f"{a}\t{b}\n" for a, b in renamed))
print(f"{len(keep)} of {len(want)} contigs are in the BAM", file=sys.stderr)
for a, b in renamed:
    print(f"  {a} -> its representative {b}", file=sys.stderr)
if lost:
    print(f"  not in the BAM and not in any cluster: {', '.join(lost)}", file=sys.stderr)
    print("  (if these were merged by derep, pass CLUSTERS=results/detect/<name>.derep/clusters.tsv)",
          file=sys.stderr)
PYEOF
REGIONS=$(tr '\n' ' ' < "$TMP/regions.txt")
CONTIGS="$TMP/regions.txt"

printf 'sample\tcontig\tnumreads_q0\tmeandepth_q0\tbreadth_q0\tnumreads_q%s\tmeandepth_q%s\tbreadth_q%s\n' \
    "$Q" "$Q" "$Q" > "$TMP/all.tsv"
while IFS=$'\t' read -r s _; do
  bam="$ASM/$s/$s.bam"
  [ -s "$bam" ] || { echo "missing $bam, skipping" >&2; continue; }
  [ -s "$bam.bai" ] || [ -s "${bam%.bam}.bai" ] || "$SAMTOOLS" index -@ 4 "$bam"
  # pull the contigs out once (index seeks), then measure the small BAM twice. The subset comes
  # out in the order the regions were given, so sort it: samtools coverage pileups need sorted.
  "$SAMTOOLS" view -@ 4 -b -o "$TMP/unsorted.bam" "$bam" $REGIONS
  "$SAMTOOLS" sort -@ 4 -T "$TMP/part" -o "$TMP/sub.bam" "$TMP/unsorted.bam"
  "$SAMTOOLS" index "$TMP/sub.bam"
  for q in 0 "$Q"; do
    "$SAMTOOLS" coverage -q "$q" -Q 0 "$TMP/sub.bam" > "$TMP/cov.$q.tsv"
  done
  # coverage columns: rname startpos endpos numreads covbases coverage meandepth ...
  $PY - "$s" "$TMP/cov.0.tsv" "$TMP/cov.$Q.tsv" "$CONTIGS" >> "$TMP/all.tsv" <<'PYEOF'
import sys
import pandas as pd
s, a, b, cf = sys.argv[1:]
want = [x.strip() for x in open(cf) if x.strip()]
cols = ["#rname", "numreads", "coverage", "meandepth"]
x = pd.read_csv(a, sep="\t")[cols].set_index("#rname")
y = pd.read_csv(b, sep="\t")[cols].set_index("#rname")
for c in want:
    if c not in x.index:
        print(f"{c} is not in the BAM header", file=sys.stderr)
        continue
    print("\t".join(map(str, [s, c, x.at[c, "numreads"], x.at[c, "meandepth"], x.at[c, "coverage"],
                              y.at[c, "numreads"], y.at[c, "meandepth"], y.at[c, "coverage"]])))
PYEOF
  echo "measured $s" >&2
done < <(tail -n +2 "$SAMPLES")
mv "$TMP/all.tsv" "$OUT"

$PY - "$OUT" "$Q" <<'PYEOF'
import sys
import pandas as pd
out, q = sys.argv[1], sys.argv[2]
t = pd.read_csv(out, sep="\t")
t["depth_ratio"] = (t[f"meandepth_q{q}"] / t["meandepth_q0"]).round(3)
g = t.groupby("contig").agg(q0=("meandepth_q0", "mean"), qN=(f"meandepth_q{q}", "mean"),
                            breadth_q0=("breadth_q0", "mean"), kept=("depth_ratio", "mean"))
print(f"mean over samples: depth at MAPQ 0 vs MAPQ >= {q} (kept = the fraction that survives)\n")
print(g.sort_values("kept").round(3).to_string())
PYEOF
echo "wrote $OUT"
