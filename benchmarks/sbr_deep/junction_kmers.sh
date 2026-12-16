#!/bin/bash
#SBATCH -p shared -c 24 --mem 48G -t 12:00:00 -J junction_kmers -o junction_kmers_%j.log
# Do reads carrying a junction's sequence get credited to it? Counts reads that contain an
# exact junction k-mer (no aligner) for chosen segments and sets them against states.tsv.
# Segments: the mphA contig and its Brown et al. partners, plus a random control set per state.
# Run from the repo root:  sbatch benchmarks/sbr_deep/junction_kmers.sh
set -euo pipefail
D=${CALL_DIR:-results/call_deep_derep}; N=${CAT:-results/detect/sbr_derep}
SAMPLES=benchmarks/sbr_deep/samples.tsv; O=$D/junction_kmers; mkdir -p $O
PY=$(for e in .snakemake/conda/*/; do [ -x $e/bin/python ] && $e/bin/python -c 'import pandas' 2>/dev/null && echo $e/bin/python && break; done)

# Set SKIP_CATALOGUE=1 to reuse an existing catalogue.tsv.
# 1. segments: mphA pairs (both sides) + per state 250 random two-breakpoint segments
$PY - "$D" "$O" <<'PYEOF'
import sys, pandas as pd
d, o = sys.argv[1:]
p = pd.read_csv(f"{d}/brown2024_pairs.tsv", sep="\t", dtype=str)
m = p[pd.to_numeric(p["mphA"], errors="coerce") == 1]
flag = sorted({s for c in ("seg1", "seg2") for s in m[c].dropna() if s})
st = pd.read_csv(f"{d}/states.tsv", sep="\t", usecols=["segment_id", "state", "n_breakpoints"], dtype=str)
st = st[st["n_breakpoints"].astype(float) >= 1]
ctrl = []
for s, g in st.groupby("state"):
    ids = g["segment_id"].drop_duplicates()
    ctrl += list(ids.sample(min(250, len(ids)), random_state=1))
open(f"{o}/flag.txt", "w").write("\n".join(flag) + "\n")
open(f"{o}/ids.txt", "w").write("\n".join(sorted(set(flag) | set(ctrl))) + "\n")
print(f"{len(flag)} mphA-pair segments, {len(set(ctrl))} control segments", file=sys.stderr)
PYEOF
$PY tools/junction_kmers.py make --segments $D/segments.tsv --fasta $N.fa --ids $O/ids.txt --out $O

# 2. count, all samples and the catalogue in parallel (grep -F does the heavy lifting)
# (loop fed by process substitution, not a pipe: a piped loop runs in a subshell and
# the final wait would not see its background jobs)
while IFS=$'\t' read -r s reads _; do
  ( zcat ${reads//,/ } | awk 'NR%4==2' | { LC_ALL=C grep -F -f $O/kmers.txt || true; } \
      | $PY tools/junction_kmers.py count --patterns $O/patterns.tsv --out $O/$s.tsv
    echo "counted $s" ) < /dev/null &
done < <(tail -n +2 $SAMPLES)
[ "${SKIP_CATALOGUE:-0}" = 1 ] && [ -s $O/catalogue.tsv ] || ( awk '/^>/{if(n)print n"\t"s; n=substr($1,2); s=""; next}{s=s $0} END{print n"\t"s}' $N.fa \
    | { LC_ALL=C grep -F -f $O/kmers.txt || true; } \
    | $PY tools/junction_kmers.py count --patterns $O/patterns.tsv --out $O/catalogue.tsv
  echo "counted catalogue" ) &
wait

# 3. report
$PY tools/junction_kmers.py report --patterns $O/patterns.tsv --counts $(ls $O/*.tsv | grep -v -e report.tsv -e patterns.tsv) \
  --samples $SAMPLES --states $D/states.tsv --segments $D/segments.tsv \
  --flag $O/flag.txt --out $O/report.tsv
