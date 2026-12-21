#!/bin/bash
# Stage 2 catalogue: the published SBR catalogue with the planted contigs appended, and
# optionally the chimeric decoys. The planted contigs stand in for what an assembly of the
# spiked samples would have produced; nothing is assembled here.
#
# Run from benchmarks/sbr_spikein, after fetch_zenodo.sh and a spikein.py build:
#   BUILD=build bash make_stage2_catalogue.sh            # planted contigs only
#   BUILD=build CHIMERAS=chimeras/chimeras.fa bash make_stage2_catalogue.sh
#
# Output: stage2/catalogue.fa, stage2/samples.tsv (+ .lineages.tsv for the planted contigs).
set -euo pipefail
BUILD=${BUILD:-build}
OUT=${OUT:-stage2}
CAT=${CAT:-data/SBRs_prebuilt_catalogue.fasta.gz}

[ -s "$CAT" ] || { echo "no catalogue at $CAT — run fetch_zenodo.sh" >&2; exit 1; }
[ -s "$BUILD/oracle_catalogue.fa" ] || { echo "no $BUILD/oracle_catalogue.fa" >&2; exit 1; }

# the empty recipient must NOT be in the catalogue: it is a near-duplicate of the carrier and
# competitive mapping then drops both below the MAPQ filter (see README).
if grep -q '_rec_empty' "$BUILD/oracle_catalogue.fa"; then
    echo "$BUILD/oracle_catalogue.fa contains an empty recipient contig;" >&2
    echo "rebuild without --oracle-empty" >&2
    exit 1
fi

mkdir -p "$OUT"
{
    zcat "$CAT"
    cat "$BUILD/oracle_catalogue.fa"
    [ -n "${CHIMERAS:-}" ] && cat "$CHIMERAS"
} > "$OUT/catalogue.fa"

cp "$BUILD/oracle_lineages.tsv" "$OUT/catalogue.planted_lineages.tsv"

# spikein.py writes read paths relative to the build directory; stage 2 runs from the repo
# root, like the other benchmarks, so rewrite them to repo-root-relative paths.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
PREFIX=${HERE#"$REPO"/}/$BUILD
awk -F'\t' -v OFS='\t' -v p="$PREFIX" 'NR == 1 {print; next}
    { n = split($2, a, ","); s = ""
      for (i = 1; i <= n; i++) s = s (i > 1 ? "," : "") p "/" a[i]
      $2 = s; print }' "$BUILD/samples.tsv" > "$OUT/samples.tsv"

grep -c '^>' "$OUT/catalogue.fa" | xargs echo "contigs in $OUT/catalogue.fa:"
echo "sample sheet: $OUT/samples.tsv"
