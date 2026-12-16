#!/bin/bash
# Build the catalogue for the paired Aalborg West run from the two myloasm assemblies.
#
# Contig names are already sample-prefixed (AAAS11_u7146749ctg), so concatenating gives unique
# names and nothing needs renaming -- which also means the contig taxonomy from the earlier run
# joins straight onto it.
#
#   bash benchmarks/wwtp_lr/build_catalogue.sh
#
# MINLEN drops short contigs before anything else sees them. kairos needs at least
# min_contig_orfs ORFs on a contig to consider it, so very short contigs cost compute and
# produce nothing; 2000 is a cautious floor for long-read assemblies. Set MINLEN=0 to keep all.
set -euo pipefail
PY=${PY:-$(command -v python3 || command -v python || true)}
[ -n "$PY" ] || { echo "no python on PATH; set PY=" >&2; exit 1; }
ASM=${ASM:-/projects/MA/HGT/wastewater_myloasm}
OUT=${OUT:-results/catalogues/aalborg_w.fa}
MINLEN=${MINLEN:-2000}
SAMPLES=${SAMPLES:-"AAI9 AAAS11"}

mkdir -p "$(dirname "$OUT")"
: > "$OUT"
for s in $SAMPLES; do
    fa="$ASM/$s/results/${s}_assembly.fasta"
    [ -s "$fa" ] || { echo "missing assembly: $fa" >&2; exit 1; }
    "$PY" - "$fa" "$MINLEN" >> "$OUT" <<'PYEOF'
import sys
fa, minlen = sys.argv[1], int(sys.argv[2])
name, seq, kept, dropped = None, [], 0, 0
def flush():
    global kept, dropped
    if name is None:
        return
    s = "".join(seq)
    if len(s) >= minlen:
        sys.stdout.write(f">{name}\n{s}\n")
        kept += 1
    else:
        dropped += 1
with open(fa) as fh:
    for line in fh:
        if line.startswith(">"):
            flush()
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
flush()
print(f"{fa}: kept {kept:,} contigs >= {minlen} bp, dropped {dropped:,}", file=sys.stderr)
PYEOF
done

# The catalogue holds both assemblies, so the taxonomy has to as well. Concatenating the two
# per-sample tables is enough: tools/subset_taxonomy.py keys on contig names, so each table's
# header row and any contig dropped by MINLEN fall out on their own.
TAX=${TAX:-${OUT%.fa}.contig_taxonomy.tsv}
: > "$TAX"
for s in $SAMPLES; do
    t="$ASM/$s/results/${s}_contigs.tsv"
    if [ -s "$t" ]; then
        cat "$t" >> "$TAX"
    else
        echo "no contig table for $s ($t) -- taxonomy will be missing for it" >&2
    fi
done
echo "$TAX: $(wc -l < "$TAX") rows" >&2

n=$(grep -c '^>' "$OUT")
u=$(grep '^>' "$OUT" | sort -u | wc -l)
echo "$OUT: $n contigs, $u distinct names" >&2
[ "$n" = "$u" ] || { echo "duplicate contig names -- the assemblies are not prefixed as expected" >&2; exit 1; }
