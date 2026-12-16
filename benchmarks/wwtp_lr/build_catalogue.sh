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
# RESULT holds one directory per sample, each with <sample>_assembly.fasta and the mmseqs
# taxonomy <sample>_assembly.assignRes2.tsv from that sample's own kairos run.
RESULT=${RESULT:-$HOME/projects/kairos-lr/kairos-lr/result}
# Where the assembly FASTA lives, if not beside the assignRes2 table. Tried in order.
FASTA_DIRS=${FASTA_DIRS:-"$RESULT/%s"}
OUT=${OUT:-results/catalogues/aalborg_w.fa}
MINLEN=${MINLEN:-2000}
SAMPLES=${SAMPLES:-"AAI9 AAAS11"}

mkdir -p "$(dirname "$OUT")"
: > "$OUT"
for s in $SAMPLES; do
    fa=""
    for d in $FASTA_DIRS; do
        cand="${d//%s/$s}/${s}_assembly.fasta"
        [ -s "$cand" ] && { fa="$cand"; break; }
    done
    [ -n "$fa" ] || { echo "no ${s}_assembly.fasta under: ${FASTA_DIRS//%s/$s}" >&2
                      echo "set FASTA_DIRS to the directory holding it (%s stands for the sample)" >&2
                      exit 1; }
    echo "$s: $fa" >&2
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

# The catalogue holds both assemblies, so the taxonomy has to as well. Each sample's own kairos
# run already assigned its contigs against GTDB, and assignRes2.tsv is native mmseqs output --
# nine columns, no header, contig first and lineage last -- which is exactly what the pipeline
# reads. tools/subset_taxonomy.py recognises that shape and passes it through unconverted; it
# then keeps the rows whose contig is in this catalogue, so each table's rows for contigs dropped
# by MINLEN fall out on their own. Headerless, so concatenating is simply valid.
TAX=${TAX:-${OUT%.fa}.contig_taxonomy.tsv}
: > "$TAX"
for s in $SAMPLES; do
    t="$RESULT/$s/${s}_assembly.assignRes2.tsv"
    if [ -s "$t" ]; then
        cat "$t" >> "$TAX"
    else
        echo "no assignRes2 table for $s ($t) -- taxonomy will be missing for it" >&2
    fi
done
echo "$TAX: $(wc -l < "$TAX") rows" >&2

n=$(grep -c '^>' "$OUT")
u=$(grep '^>' "$OUT" | sort -u | wc -l)
echo "$OUT: $n contigs, $u distinct names" >&2
[ "$n" = "$u" ] || { echo "duplicate contig names -- the assemblies are not prefixed as expected" >&2; exit 1; }
