#!/bin/bash
# Download the background runs of runs.tsv (18 runs, ~90 Gb of bases) from ENA.
# Run from benchmarks/sbr_spikein: bash fetch_reads.sh [RUN ...]   (default: every run)
# Needs internet. As a SLURM job (one array task per run): see slurm/fetch_reads.sbatch.
# Re-running is safe: finished files are checked (md5) and skipped, partial ones resumed.
# The ENA API is flaky (calls sometimes hang), so every request is retried, and
# each file is fetched over HTTPS with FTP as fallback (some networks block one).
set -uo pipefail
mkdir -p reads
failed=()

ena_report() {  # run -> "run<TAB>ftp_paths<TAB>md5s"; cached in reads/<run>.ena.tsv
    local run=$1 cache=reads/$1.ena.tsv try out
    [ -s "$cache" ] && { cat "$cache"; return 0; }
    for try in 1 2 3 4 5 6; do
        out=$(curl -sS -f --connect-timeout 10 -m 20 \
            "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" \
            | tail -n +2) && [ -n "$out" ] && { echo "$out" | tee "$cache"; return 0; }
        echo "  ENA API attempt $try for $run failed, retrying" >&2; sleep $((try * 3))
    done
    # API unreachable: ENA's fastq layout is fixed, so build the paired paths (no md5)
    local sub=${run:0:6} d=""
    [ ${#run} -gt 9 ] && d=/$(printf '%03d' "$((10#${run:9}))")
    local base=ftp.sra.ebi.ac.uk/vol1/fastq/$sub$d/$run/$run
    echo "  ENA API unreachable: using ${base}_{1,2}.fastq.gz, checked with gzip -t" >&2
    printf '%s\t%s\t%s\n' "$run" "${base}_1.fastq.gz;${base}_2.fastq.gz" "-;-"
}

check() {  # md5 file: md5sum, or gzip -t when md5 is "-"
    if [ "$1" = - ]; then gzip -t "$2" 2>/dev/null; else echo "$1  $2" | md5sum -c --quiet >/dev/null 2>&1; fi
}

fetch() {  # path md5 out
    local path=$1 md5=$2 out=$3 proto
    if [ -s "$out" ] && check "$md5" "$out"; then
        echo "  ok (already there) $out"; return 0
    fi
    for proto in https ftp https ftp; do
        echo "  fetching ${proto}://${path}"
        if curl -sS -f -C - --retry 3 --connect-timeout 30 -o "$out" "${proto}://${path}"; then
            check "$md5" "$out" && { echo "  ok $out"; return 0; }
            echo "  $out complete but fails its check: deleting, starting over" >&2; rm -f "$out"
        else
            echo "  $proto download failed (curl exit $?), keeping partial file to resume" >&2
        fi
    done
    return 1
}

runs=("$@")
[ ${#runs[@]} -gt 0 ] || mapfile -t runs < <(awk -F'\t' 'NR>1 {print $6}' runs.tsv)
for run in "${runs[@]}"; do
    echo "== $run"
    report=$(ena_report "$run") || { echo "  no file report for $run" >&2; failed+=("$run"); continue; }
    IFS=$'\t' read -r _ ftps md5s <<< "$report"
    [ -n "$ftps" ] || { echo "  ENA lists no fastq for $run" >&2; failed+=("$run"); continue; }
    IFS=';' read -ra F <<< "$ftps"; IFS=';' read -ra M <<< "$md5s"
    for i in "${!F[@]}"; do
        fetch "${F[$i]}" "${M[$i]}" "reads/$(basename "${F[$i]}")" || failed+=("$(basename "${F[$i]}")")
    done
done

if [ ${#failed[@]} -gt 0 ]; then
    echo "FAILED: ${failed[*]} -- re-run to resume" >&2; exit 1
fi
echo "${#runs[@]} run(s) downloaded and verified"
