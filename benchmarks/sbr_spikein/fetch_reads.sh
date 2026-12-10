#!/bin/bash
# Download the background runs of runs.tsv (18 runs, ~90 Gb of bases) from ENA.
# Run from benchmarks/sbr_spikein: bash fetch_reads.sh [RUN ...]   (default: every run)
# Needs internet. As a SLURM job (one array task per run): see slurm/fetch_reads.sbatch.
# Re-running is safe: finished files are checked (md5) and skipped, partial ones resumed.
# Downloads land in reads/<file>.part and are renamed only once verified, and a lock per
# file stops two jobs writing the same download (the second skips it and says so).
# The ENA API is flaky (calls sometimes hang), so every request is retried, and
# each file is fetched over HTTPS with FTP as fallback (some networks block one).
set -uo pipefail
mkdir -p reads
failed=()

ena_report() {  # run -> "run<TAB>ftp_paths<TAB>md5s<TAB>bytes"; cached in reads/<run>.ena.v2.tsv
    local run=$1 cache=reads/$1.ena.v2.tsv try out
    [ -s "$cache" ] && { cat "$cache"; return 0; }
    for try in 1 2 3 4 5 6; do
        out=$(curl -sS -f --connect-timeout 10 -m 20 \
            "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&fields=fastq_ftp,fastq_md5,fastq_bytes&format=tsv" \
            | tail -n +2) && [ -n "$out" ] && { echo "$out" | tee "$cache"; return 0; }
        echo "  ENA API attempt $try for $run failed, retrying" >&2; sleep $((try * 3))
    done
    # API unreachable: ENA's fastq layout is fixed, so build the paired paths (no md5, no size)
    local sub=${run:0:6} d=""
    [ ${#run} -gt 9 ] && d=/$(printf '%03d' "$((10#${run:9}))")
    local base=ftp.sra.ebi.ac.uk/vol1/fastq/$sub$d/$run/$run
    echo "  ENA API unreachable: using ${base}_{1,2}.fastq.gz, checked with gzip -t" >&2
    printf '%s\t%s\t%s\t%s\n' "$run" "${base}_1.fastq.gz;${base}_2.fastq.gz" "-;-" "-;-"
}

check() {  # md5 file: md5sum, or gzip -t when md5 is "-"
    if [ "$1" = - ]; then gzip -t "$2" 2>/dev/null; else echo "$1  $2" | md5sum -c --quiet >/dev/null 2>&1; fi
}

size() { stat -c %s "$1" 2>/dev/null || echo 0; }

fetch() {  # path md5 bytes out
    local path=$1 md5=$2 bytes=$3 out=$4 part=$4.part proto got lock rc
    exec {lock}> "$out.lock"
    if ! flock -n "$lock"; then
        echo "  $out is being downloaded by another job right now: skipping it here" >&2
        exec {lock}>&-; return 1
    fi
    if [ -s "$out" ] && check "$md5" "$out"; then
        echo "  ok (already there) $out"; exec {lock}>&-; return 0
    fi
    if [ -e "$out" ]; then
        echo "  $out ($(size "$out") bytes) fails its check: resuming it as $part" >&2
        mv -f "$out" "$part"
    fi
    for proto in https ftp https ftp; do
        if [ "$bytes" != - ] && [ "$(size "$part")" -gt "$bytes" ]; then
            echo "  $part is larger than ENA's $bytes bytes: deleting" >&2; rm -f "$part"
        fi
        if [ "$bytes" != - ] && [ "$(size "$part")" -eq "$bytes" ]; then
            rc=0   # already full size: nothing left to fetch, just check it
        else
            echo "  fetching ${proto}://${path}"
            curl -sS -f -C - --retry 3 --connect-timeout 30 -o "$part" "${proto}://${path}"; rc=$?
        fi
        got=$(size "$part")
        if [ "$rc" -ne 0 ]; then
            echo "  $proto download failed (curl exit $rc), $got bytes so far, keeping them to resume" >&2
        elif check "$md5" "$part"; then
            mv -f "$part" "$out"; echo "  ok $out"; exec {lock}>&-; return 0
        elif [ "$bytes" != - ] && [ "$got" -lt "$bytes" ]; then
            echo "  $out: curl finished but only $got of $bytes bytes arrived: resuming" >&2
        else
            echo "  $out: $got bytes (ENA: $bytes) but fails the ${md5:0:8}.. check, so the data is corrupt: deleting, starting over" >&2
            rm -f "$part"
        fi
    done
    exec {lock}>&-; return 1
}

runs=("$@")
[ ${#runs[@]} -gt 0 ] || mapfile -t runs < <(awk -F'\t' 'NR>1 {print $6}' runs.tsv)
for run in "${runs[@]}"; do
    echo "== $run"
    report=$(ena_report "$run") || { echo "  no file report for $run" >&2; failed+=("$run"); continue; }
    IFS=$'\t' read -r _ ftps md5s bytes <<< "$report"
    [ -n "$ftps" ] || { echo "  ENA lists no fastq for $run" >&2; failed+=("$run"); continue; }
    IFS=';' read -ra F <<< "$ftps"; IFS=';' read -ra M <<< "$md5s"; IFS=';' read -ra B <<< "${bytes:--}"
    for i in "${!F[@]}"; do
        fetch "${F[$i]}" "${M[$i]}" "${B[$i]:--}" "reads/$(basename "${F[$i]}")" \
            || failed+=("$(basename "${F[$i]}")")
    done
done

if [ ${#failed[@]} -gt 0 ]; then
    echo "FAILED: ${failed[*]} -- re-run to resume" >&2; exit 1
fi
echo "${#runs[@]} run(s) downloaded and verified"
