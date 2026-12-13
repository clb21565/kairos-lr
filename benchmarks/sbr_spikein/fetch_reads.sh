#!/bin/bash
# Download the background runs of runs.tsv (18 runs, ~90 Gb of bases) from ENA.
# Run from benchmarks/sbr_spikein: bash fetch_reads.sh [RUN ...]   (default: every run)
# Needs internet. As a SLURM job (one array task per run): see slurm/fetch_reads.sbatch.
# Re-running is safe: finished files are checked (md5) and skipped, partial ones resumed.
# Downloads land in reads/<file>.part and are renamed only once verified, and a lock per
# file stops two jobs writing the same download (the second skips it and says so).
# The ENA API is flaky (calls sometimes hang), so every request is retried, and
# each file is fetched over HTTPS with FTP as fallback (some networks block one).
# Segmented download: a file over FETCH_SEG_MIN bytes (default 512 MB) is fetched as
# FETCH_SEGMENTS (default 8) HTTPS byte ranges in parallel, since ENA throttles each
# connection (0.6-2 MB/s measured 2026-12-12). Segments sit in reads/<file>.segs/ and resume
# on re-run; the joined file is md5-checked like any other. FETCH_SEGMENTS=1 turns it off.
# A full-size file that fails its md5 is kept as reads/<file>.bad (the latest one only; never
# deleted by this script) so cmp against the good copy, or block_md5.sh, shows where it was corrupt.
# FETCH_STAGE=<dir on a local disk>: download, join and md5-check there, then copy into
# reads/ and check again. Tells a bad network/node (fails on the stage) from bad shared
# storage (passes on the stage, fails after the copy). Needs ~2x the largest file free.
set -uo pipefail
SEGMENTS=${FETCH_SEGMENTS:-8}
SEG_MIN=${FETCH_SEG_MIN:-536870912}
STALLS=${FETCH_STALLS:-30}
STAGE=${FETCH_STAGE:-}
[ -n "$STAGE" ] && { mkdir -p "$STAGE" || exit 1; echo "  staging on $(hostname):$STAGE ($(df -h --output=avail "$STAGE" | tail -1 | tr -d ' ') free)"; }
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

deliver() {  # verified-file md5 out: move it into place; re-check when it crossed filesystems
    local src=$1 md5=$2 out=$3
    mv -f "$src" "$out" || return 1
    [ -z "$STAGE" ] && return 0
    check "$md5" "$out" && { echo "  $out: still passes its md5 after the copy to storage"; return 0; }
    echo "  $out: passed its md5 on $(hostname):$STAGE but FAILS after the copy to storage: kept as $out.bad" >&2
    mv -f "$out" "$out.bad"; return 1
}

get_range() {  # url start end file: append bytes start..end to file, resuming; 0 when complete
    # Keeps trying while bytes arrive; gives up after FETCH_STALLS attempts in a row that
    # got nothing (default 30, with waits up to 2 min: about an hour of ENA refusing us).
    local url=$1 a=$2 b=$3 f=$4 len=$(( $3 - $2 + 1 )) have before stalls=0 code
    while :; do
        have=$(size "$f")
        [ "$have" -gt "$len" ] && { rm -f "$f"; have=0; }
        [ "$have" -eq "$len" ] && return 0
        # One attempt per curl call, appended straight to the segment, so a killed job keeps
        # every byte it got. Only a 206 (ranged) reply is a valid continuation: else roll back.
        before=$have
        curl -sS -f --connect-timeout 30 --speed-limit 10000 --speed-time 120 \
            -r "$(( a + have ))-$b" -D "$f.hdr" "$url" 2>/dev/null >> "$f"
        code=$(awk 'NR == 1 {print $2}' "$f.hdr" 2>/dev/null); rm -f "$f.hdr"
        [ "$code" = 206 ] || truncate -s "$have" "$f"
        have=$(size "$f")
        [ "$have" -eq "$len" ] && return 0
        if [ "$have" -gt "$before" ]; then stalls=0; else stalls=$(( stalls + 1 )); fi
        [ "$stalls" -ge "$STALLS" ] && return 1
        sleep $(( stalls * 4 > 120 ? 120 : stalls * 4 + 1 ))
    done
}

fetch_segmented() {  # path md5 bytes out stage: parallel byte ranges over HTTPS, join + check
    local path=$1 md5=$2 bytes=$3 out=$4 st=$5 dir=$5.segs n=$SEGMENTS seg i a b pids=() bad=0 t0=$SECONDS
    local url=https://$path
    mkdir -p "$dir"
    seg=$(( (bytes + n - 1) / n ))
    echo "  fetching $url as $n parallel segments"
    for (( i = 0; i < n; i++ )); do
        a=$(( i * seg )); b=$(( a + seg - 1 )); [ "$b" -ge "$bytes" ] && b=$(( bytes - 1 ))
        get_range "$url" "$a" "$b" "$dir/$(printf '%03d' "$i")" & pids+=($!)
    done
    (   # progress every 10 min: bytes so far and speed since the last line
        last=$(du -sb "$dir" | cut -f1); while sleep 600; do
            now=$(du -sb "$dir" 2>/dev/null | cut -f1) || exit 0
            echo "  $(date +%H:%M) $(basename "$out"): $(( now / 1048576 )) of $(( bytes / 1048576 )) MB, $(( (now - last) / 1048576 / 600 )) MB/s"
            last=$now; done ) & local prog=$!
    for i in "${!pids[@]}"; do wait "${pids[$i]}" || bad=$(( bad + 1 )); done
    pkill -P "$prog" 2>/dev/null; kill "$prog" 2>/dev/null; wait "$prog" 2>/dev/null
    if [ "$bad" -gt 0 ]; then
        echo "  $bad of $n segments stalled; $(( $(du -sb "$dir" | cut -f1) / 1048576 )) of $(( bytes / 1048576 )) MB kept in $dir" >&2; return 1
    fi
    cat "$dir"/[0-9][0-9][0-9] > "$st.part"
    if [ "$(size "$st.part")" -eq "$bytes" ] && check "$md5" "$st.part"; then
        rm -rf "$dir"
        echo "  md5 ok on $(hostname)${STAGE:+:$STAGE} ($(( bytes / 1048576 / (SECONDS - t0 + 1) )) MB/s)"
        deliver "$st.part" "$md5" "$out" && { echo "  ok $out"; return 0; }
        return 2
    fi
    echo "  $out: joined segments fail the ${md5:0:8}.. check on $(hostname)${STAGE:+:$STAGE}: kept as $st.bad, falling back" >&2
    mv -f "$st.part" "$st.bad"; rm -rf "$dir"; return 2
}

fetch() {  # path md5 bytes out
    local path=$1 md5=$2 bytes=$3 out=$4 proto got lock rc st part
    st=${STAGE:+$STAGE/$(basename "$4")}; st=${st:-$4}; part=$st.part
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
    if [ "$SEGMENTS" -gt 1 ] && [ "$bytes" != - ] && [ "$md5" != - ] && [ "$bytes" -gt "$SEG_MIN" ]; then
        fetch_segmented "$path" "$md5" "$bytes" "$out" "$st"; rc=$?
        exec {lock}>&-
        [ "$rc" -eq 0 ] && return 0
        [ "$rc" -eq 1 ] && return 1   # network trouble: the segments resume on the next run
        exec {lock}> "$out.lock"; flock -n "$lock" || return 1
        echo "  corrupt after joining: one stream at a time instead" >&2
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
            if deliver "$part" "$md5" "$out"; then echo "  ok $out"; exec {lock}>&-; return 0; fi
        elif [ "$bytes" != - ] && [ "$got" -lt "$bytes" ]; then
            echo "  $out: curl finished but only $got of $bytes bytes arrived: resuming" >&2
        else
            echo "  $out: $got bytes (ENA: $bytes) but fails the ${md5:0:8}.. check on $(hostname)${STAGE:+:$STAGE}, so the data is corrupt: kept as $st.bad, starting over" >&2
            mv -f "$part" "$st.bad"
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
