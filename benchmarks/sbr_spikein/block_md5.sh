#!/bin/bash
# Find (and repair) the corrupt parts of a download, block by block (default 64 MiB blocks).
#   bash block_md5.sh local FILE                 > FILE.blocks   md5 of every block of FILE
#   bash block_md5.sh remote URL BYTES [JOBS]    > ref.blocks    the same from the server,
#        one ranged request per block (retried), streamed to md5: nothing is stored
#   bash block_md5.sh diff A.blocks B.blocks                     blocks that differ
#   bash block_md5.sh repair FILE URL ref.blocks                 re-fetch the blocks of FILE
#        that differ from ref.blocks and write them in place (FILE must be full size)
# A reference made where downloads are known good (e.g. a workstation) lets a corrupt copy
# elsewhere be fixed without downloading it again, and shows WHERE it was corrupt: one bad
# block, many, zero-filled ranges, segment boundaries.
set -uo pipefail
BS=${BLOCK_BYTES:-67108864}

fetch_block() {  # url i bytes -> "i md5"; retries until the block arrives whole
    local url=$1 i=$2 bytes=$3 a b len try out
    a=$(( i * BS )); b=$(( a + BS - 1 )); [ "$b" -ge "$bytes" ] && b=$(( bytes - 1 )); len=$(( b - a + 1 ))
    for try in $(seq 1 60); do
        out=$(curl -sS -f --connect-timeout 30 --speed-limit 10000 --speed-time 120 -r "$a-$b" "$url" 2>/dev/null \
              | tee >(wc -c > "$TMPD/$i.n") | md5sum | cut -d' ' -f1)
        wait; [ "$(cat "$TMPD/$i.n" 2>/dev/null)" = "$len" ] && { echo "$i $out"; return 0; }
        sleep $(( try > 12 ? 60 : try * 5 ))
    done
    echo "block $i: no complete copy after 60 tries" >&2; echo "$i FAILED"
}
export -f fetch_block; export BS

case ${1:-} in
local)
    f=$2; n=$(( ($(stat -c %s "$f") + BS - 1) / BS ))
    for (( i = 0; i < n; i++ )); do
        echo "$i $(dd if="$f" bs="$BS" skip="$i" count=1 iflag=fullblock status=none | md5sum | cut -d' ' -f1)"
    done ;;
remote)
    url=$2 bytes=$3 jobs=${4:-4}; n=$(( (bytes + BS - 1) / BS ))
    TMPD=$(mktemp -d); export TMPD; trap 'rm -rf "$TMPD"' EXIT
    seq 0 $(( n - 1 )) | xargs -P "$jobs" -I{} bash -c 'fetch_block "$0" {} "$1"' "$url" "$bytes" | sort -n ;;
diff)
    join <(sort -k1,1 "$2") <(sort -k1,1 "$3") | awk '$2 != $3 {print $1; n++} END {print n + 0 " differing block(s)" > "/dev/stderr"}' | sort -n ;;
repair)
    f=$2 url=$3 ref=$4; tmp=$(mktemp); bytes=$(stat -c %s "$f")
    bash "$0" local "$f" > "$tmp"
    for i in $(bash "$0" diff "$tmp" "$ref"); do
        a=$(( i * BS )); b=$(( a + BS - 1 )); [ "$b" -ge "$bytes" ] && b=$(( bytes - 1 ))
        want=$(awk -v i="$i" '$1 == i {print $2}' "$ref")
        for try in $(seq 1 30); do
            curl -sS -f --connect-timeout 30 -r "$a-$b" "$url" -o "$tmp.blk" 2>/dev/null
            [ "$(md5sum < "$tmp.blk" | cut -d' ' -f1)" = "$want" ] && break
            sleep $(( try * 5 ))
        done
        if [ "$(md5sum < "$tmp.blk" | cut -d' ' -f1)" = "$want" ]; then
            dd if="$tmp.blk" of="$f" bs="$BS" seek="$i" conv=notrunc status=none; echo "repaired block $i"
        else
            echo "block $i: could not get a good copy" >&2
        fi
    done
    rm -f "$tmp" "$tmp.blk" ;;
*) sed -n '2,11p' "$0"; exit 1 ;;
esac
