#!/bin/bash
# Download the background runs of runs.tsv (18 runs, ~90 Gb of bases) from ENA.
# Run from benchmarks/sbr_spikein: bash fetch_reads.sh
set -euo pipefail
mkdir -p reads
for run in $(awk -F'\t' 'NR>1 {print $6}' runs.tsv); do
    curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" \
        | tail -n +2 | while IFS=$'\t' read -r _ ftps md5s; do
        IFS=';' read -ra F <<< "$ftps"; IFS=';' read -ra M <<< "$md5s"
        for i in "${!F[@]}"; do
            f=reads/$(basename "${F[$i]}")
            [ -s "$f" ] && echo "${M[$i]}  $f" | md5sum -c --quiet && continue
            wget -q -c -O "$f" "https://${F[$i]}"
            echo "${M[$i]}  $f" | md5sum -c
        done
    done
done
