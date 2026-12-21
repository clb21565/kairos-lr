#!/bin/bash
# Fetch the kairos-lr supplementary data (Zenodo 24932344) into data/:
# the SBR isolate genomes (wgs/), the plasmids and the IS91 copy (plasmids/), and the
# prebuilt SBR catalogue. Run from benchmarks/sbr_spikein: bash fetch_zenodo.sh
set -euo pipefail
REC=https://zenodo.org/records/24932344/files
mkdir -p data
for f in plasmids.tar.gz wgs.tar.gz; do
    [ -s "data/$f" ] || curl -sSL -o "data/$f" "$REC/$f?download=1"
    tar xzf "data/$f" -C data
done
[ -s data/SBRs_prebuilt_catalogue.fasta.gz ] || \
    curl -sSL -o data/SBRs_prebuilt_catalogue.fasta.gz "$REC/SBRs_prebuilt_catalogue.fasta.gz?download=1"
