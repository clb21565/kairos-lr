#!/usr/bin/env python3
"""Build a kairos-lr sample sheet from a sample/groups/date table and a folder of QC'd reads.

Input table (TSV with header), e.g. short_reads/config/binning_groups.tsv:
    sample  groups  date
    UORD41KY7  AS_A  2018-09-28

Reads are looked up as <reads_dir>/<sample><r1_suffix> and <sample><r2_suffix>.
The `groups` value is split into compartment and group on the first separator
(default "AS_A" -> compartment AS, group A); use --group-is-whole to keep it as the
group and leave compartment empty.

Usage:
    python3 tools/make_samplesheet.py binning_groups.tsv results/qc > samples.tsv
    python3 tools/make_samplesheet.py binning_groups.tsv results/qc --only-groups AS_A,INF_A
"""
import argparse
import csv
import os
import sys

COLS = ["sample", "assembly", "reads", "read_type", "timepoint", "group", "compartment"]


def split_groups(value, sep, whole):
    if whole or sep not in value:
        return value, ""
    compartment, group = value.split(sep, 1)
    return group, compartment


def build(rows, reads_dir, r1, r2, sep, whole, only, absolute):
    out, missing = [], []
    for row in rows:
        sample, groups, date = row["sample"].strip(), row["groups"].strip(), row["date"].strip()
        if only and groups not in only:
            continue
        paths = [os.path.join(reads_dir, sample + s) for s in (r1, r2)]
        if absolute:
            paths = [os.path.abspath(p) for p in paths]
        absent = [p for p in paths if not os.path.exists(p)]
        if absent:
            missing.append((sample, absent))
            continue
        group, compartment = split_groups(groups, sep, whole)
        out.append({"sample": sample, "assembly": sample, "reads": ",".join(paths),
                    "read_type": "short_pe", "timepoint": date, "group": group,
                    "compartment": compartment})
    return out, missing


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table")
    ap.add_argument("reads_dir")
    ap.add_argument("--r1-suffix", default="_R1.trimmed.fastq.gz")
    ap.add_argument("--r2-suffix", default="_R2.trimmed.fastq.gz")
    ap.add_argument("--sep", default="_", help="separator between compartment and group in `groups`")
    ap.add_argument("--group-is-whole", action="store_true", help="use `groups` as group, no compartment")
    ap.add_argument("--only-groups", default="", help="comma-separated `groups` values to keep")
    ap.add_argument("--relative", action="store_true", help="keep read paths as given (default: absolute)")
    ap.add_argument("--allow-missing", action="store_true", help="skip samples without reads instead of failing")
    a = ap.parse_args(argv)

    with open(a.table, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    only = {g for g in a.only_groups.split(",") if g}
    out, missing = build(rows, a.reads_dir, a.r1_suffix, a.r2_suffix, a.sep,
                         a.group_is_whole, only, not a.relative)

    for sample, absent in missing:
        print(f"missing reads for {sample}: {' '.join(absent)}", file=sys.stderr)
    if missing and not a.allow_missing:
        print(f"{len(missing)} samples without reads; fix paths or pass --allow-missing", file=sys.stderr)
        return 1

    w = csv.DictWriter(sys.stdout, fieldnames=COLS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sorted(out, key=lambda r: (r["group"], r["compartment"], r["timepoint"], r["sample"])))
    counts = {}
    for r in out:
        counts[(r["group"], r["compartment"])] = counts.get((r["group"], r["compartment"]), 0) + 1
    for (g, c), n in sorted(counts.items()):
        print(f"group {g}\tcompartment {c or '-'}\t{n} samples", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
