#!/usr/bin/env python3
"""Count junction reads without an aligner, to test whether alignment loses them.

For chosen segments, takes k-mers that span each breakpoint (at least --min-side bp on
both sides) and k-mers from the flanking host sequence (a depth control), both strands.
Reads are then searched for these exact k-mers with `grep -F` (fast, no alignment), and
the counts are set against what the BAM-based states credited (n_left / n_right, tied
reads). The catalogue is searched the same way: a junction k-mer that also occurs in
another contig means reads carrying it can legitimately be placed elsewhere.

Exact k-mers miss reads with a sequencing error inside every spanning k-mer, so raw counts
are a slight underestimate. A raw count well above the BAM count means reads that carry
the junction were not credited to it.

    make     segments -> patterns.tsv (kmer, segment, side, kind) + kmers.txt for grep
    count    lines from grep (read sequences, or "contig<TAB>sequence") -> counts.tsv
    report   per segment x observation: raw counts next to the BAM-based state

Typical use (see benchmarks/sbr_deep/README.md):
    python tools/junction_kmers.py make --segments call/segments.tsv --fasta cat.fa \
        --ids segs.txt --out jk
    zcat R1.fq.gz R2.fq.gz | awk 'NR%4==2' | grep -F -f jk/kmers.txt \
        | python tools/junction_kmers.py count --patterns jk/patterns.tsv --out jk/S1.tsv
    python tools/junction_kmers.py report --patterns jk/patterns.tsv --counts jk/*.tsv ...
"""
import argparse
import collections
import os
import sys

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta_subset(path, names):
    """Sequences of the named contigs (streaming; the catalogue need not be indexed)."""
    out, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in names:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name in names:
                buf.append(line.strip())
    if name in names:
        out[name] = "".join(buf).upper()
    return out


def cmd_make(a):
    import pandas as pd
    ids = {l.split()[0] for l in open(a.ids) if l.strip()}
    seg = pd.read_csv(a.segments, sep="\t", dtype=str)
    seg = seg[seg["segment_id"].isin(ids)]
    if seg.empty:
        sys.exit("junction_kmers: none of --ids found in --segments")
    seqs = read_fasta_subset(a.fasta, set(seg["contig"]))
    k, m = a.k, a.min_side
    rows, seen = [], collections.Counter()
    for r in seg.itertuples():
        s = seqs.get(r.contig)
        if s is None:
            continue
        for side, bp, pos, host_dir in (("left", r.bp_left, int(r.shared_start), -1),
                                        ("right", r.bp_right, int(r.shared_end), +1)):
            if not isinstance(bp, str) or not bp:
                continue
            # junction: k-mers covering position pos with >= m bp on each side
            junc = [s[i:i + k] for i in range(pos - k + m, pos - m + 1) if 0 <= i and i + k <= len(s)]
            # host flank control, --flank-offset bp away from the junction, outside the segment
            c, nj = pos + host_dir * a.flank_offset, k - 2 * m + 1
            flank = [s[i:i + k] for i in range(c - nj // 2, c - nj // 2 + nj)
                     if 0 <= i and i + k <= len(s)]
            for kind, kms in (("junction", junc), ("flank", flank)):
                for km in kms:
                    if "N" in km or len(km) != k:
                        continue
                    for x in (km, rc(km)):
                        rows.append((x, r.segment_id, side, kind))
                        seen[x] += 1
    os.makedirs(a.out, exist_ok=True)
    # a k-mer shared by two breakpoints cannot say which one a read came from: drop it
    keep = [r for r in rows if seen[r[0]] == 1]
    with open(os.path.join(a.out, "patterns.tsv"), "w") as fh:
        fh.write("kmer\tsegment_id\tside\tkind\n")
        for r in keep:
            fh.write("\t".join(r) + "\n")
    with open(os.path.join(a.out, "kmers.txt"), "w") as fh:
        for r in keep:
            fh.write(r[0] + "\n")
    nb = len({(r[1], r[2]) for r in keep if r[3] == "junction"})
    sys.stderr.write(f"junction_kmers: {len(seg)} segments, {nb} breakpoints, {len(keep)} k-mers "
                     f"(k={k}, >= {m} bp each side; {len(rows) - len(keep)} shared k-mers dropped)\n")


def load_patterns(path):
    pat, k = {}, None
    with open(path) as fh:
        next(fh)
        for line in fh:
            km, sid, side, kind = line.rstrip("\n").split("\t")
            pat[km] = (sid, side, kind)
            k = len(km)
    return pat, k


def cmd_count(a):
    pat, k = load_patterns(a.patterns)
    reads = collections.Counter()
    labels = collections.defaultdict(set)
    src = open(a.input) if a.input != "-" else sys.stdin
    for line in src:
        line = line.rstrip("\n")
        label, _, seq = line.rpartition("\t")
        seq = seq.upper()
        hit = {pat[seq[i:i + k]] for i in range(len(seq) - k + 1) if seq[i:i + k] in pat}
        for h in hit:           # one read counts once per breakpoint and kind
            reads[h] += 1
            if label:
                labels[h].add(label)
    with open(a.out, "w") as fh:
        fh.write("segment_id\tside\tkind\treads\tlabels\n")
        for h, n in sorted(reads.items()):
            ls = sorted(labels.get(h, ()))
            fh.write(f"{h[0]}\t{h[1]}\t{h[2]}\t{n}\t{','.join(ls[:20])}{',...' if len(ls) > 20 else ''}\n")


def cmd_report(a):
    import pandas as pd
    samples = pd.read_csv(a.samples, sep="\t", dtype=str)
    comp_col = "compartment" if "compartment" in samples.columns else None
    raw = []
    for path in a.counts:
        name = os.path.basename(path).rsplit(".", 1)[0]
        d = pd.read_csv(path, sep="\t", dtype={"segment_id": str})
        d["sample"] = name
        raw.append(d)
    raw = pd.concat(raw)
    missing = sorted(set(samples["sample"]) - set(raw["sample"]))
    if missing:
        sys.exit(f"junction_kmers: no counts file for samples {missing}")
    cat = raw[raw["sample"] == "catalogue"]
    raw = raw[raw["sample"] != "catalogue"].merge(samples[["sample", "timepoint"] + ([comp_col] if comp_col else [])],
                                                  on="sample", how="left")
    if raw["timepoint"].isna().any():
        bad = sorted(raw.loc[raw["timepoint"].isna(), "sample"].unique())
        sys.exit(f"junction_kmers: counts files not in --samples: {bad}")
    keys = ["timepoint"] + ([comp_col] if comp_col else [])
    piv = (raw.pivot_table(index=["segment_id"] + keys, columns=["side", "kind"], values="reads",
                           aggfunc="sum", fill_value=0))
    piv.columns = [f"raw_{s}_{k}" for s, k in piv.columns]
    piv = piv.reset_index()

    pat = pd.read_csv(a.patterns, sep="\t", dtype=str)
    segs = sorted(pat["segment_id"].unique())
    st = pd.read_csv(a.states, sep="\t", dtype={"segment_id": str, "timepoint": str, "compartment": str})
    st = st[st["segment_id"].isin(segs)]
    if comp_col and comp_col not in st.columns and "fraction" in st.columns:
        st = st.rename(columns={"fraction": comp_col})
    cols = [c for c in ["segment_id"] + keys + ["state", "n_breakpoints", "n_left", "n_right", "n", "n_span",
                                                 "n_window", "n_window_tied", "flank_depth"] if c in st.columns]
    grid = st[cols].merge(piv, on=["segment_id"] + keys, how="left")
    for side in ("left", "right"):
        for kind in ("junction", "flank"):
            c = f"raw_{side}_{kind}"
            grid[c] = grid[c].fillna(0).astype(int) if c in grid else 0
    # which breakpoints exist (a k-mer set was made for them)
    has = pat[pat["kind"] == "junction"].groupby("segment_id")["side"].agg(lambda s: set(s))
    grid["raw_junction"] = [
        sum(r[f"raw_{s}_junction"] for s in ("left", "right") if s in has.get(r.segment_id, set()))
        for _, r in grid.iterrows()]
    # other catalogue contigs carrying a junction k-mer
    seg_contig = pd.read_csv(a.segments, sep="\t", dtype=str, usecols=["segment_id", "contig"]).set_index("segment_id")["contig"]
    other = {}
    for r in cat[cat["kind"] == "junction"].itertuples():
        lab = set(str(r.labels).split(",")) - {seg_contig.get(r.segment_id), "nan", "..."}
        other.setdefault(r.segment_id, set()).update(lab)
    grid["junction_in_other_contigs"] = grid["segment_id"].map(lambda s: len(other.get(s, ())))

    # summary
    # raw reads carry the junction in their sequence, so compare with spanning reads (not
    # bridging pairs, whose reads each sit on one side), plus reads tied at MAPQ 0
    span = "n_span" if "n_span" in grid else "n"
    bam = grid[span].fillna(0)
    if "n_window_tied" in grid:
        bam = bam + grid["n_window_tied"].fillna(0)
    grid["_bam_any"] = bam
    print(f"wrote {a.out}: {grid['segment_id'].nunique()} segments x {len(grid) // max(1, grid['segment_id'].nunique())} observations\n")
    print(f"raw = reads containing a junction k-mer; bam = spanning reads credited ({span}) + tied (MAPQ 0) window reads")
    print(f"{'group':<28}{'rows':>7}{'raw':>10}{'bam':>10}{'raw>bam+2':>11}{'raw>=2,n<2':>12}")
    groups = [("all", grid)] + [(f"state={s}", g) for s, g in grid.groupby("state")]
    if a.flag:
        fl = {l.split()[0] for l in open(a.flag) if l.strip()}
        groups.append(("flagged (--flag)", grid[grid["segment_id"].isin(fl)]))
    for name, g in groups:
        b = g["_bam_any"]
        print(f"{name:<28}{len(g):>7}{int(g['raw_junction'].sum()):>10}{int(b.sum()):>10}"
              f"{int((g['raw_junction'] > b + 2).sum()):>11}"
              f"{int(((g['raw_junction'] >= 2) & (g['n'].fillna(0) < 2)).sum()):>12}")
    grid.drop(columns="_bam_any").to_csv(a.out, sep="\t", index=False)
    print(f"\nsegments whose junction k-mers also occur in another catalogue contig: "
          f"{sum(1 for s in segs if other.get(s))} of {len(segs)}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("make")
    m.add_argument("--segments", required=True)
    m.add_argument("--fasta", required=True, help="the catalogue the segments refer to")
    m.add_argument("--ids", required=True, help="file with one segment_id per line")
    m.add_argument("--k", type=int, default=31)
    m.add_argument("--min-side", type=int, default=12, help="bp a junction k-mer must have on each side")
    m.add_argument("--flank-offset", type=int, default=300, help="host flank control: bp away from the junction")
    m.add_argument("--out", required=True, help="output directory")
    c = sub.add_parser("count")
    c.add_argument("--patterns", required=True)
    c.add_argument("--input", default="-", help="matched lines (default stdin)")
    c.add_argument("--out", required=True)
    r = sub.add_parser("report")
    r.add_argument("--patterns", required=True)
    r.add_argument("--counts", nargs="+", required=True,
                   help="count files named <sample>.tsv; catalogue.tsv for the catalogue search")
    r.add_argument("--samples", required=True)
    r.add_argument("--states", required=True)
    r.add_argument("--segments", required=True)
    r.add_argument("--flag", default="", help="file of segment_ids to summarise separately")
    r.add_argument("--out", required=True)
    a = p.parse_args()
    {"make": cmd_make, "count": cmd_count, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    main()
