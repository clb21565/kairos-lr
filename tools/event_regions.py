#!/usr/bin/env python3
"""
The sequence around an in situ event's segments, with its features, for a genome browser.

For each chosen event this cuts the recipient's and the donor's shared segment out of the
catalogue with --flank bp on each side (5,000 by default, clipped at the contig ends) and writes
the piece as its own FASTA record. The features come with it twice over, because the two ways of
looking at these regions want different coordinates:

  local.bed       positions within each extracted record: load regions.fa + local.bed
  catalogue.bed   positions on the catalogue contigs: load the catalogue + a full run BAM and
                  jump to a region to see the reads

What is marked: the shared segment, each breakpoint (L or R, with its junction class status when
junction_classes.tsv is there), and the empty site's two flank blocks -- the windows a read must
cover on both sides to be evidence that this host carries no element. The empty site's own
`junction_pos` is a position in the empty-site sequence (left flank joined to right flank), not
on the contig, so there is no one contig base to mark: the join is where the segment was cut out.
With --gff the ORFs overlapping a region are carried across too.

Reads. This does not cut BAMs: `tools/slice_run.py make` already does, with the same +-5 kb pad,
and keeps the alignments exactly as the full run made them. Use catalogue.bed with the full
run's BAM, or a slice's.

Usage, from the run directory:
  python tools/event_regions.py --call-dir results/call_aalborg_w \\
      --features results/detect/aalborg_w.features --catalogue results/detect/aalborg_w.fa \\
      --direction directed --out regions/
  (selection is event_cards.py's: --tier A by default, --direction, --events ID,ID, --max N)

Then in IGV: Genome > Load from File > regions/regions.fa, then File > Load from File >
regions/local.bed. Or load the catalogue and regions/catalogue.bed beside the run's BAM.
Each record is named <event>.<role>, e.g. EV0000123.recipient.
"""

import argparse
import os
import sys

import pandas as pd
import pysam

# the same --tier / --direction / --events / --max selection as the cards, kept in one place
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from event_cards import pick_events, read_tsv  # noqa: E402

ROLES = ("recipient", "donor")
# feature name -> colour, for IGV's itemRgb
COLOUR = {"segment": "255,214,0", "bp": "17,17,17", "empty": "178,60,23", "orf": "120,120,120"}


def span(s):
    a, b = pd.to_numeric([s.get("shared_start", 0), s.get("shared_end", 0)], errors="coerce")
    a = 0 if pd.isna(a) else int(a)
    b = 0 if pd.isna(b) else int(b)
    return min(a, b), max(a, b)


def gff_rows(path, chunk=500_000):
    """ORFs as (contig, start, end, name, strand), 0-based half-open."""
    cols = ["contig", "src", "kind", "start", "end", "score", "strand", "phase", "attr"]
    for c in pd.read_csv(path, sep="\t", comment="#", header=None, names=cols,
                         dtype={"contig": str, "attr": str}, chunksize=chunk):
        c = c[c["kind"].isin(["CDS", "gene"])]
        for r in c.itertuples():
            name = "orf"
            for f in str(r.attr).split(";"):
                if f.startswith("ID="):
                    name = f[3:]
                    break
            yield r.contig, int(r.start) - 1, int(r.end), name, r.strand


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--call-dir", default="results/call")
    p.add_argument("--features", required=True, help="<catalogue>.features")
    p.add_argument("--catalogue", default="", help="catalogue FASTA (default: <features> without .features, + .fa)")
    p.add_argument("--flank", type=int, default=5000, help="bp kept each side of the segment")
    p.add_argument("--sides", default="both", choices=["both", "recipient", "donor"])
    p.add_argument("--gff", default="", help="catalogue GFF, to carry the ORFs across")
    p.add_argument("--tier", default="A", help="A, B or any (default A)")
    p.add_argument("--direction", default="any", help="directed, unresolved or any")
    p.add_argument("--events", action="append", default=[], help="event IDs, comma separated (repeat)")
    p.add_argument("--max", type=int, default=0)
    p.add_argument("--out", default="regions", help="output directory")
    a = p.parse_args(argv)

    cat = a.catalogue or a.features.rstrip("/").replace(".features", "") + ".fa"
    if not os.path.exists(cat):
        sys.exit(f"catalogue FASTA not found: {cat} (give --catalogue)")
    if not os.path.exists(cat + ".fai"):
        pysam.faidx(cat)
    fa = pysam.FastaFile(cat)
    lengths = dict(zip(fa.references, fa.lengths))

    ev = pick_events(read_tsv(os.path.join(a.call_dir, "insitu_events.tsv")), a)
    if not len(ev):
        sys.exit("no events left after --tier / --direction / --events")
    segs = {r["segment_id"]: r for r in read_tsv(os.path.join(a.call_dir, "segments.tsv")).to_dict("records")}
    bps = {r["bp_id"]: r for r in read_tsv(os.path.join(a.features, "breakpoints.tsv")).to_dict("records")}
    jcp = os.path.join(a.features, "junction_classes.tsv")
    if os.path.exists(jcp):
        for r in read_tsv(jcp).to_dict("records"):
            if r["bp_id"] in bps:
                bps[r["bp_id"]]["status"] = r.get("status", "")
    esp = os.path.join(a.features, "empty_sites.tsv")
    es = {r["es_id"]: r for r in read_tsv(esp).to_dict("records")} if os.path.exists(esp) else {}

    roles = ROLES if a.sides == "both" else (a.sides,)
    regions, seen = [], {}
    for e in ev.to_dict("records"):
        for role in roles:
            sid = e.get(f"{role}_segment", "")
            s = segs.get(sid)
            if not s:
                print(f"{e['event_id']}: no segments.tsv row for {sid}, skipped", file=sys.stderr)
                continue
            contig = s["contig"]
            if contig not in lengths:
                print(f"{e['event_id']}: {contig} is not in the catalogue, skipped", file=sys.stderr)
                continue
            lo, hi = span(s)
            start, end = max(0, lo - a.flank), min(lengths[contig], hi + a.flank)
            key = (contig, start, end)
            if key in seen:
                seen[key]["events"].append(f"{e['event_id']}.{role}")
                continue
            r = {"name": f"{e['event_id']}.{role}", "events": [f"{e['event_id']}.{role}"],
                 "contig": contig, "start": start, "end": end, "segment_id": sid,
                 "seg_start": lo, "seg_end": hi, "role": role, "event_id": e["event_id"],
                 "bp_ids": [s.get("bp_left", ""), s.get("bp_right", "")],
                 "empty_site": s.get("empty_site", ""),
                 "clipped": ("L" if lo - a.flank < 0 else "") + ("R" if hi + a.flank > lengths[contig] else "")}
            seen[key] = r
            regions.append(r)

    os.makedirs(a.out, exist_ok=True)
    orfs = {}
    if a.gff:
        for contig, gs, ge, name, strand in gff_rows(a.gff):
            for r in regions:
                if r["contig"] == contig and gs < r["end"] and ge > r["start"]:
                    orfs.setdefault(r["name"], []).append((gs, ge, name, strand))

    fa_path = os.path.join(a.out, "regions.fa")
    local, cato, rows = [], [], []
    with open(fa_path, "w") as f:
        for r in regions:
            seq = fa.fetch(r["contig"], r["start"], r["end"])
            f.write(f">{r['name']} {r['contig']}:{r['start'] + 1}-{r['end']} "
                    f"segment={r['segment_id']} events={','.join(r['events'])}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")

            def feat(s0, e0, name, kind, strand="."):
                """One feature, written in both coordinate systems."""
                local.append((r["name"], max(0, s0 - r["start"]), min(r["end"], e0) - r["start"],
                              name, COLOUR[kind], strand))
                cato.append((r["contig"], s0, e0, f"{r['name']}:{name}", COLOUR[kind], strand))

            feat(r["seg_start"], r["seg_end"], f"segment:{r['segment_id']}", "segment")
            for b in r["bp_ids"]:
                bp = bps.get(b)
                if not bp:
                    continue
                pos = int(float(bp.get("pos", 0)))
                st = bp.get("status", "")
                feat(pos, pos + 1, f"bp:{b}:{bp.get('side', '')}" + (f":{st}" if st else ""), "bp")
            x = es.get(r["empty_site"])
            if x:
                ls, re_ = pd.to_numeric([x.get("left_start"), x.get("right_end")], errors="coerce")
                if not pd.isna(ls):
                    feat(int(ls), r["seg_start"], f"empty:{r['empty_site']}:left", "empty")
                if not pd.isna(re_):
                    feat(r["seg_end"], int(re_), f"empty:{r['empty_site']}:right", "empty")
            for gs, ge, name, strand in orfs.get(r["name"], []):
                feat(max(gs, r["start"]), min(ge, r["end"]), f"orf:{name}", "orf", strand)
            rows.append({"name": r["name"], "event_id": r["event_id"], "role": r["role"],
                         "segment_id": r["segment_id"], "contig": r["contig"],
                         "region_start": r["start"], "region_end": r["end"], "region_len": r["end"] - r["start"],
                         "segment_start_local": r["seg_start"] - r["start"],
                         "segment_end_local": r["seg_end"] - r["start"],
                         "segment_len": r["seg_end"] - r["seg_start"],
                         "flank_clipped": r["clipped"], "events": ",".join(r["events"])})
    pysam.faidx(fa_path)

    def write_bed(path, feats, title):
        with open(path, "w") as f:
            f.write(f'track name="{title}" itemRgb=On\n')
            for chrom, s0, e0, name, rgb, strand in feats:
                f.write(f"{chrom}\t{s0}\t{max(e0, s0 + 1)}\t{name}\t0\t{strand}\t{s0}\t{max(e0, s0 + 1)}\t{rgb}\n")

    write_bed(os.path.join(a.out, "local.bed"), local, "event features (region coordinates)")
    write_bed(os.path.join(a.out, "catalogue.bed"), cato, "event features (catalogue coordinates)")
    with open(os.path.join(a.out, "regions.bed"), "w") as f:
        for r in regions:
            f.write(f"{r['contig']}\t{r['start']}\t{r['end']}\t{r['name']}\n")
    tsv = pd.DataFrame(rows)
    tsv.to_csv(os.path.join(a.out, "regions.tsv"), sep="\t", index=False)

    bp_total = int(tsv["region_len"].sum()) if len(tsv) else 0
    clipped = int((tsv["flank_clipped"] != "").sum()) if len(tsv) else 0
    print(f"{len(regions)} regions from {ev['event_id'].nunique()} events, {bp_total / 1e3:.1f} kbp, "
          f"{clipped} with a flank clipped at a contig end", file=sys.stderr)
    print(f"  {fa_path}\n  {a.out}/local.bed  {a.out}/catalogue.bed  {a.out}/regions.bed  {a.out}/regions.tsv",
          file=sys.stderr)


if __name__ == "__main__":
    main()
