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

Dotplots (--dotplot). Aligns each event's donor region against its recipient region with mappy
(minimap2's library, already a dependency) and draws one dotplot per event, with the shared
segment shaded on both axes and the breakpoints ticked. It answers by eye the question the
`excess_ratio` gate asks with a number: **does the match stop at the breakpoints?** A diagonal
that ends where the segment ends is an element the two contigs share; one that runs on through
the flanks means the two contigs are copies of the same genome, and the event is not HGT. The
page reports, per pair, how much of the aligned sequence lies outside the segment. A pair that
does not align at all is worth looking at too: the segment was called from ORF clusters, not
from this alignment.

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
import html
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


# ---------------------------------------------------------------- pair alignment

def blocks(h):
    """Matched blocks of one mappy hit as (r_start, q_start, length), in forward coordinates of
    both sequences. On the minus strand the query walks backwards from q_en, so a block's query
    start is the lower of its two ends."""
    r = h.r_st
    q = h.q_st if h.strand > 0 else h.q_en
    step = 1 if h.strand > 0 else -1
    out = []
    for ln, op in (h.cigar or [[h.blen, 0]]):
        if op == 0:                       # match/mismatch: both advance
            qa = q if step > 0 else q - ln
            out.append((r, qa, ln))
            r += ln
            q += ln * step
        elif op == 1:                     # insertion to the reference: query only
            q += ln * step
        elif op == 2:                     # deletion from the reference: target only
            r += ln
    return out


def align_pair(target, query, preset):
    """mappy hits of query against target, with their matched blocks. mappy is minimap2's own
    library, so this is the aligner the pipeline already uses."""
    try:
        import mappy
    except ImportError:
        sys.exit("--dotplot needs mappy (pip install mappy), minimap2's python library")
    al = mappy.Aligner(seq=target, preset=preset)
    if not al:
        return []
    hits = []
    for h in al.map(query, cs=False):
        hits.append({"r_st": h.r_st, "r_en": h.r_en, "q_st": h.q_st, "q_en": h.q_en,
                     "strand": h.strand, "mlen": h.mlen, "blen": h.blen, "mapq": h.mapq,
                     "primary": bool(getattr(h, "is_primary", True)),
                     "blocks": blocks(h)})
    return hits


def paf(rec, don, hits):
    for h in hits:
        yield "\t".join(str(x) for x in [
            don["name"], len(don["seq"]), h["q_st"], h["q_en"], "+" if h["strand"] > 0 else "-",
            rec["name"], len(rec["seq"]), h["r_st"], h["r_en"], h["mlen"], h["blen"], h["mapq"],
            "tp:A:" + ("P" if h["primary"] else "S")])


def outside(hits, lo, hi):
    """(aligned bp on the recipient, how much of it falls outside the shared segment)."""
    cov = []
    for h in hits:
        for r0, _, ln in h["blocks"]:
            cov.append((r0, r0 + ln))
    cov.sort()
    tot = out = 0
    end = -1
    for s0, e0 in cov:
        s0 = max(s0, end)
        if e0 <= s0:
            continue
        tot += e0 - s0
        out += max(0, min(e0, lo) - s0) + max(0, e0 - max(s0, hi))
        end = e0
    return tot, out


def dotplot(rec, don, hits, size=320):
    """One SVG: recipient along x, donor along y, the shared segment shaded on both."""
    W = H = size
    lx, ly = max(len(rec["seq"]), 1), max(len(don["seq"]), 1)
    x = lambda p: round(W * min(max(p / lx, 0), 1), 2)
    y = lambda p: round(H - H * min(max(p / ly, 0), 1), 2)
    rs, re_ = rec["seg_start"] - rec["start"], rec["seg_end"] - rec["start"]
    ds, de = don["seg_start"] - don["start"], don["seg_end"] - don["start"]
    g = [f'<rect x="{x(rs)}" y="0" width="{max(x(re_) - x(rs), 1)}" height="{H}" fill="var(--acc)" opacity=".25"/>',
         f'<rect x="0" y="{y(de)}" width="{W}" height="{max(y(ds) - y(de), 1)}" fill="var(--acc)" opacity=".25"/>']
    for p in (rs, re_):
        g.append(f'<line x1="{x(p)}" y1="0" x2="{x(p)}" y2="{H}" stroke="var(--ink)" stroke-width="1" opacity=".55"/>')
    for p in (ds, de):
        g.append(f'<line x1="0" y1="{y(p)}" x2="{W}" y2="{y(p)}" stroke="var(--ink)" stroke-width="1" opacity=".55"/>')
    for h in hits:
        col = "var(--ink)" if h["primary"] else "var(--mute)"
        for r0, q0, ln in h["blocks"]:
            x1, x2 = x(r0), x(r0 + ln)
            y1, y2 = (y(q0), y(q0 + ln)) if h["strand"] > 0 else (y(q0 + ln), y(q0))
            g.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{col}" stroke-width="1.6"/>')
    return (f'<svg viewBox="-1 -1 {W + 2} {H + 2}" role="img" aria-label="dotplot of '
            f'{html.escape(don["name"])} against {html.escape(rec["name"])}">'
            f'<rect x="0" y="0" width="{W}" height="{H}" fill="none" stroke="var(--mute)"/>'
            + "".join(g) + "</svg>")


DOT_PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title><style>
:root{color-scheme:light dark;--bg:light-dark(#fff,#1a1a19);--ink:light-dark(#111,#ecece8);--mute:light-dark(#555,#a8a8a2);--plane:light-dark(#d8d8d4,#33332f);--acc:#ffe600;--bad:light-dark(#b23c17,#ff9e7a)}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 "Hanken Grotesk",system-ui,sans-serif}
.band{padding:clamp(24px,4vw,44px) max(5vw,16px)}.band>*{max-width:1100px;margin-inline:auto}
h1{font-size:clamp(26px,4vw,38px);margin:0 0 10px}p{max-width:70ch;margin:0 0 10px}
.mute{color:var(--mute);font-size:14px}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(100%,340px),1fr));gap:20px}
.cell{background:var(--plane);padding:14px 16px}
.cell h2{font-size:16px;margin:0 0 2px}svg{display:block;width:100%;height:auto}
.n{font-size:13px;color:var(--mute);margin-top:6px}.n b{color:var(--ink)}
.warn b{color:var(--bad)}
</style></head><body>
<header class="band"><div><h1>__TITLE__</h1>
<p>Each plot puts the <b>recipient region along x</b> and the <b>donor region along y</b>, with the shared segment shaded on both axes and its breakpoints ruled. Diagonals are matched blocks; grey ones are secondary hits.</p>
<p class="mute">A diagonal confined to the shaded square is an element the two contigs share. A diagonal that runs on past the rules into the flanks means the two contigs are copies of the same genome, and the pair is not evidence of transfer. "outside the segment" counts aligned recipient bases beyond the breakpoints.</p>
</div></header>
<main class="band"><div class="grid">__CELLS__</div></main></body></html>
"""


def write_dotplots(a, ev, regions, path):
    by = {}
    for r in regions:
        for tag in r["events"]:
            eid, role = tag.rsplit(".", 1)
            by[(eid, role)] = r
    cells, paf_lines, n_pairs, n_none = [], [], 0, 0
    for eid in ev["event_id"]:
        rec, don = by.get((eid, "recipient")), by.get((eid, "donor"))
        if not rec or not don:
            continue
        n_pairs += 1
        hits = align_pair(rec["seq"], don["seq"], a.preset)
        paf_lines += list(paf(rec, don, hits))
        tot, out = outside(hits, rec["seg_start"] - rec["start"], rec["seg_end"] - rec["start"])
        seg = max(rec["seg_end"] - rec["seg_start"], 1)
        if not hits:
            n_none += 1
            note = '<div class="n warn"><b>no alignment</b> between the two regions at preset ' + a.preset + '</div>'
        else:
            frac = 100 * out / tot if tot else 0
            cls = "n warn" if frac > 20 else "n"
            note = (f'<div class="{cls}"><b>{tot:,} bp</b> aligned, <b>{frac:.0f}%</b> of it outside '
                    f'the segment ({seg:,} bp) \u00b7 {len(hits)} hit{"s" if len(hits) != 1 else ""}</div>')
        cells.append(f'<div class="cell"><h2>{html.escape(eid)}</h2>'
                     f'<div class="mute">x {html.escape(rec["contig"])} \u00b7 y {html.escape(don["contig"])}</div>'
                     + dotplot(rec, don, hits) + note + "</div>")
    with open(os.path.join(a.out, "pairs.paf"), "w") as f:
        f.write("\n".join(paf_lines) + ("\n" if paf_lines else ""))
    title = f"Recipient against donor, {n_pairs} events"
    with open(path, "w") as f:
        f.write(DOT_PAGE.replace("__TITLE__", html.escape(title)).replace("__CELLS__", "".join(cells)))
    print(f"{path}: {n_pairs} dotplots, {n_none} pairs with no alignment at preset {a.preset}",
          file=sys.stderr)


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
    p.add_argument("--dotplot", default="", nargs="?", const="dotplots.html",
                   help="draw recipient against donor per event, into this file in --out "
                        "(default dotplots.html); also writes pairs.paf")
    p.add_argument("--preset", default="asm10",
                   help="mappy preset for the pair alignment: asm5 (~0.1%% divergence), asm10, asm20")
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
            r["seq"] = seq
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

    if a.dotplot:
        write_dotplots(a, ev, regions, os.path.join(a.out, a.dotplot))

    bp_total = int(tsv["region_len"].sum()) if len(tsv) else 0
    clipped = int((tsv["flank_clipped"] != "").sum()) if len(tsv) else 0
    print(f"{len(regions)} regions from {ev['event_id'].nunique()} events, {bp_total / 1e3:.1f} kbp, "
          f"{clipped} with a flank clipped at a contig end", file=sys.stderr)
    print(f"  {fa_path}\n  {a.out}/local.bed  {a.out}/catalogue.bed  {a.out}/regions.bed  {a.out}/regions.tsv",
          file=sys.stderr)


if __name__ == "__main__":
    main()
