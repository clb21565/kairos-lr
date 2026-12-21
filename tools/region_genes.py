#!/usr/bin/env python3
"""
The genes over each in situ event's regions, recipient against donor, as one gene map per event.

`tools/event_regions.py` cuts each event's two segments out of the catalogue with their flanks
and writes them as records named <event>.<role> in regions.fa. Annotate that FASTA with PROKKA
and you have, per event, what the two contigs actually carry across the breakpoints. This draws
it: two tracks, the recipient above and the donor below, **aligned at the start of the shared
segment and drawn to one scale**, so a gene in the segment sits above its counterpart.

What the picture answers that a dotplot does not: the dotplot says whether the match stops at
the breakpoints; this says *what the matching part is* -- an integron, a transposon, a phage, a
resistance gene -- and what sits in the flanks on either side, which is the host context the
element landed in.

Read, per event:
  * the shaded band is the shared segment; the ruled lines are its breakpoints
  * arrows are CDS, pointing with the strand, above the line forward and below it reverse
  * colour is what the product says: mobility (transposase, integrase, recombinase, conjugation),
    resistance, hypothetical, everything else
  * grey ribbons between the tracks are the aligned blocks from pairs.paf, when it is there, so
    you can see which genes the alignment actually pairs up
  * a gene is named if PROKKA gave it a gene name; hypotheticals are left unlabelled

Inputs: the directory event_regions.py wrote, and a PROKKA run **over regions.fa** -- its
coordinates are then positions within each region record, which is what this draws. Point
--prokka at the output directory (its .gff and .tsv are found by suffix) or give --gff/--ftsv.

Usage, from the run directory:
  python tools/region_genes.py --regions regions/ --prokka regions/PROKKA_12202026 \\
      --out regions/genes.html

  (PROKKA itself, if it has not been run:
   prokka --outdir regions/PROKKA --prefix regions --kingdom Bacteria --cpus 8 regions/regions.fa)

Also writes genes.tsv beside the page: one row per CDS, with its position relative to the
segment (segment / flank_left / flank_right / crossing), so the same reading can be grepped.
"""

import argparse
import html
import os
import re
import sys

import pandas as pd

# ---------------------------------------------------------------- gene classes
# What a product line has to say to be called mobility or resistance. Deliberately plain: these
# are PROKKA's own words, and the page prints the product so a wrong call is visible.
MOBILITY = re.compile(
    r"transpos|integrase|recombinase|resolvase|insertion sequence|\bIS[0-9]|invertase|"
    r"relaxase|conjugal|conjugative|\btra[A-Z]\b|\btrb[A-Z]\b|mobilization|\bmob[A-Z]\b|"
    r"type IV secretion|plasmid|phage|capsid|terminase|portal|tail |integron|"
    r"site-specific|CRISPR|cas[0-9]|toxin-antitoxin|addiction", re.I)
RESISTANCE = re.compile(
    r"resistance|beta-lactamase|lactamase|efflux|multidrug|aminoglycoside|chloramphenicol|"
    r"tetracycline|macrolide|sulfonamide|quinolone|vancomycin|methyltransferase.*rRNA|"
    r"\bbla[A-Z]|\btet[A-Z]\b|\berm[A-Z]\b|\bsul[0-9]\b|\baac\(|\baph\(|\bmph[A-Z]\b|"
    r"\bqnr|\bcat[AB]\b|\bdfr[A-Z]|\bvan[A-Z]\b|\bmex[A-Z]\b|\bacr[AB]\b", re.I)

KIND_ORDER = ["mobility", "resistance", "other", "hypothetical"]
KIND_LABEL = {"mobility": "mobility / MGE", "resistance": "resistance",
              "other": "other CDS", "hypothetical": "hypothetical"}


def classify(gene, product):
    t = f"{gene} {product}"
    if RESISTANCE.search(t):
        return "resistance"
    if MOBILITY.search(t):
        return "mobility"
    if re.search(r"hypothetical|unknown function|DUF", product, re.I) or not product.strip():
        return "hypothetical"
    return "other"


# ---------------------------------------------------------------- inputs

def find_prokka(d):
    """(gff, tsv) inside a PROKKA output directory."""
    gff = tsv = ""
    for f in sorted(os.listdir(d)):
        if f.endswith(".gff"):
            gff = os.path.join(d, f)
        elif f.endswith(".tsv"):
            tsv = os.path.join(d, f)
    return gff, tsv


def read_gff(path):
    """CDS rows of a PROKKA GFF as dicts, in the coordinates of the FASTA it annotated.

    PROKKA writes the annotated FASTA after a ##FASTA line; stop there so the sequence is not
    parsed as features."""
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] not in ("CDS", "tRNA", "rRNA", "tmRNA"):
                continue
            attr = {}
            for kv in p[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attr[k] = v
            rows.append({"record": p[0], "kind": p[2],
                         "start": int(p[3]) - 1, "end": int(p[4]), "strand": p[6],
                         "locus_tag": attr.get("locus_tag", attr.get("ID", "")),
                         "gene": attr.get("gene", ""),
                         "product": attr.get("product", "").replace("%2C", ",")})
    return rows


def read_paf(path):
    """Aligned blocks per (recipient record, donor record), as (r_st, r_en, q_st, q_en, strand)."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 12:
            continue
        don, q_st, q_en, strand, rec, r_st, r_en = p[0], int(p[2]), int(p[3]), p[4], p[5], int(p[7]), int(p[8])
        out.setdefault((rec, don), []).append((r_st, r_en, q_st, q_en, strand))
    return out


def read_bed(path):
    """local.bed features per record: (start, end, name)."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith("track"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 4:
            continue
        out.setdefault(p[0], []).append((int(p[1]), int(p[2]), p[3]))
    return out


def where(g, seg0, seg1):
    """A gene's place relative to the shared segment."""
    if g["end"] <= seg0:
        return "flank_left"
    if g["start"] >= seg1:
        return "flank_right"
    if g["start"] >= seg0 and g["end"] <= seg1:
        return "segment"
    return "crossing"


# ---------------------------------------------------------------- drawing

W, M = 1040, 14          # drawing width, margin
TRACK_H = 86             # height of one track (two gene rows + the line)
GAP = 54                 # space between the two tracks, where the ribbons go


def arrow(x0, x1, y, h, strand, fill, ring):
    """A gene as an arrow, pointed in its strand's direction, with a surface ring."""
    x0 = round(x0, 1)
    w = round(max(x1 - x0, 1.6), 1)
    tip = round(min(6.0, w / 2), 1)
    if strand == "-":
        pts = f"{x0 + w},{y} {x0 + tip},{y} {x0},{y + h / 2} {x0 + tip},{y + h} {x0 + w},{y + h}"
    else:
        pts = f"{x0},{y} {x0 + w - tip},{y} {x0 + w},{y + h / 2} {x0 + w - tip},{y + h} {x0},{y + h}"
    return (f'<polygon points="{pts}" fill="{fill}" stroke="{ring}" stroke-width="2" '
            f'stroke-linejoin="round" paint-order="stroke"/>')


def track(r, genes, bps, x, y, label):
    """One region: its line, segment band, breakpoints and gene arrows. y is the track's top."""
    g = []
    mid = y + TRACK_H / 2
    gh = 15
    s0, s1 = x(r["seg0"]), x(r["seg1"])
    g.append(f'<rect x="{s0:.1f}" y="{y}" width="{max(s1 - s0, 1):.1f}" height="{TRACK_H}" '
             f'fill="var(--acc)" opacity=".22"/>')
    g.append(f'<line x1="{x(0):.1f}" y1="{mid:.1f}" x2="{x(r["len"]):.1f}" y2="{mid:.1f}" '
             f'stroke="var(--mute)" stroke-width="2"/>')
    for b0, _b1, name in bps:
        g.append(f'<line x1="{x(b0):.1f}" y1="{y}" x2="{x(b0):.1f}" y2="{y + TRACK_H}" '
                 f'stroke="var(--ink)" stroke-width="1" opacity=".6"/>')
        side = name.split(":")[2] if name.count(":") >= 2 else ""
        st = name.split(":")[3] if name.count(":") >= 3 else ""
        g.append(f'<text x="{x(b0) + 3:.1f}" y="{y + 11}" class="tick">{html.escape(side + (" " + st if st else ""))}</text>')
    for gn in genes:
        row = 0 if gn["strand"] == "+" else 1
        gy = mid - gh - 4 if row == 0 else mid + 4
        g.append(arrow(x(gn["start"]), x(gn["end"]), gy, gh, gn["strand"],
                       f'var(--k-{gn["kind"]})', "var(--plane)"))
        nm = gn["gene"]
        if nm and x(gn["end"]) - x(gn["start"]) > 14:
            ty = gy - 4 if row == 0 else gy + gh + 11
            g.append(f'<text x="{(x(gn["start"]) + x(gn["end"])) / 2:.1f}" y="{ty:.1f}" '
                     f'class="gl">{html.escape(nm)}</text>')
    g.append(f'<text x="{M}" y="{y - 5}" class="tl">{html.escape(label)}</text>')
    return "".join(g)


def ribbons(hits, xr, xd, y0, y1):
    g = []
    for r_st, r_en, q_st, q_en, strand in hits:
        a, b = xr(r_st), xr(r_en)
        c, d = (xd(q_st), xd(q_en)) if strand == "+" else (xd(q_en), xd(q_st))
        g.append(f'<path d="M{a:.1f},{y0:.1f} L{b:.1f},{y0:.1f} L{d:.1f},{y1:.1f} L{c:.1f},{y1:.1f} Z" '
                 f'fill="var(--ink)" opacity=".10"/>')
    return "".join(g)


def ruler(x, y):
    """A scale bar: a round kb figure, drawn in the common scale."""
    kb = 1
    for cand in (1, 2, 5, 10, 20, 50):
        if x(cand * 1000) - x(0) <= 150:
            kb = cand
    x0 = x(0)
    x1 = x(kb * 1000)
    return (f'<line x1="{x0:.1f}" y1="{y}" x2="{x1:.1f}" y2="{y}" stroke="var(--mute)" stroke-width="2"/>'
            f'<text x="{x1 + 6:.1f}" y="{y + 4}" class="tick">{kb} kb</text>')


def cell(eid, rec, don, genes, bedf, paf):
    """One event: both tracks, the ribbons between them, and a line of counts."""
    tracks = [t for t in (rec, don) if t]
    A = max(t["seg0"] for t in tracks)
    span = A + max(t["len"] - t["seg0"] for t in tracks)
    k = (W - 2 * M) / max(span, 1)

    def mk(t):
        return lambda p: M + (A + p - t["seg0"]) * k
    y_rec, y_don = 26, 26 + TRACK_H + GAP
    H = y_don + TRACK_H + 34
    g = []
    if rec and don:
        hits = paf.get((rec["name"], don["name"]), [])
        g.append(ribbons(hits, mk(rec), mk(don), y_rec + TRACK_H, y_don))
    for t, y in ((rec, y_rec), (don, y_don)):
        if not t:
            continue
        lab = f'{t["role"]} \u00b7 {t["contig"]}:{t["region_start"] + 1}-{t["region_end"]}'
        g.append(track(t, genes.get(t["name"], []), bedf.get(t["name"], []), mk(t), y, lab))
    g.append(ruler(mk(tracks[0]), H - 14))
    svg = (f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="gene map of event {html.escape(eid)}">'
           + "".join(g) + "</svg>")
    counts = []
    for t in tracks:
        n = sum(1 for gn in genes.get(t["name"], []) if gn["place"] in ("segment", "crossing"))
        hot = [gn["gene"] or gn["locus_tag"] for gn in genes.get(t["name"], [])
               if gn["place"] in ("segment", "crossing") and gn["kind"] in ("mobility", "resistance")]
        counts.append(f'<b>{t["role"]}</b> {n} CDS in the segment'
                      + (", " + ", ".join(html.escape(h) for h in hot[:6]) if hot else ""))
    return (f'<section class="cell"><h2>{html.escape(eid)}</h2>'
            f'<div class="n">{" &middot; ".join(counts)}</div>{svg}</section>')


PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title><style>
:root{color-scheme:light dark;--bg:light-dark(#fff,#1a1a19);--ink:light-dark(#111,#ecece8);--mute:light-dark(#555,#a8a8a2);--plane:light-dark(#f1f1ee,#262624);--acc:#ffe600;
--k-mobility:light-dark(#6a4ce2,#9887ef);--k-resistance:light-dark(#ec4647,#eb6263);--k-other:light-dark(#257de0,#338ced);--k-hypothetical:light-dark(#b9b9b4,#56564f)}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 "Hanken Grotesk",system-ui,sans-serif}
.band{padding:clamp(22px,4vw,40px) max(5vw,16px)}.band>*{max-width:1100px;margin-inline:auto}
h1{font-size:clamp(26px,4vw,38px);margin:0 0 10px}p{max-width:70ch;margin:0 0 10px}
.mute{color:var(--mute);font-size:14px}
.cell{background:var(--plane);padding:14px 16px;margin:0 0 20px}
.cell h2{font-size:16px;margin:0 0 2px}svg{display:block;width:100%;height:auto}
.n{font-size:13px;color:var(--mute);margin:0 0 4px}.n b{color:var(--ink)}
text{font:11px "Hanken Grotesk",system-ui,sans-serif}
.tl{fill:var(--ink);font-size:12px;font-weight:600}.tick{fill:var(--mute)}
.gl{fill:var(--ink);text-anchor:middle;font-size:10px}
.key{display:flex;flex-wrap:wrap;gap:14px;align-items:center;font-size:13px;color:var(--mute);margin:10px 0 0}
.key i{display:inline-block;width:14px;height:10px;margin-right:6px;vertical-align:-1px}
</style></head><body>
<header class="band"><div><h1>__TITLE__</h1>
<p>Per event, the <b>recipient region above</b> and the <b>donor region below</b>, aligned at the start of the shared segment and drawn to one scale. The shaded band is the segment; the ruled lines are its breakpoints. Arrows are coding sequences, above the line forward and below it reverse.</p>
<p class="mute">__SUB__</p>
<div class="key">__KEY__</div>
</div></header>
<main class="band">__CELLS__</main></body></html>
"""


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--regions", default="regions", help="the directory event_regions.py wrote")
    p.add_argument("--prokka", default="", help="PROKKA output directory over regions.fa")
    p.add_argument("--gff", default="", help="PROKKA GFF (instead of --prokka)")
    p.add_argument("--events", action="append", default=[], help="event IDs, comma separated (repeat)")
    p.add_argument("--max", type=int, default=0, help="draw at most N events")
    p.add_argument("--out", default="", help="HTML page (default <regions>/genes.html)")
    a = p.parse_args(argv)

    rpath = os.path.join(a.regions, "regions.tsv")
    if not os.path.exists(rpath):
        sys.exit(f"{rpath} not found: run tools/event_regions.py first")
    gff = a.gff
    if not gff and a.prokka:
        gff, _ = find_prokka(a.prokka)
    if not gff:
        sys.exit("give --prokka <dir> or --gff <file>: the annotation of regions.fa")
    if not os.path.exists(gff):
        sys.exit(f"GFF not found: {gff}")
    out = a.out or os.path.join(a.regions, "genes.html")

    reg = pd.read_csv(rpath, sep="\t", dtype=str, keep_default_na=False)
    for c in ("region_start", "region_end", "region_len", "segment_start_local", "segment_end_local"):
        reg[c] = pd.to_numeric(reg[c], errors="coerce").fillna(0).astype(int)
    by_name = {}
    for r in reg.to_dict("records"):
        by_name[r["name"]] = {"name": r["name"], "role": r["role"], "contig": r["contig"],
                              "region_start": r["region_start"], "region_end": r["region_end"],
                              "len": r["region_len"], "seg0": r["segment_start_local"],
                              "seg1": r["segment_end_local"], "event_id": r["event_id"]}

    # the records PROKKA annotated are the region records, so its contig column is our name
    rows = read_gff(gff)
    unknown = sorted({r["record"] for r in rows} - set(by_name))
    if len(unknown) == len({r["record"] for r in rows}):
        sys.exit(f"none of the GFF's {len(unknown)} sequences are regions ({', '.join(unknown[:3])}...): "
                 "the PROKKA run must be over regions.fa, not the catalogue")
    genes, tsv_rows = {}, []
    for g in rows:
        r = by_name.get(g["record"])
        if not r:
            continue
        g["kind"] = classify(g["gene"], g["product"])
        g["place"] = where(g, r["seg0"], r["seg1"])
        genes.setdefault(g["record"], []).append(g)
        tsv_rows.append({"event_id": r["event_id"], "role": r["role"], "region": r["name"],
                         "contig": r["contig"], "locus_tag": g["locus_tag"],
                         "gene": g["gene"], "product": g["product"], "strand": g["strand"],
                         "start_local": g["start"], "end_local": g["end"],
                         "start_contig": r["region_start"] + g["start"],
                         "end_contig": r["region_start"] + g["end"],
                         "place": g["place"], "class": g["kind"]})
    for v in genes.values():
        v.sort(key=lambda g: g["start"])

    bedf = read_bed(os.path.join(a.regions, "local.bed"))
    bps = {k: [f for f in v if f[2].startswith("bp:")] for k, v in bedf.items()}
    paf = read_paf(os.path.join(a.regions, "pairs.paf"))

    want = {e for s in a.events for e in s.split(",") if e}
    order, seen = [], set()
    for r in reg.to_dict("records"):
        e = r["event_id"]
        if e not in seen and (not want or e in want):
            seen.add(e)
            order.append(e)
    if a.max:
        order = order[:a.max]
    if not order:
        sys.exit("no events to draw after --events")

    cells = []
    for eid in order:
        rec = by_name.get(f"{eid}.recipient")
        don = by_name.get(f"{eid}.donor")
        if not rec and not don:
            continue
        cells.append(cell(eid, rec, don, genes, bps, paf))

    kinds = pd.Series([r["class"] for r in tsv_rows]).value_counts().to_dict() if tsv_rows else {}
    key = "".join(f'<span><i style="background:var(--k-{k})"></i>{KIND_LABEL[k]} ({kinds.get(k, 0)})</span>'
                  for k in KIND_ORDER)
    n_seg = sum(1 for r in tsv_rows if r["place"] in ("segment", "crossing"))
    sub = (f'{len(tsv_rows):,} coding sequences over {len(genes)} regions, {n_seg:,} of them in or '
           f'across a shared segment. Grey ribbons are the aligned blocks from pairs.paf. '
           f'Classes come from PROKKA\u2019s product words, so read the product before trusting a colour; '
           f'genes.tsv beside this page has every row.')
    title = f"Genes over the event regions, {len(cells)} events"
    with open(out, "w") as f:
        f.write(PAGE.replace("__TITLE__", html.escape(title)).replace("__SUB__", sub)
                .replace("__KEY__", key).replace("__CELLS__", "".join(cells)))
    tsv_path = os.path.join(a.regions, "genes.tsv")
    cols = ["event_id", "role", "region", "contig", "locus_tag", "gene", "product", "class",
            "place", "strand", "start_local", "end_local", "start_contig", "end_contig"]
    pd.DataFrame(tsv_rows, columns=cols).to_csv(tsv_path, sep="\t", index=False)
    print(f"{out}: {len(cells)} events, {len(tsv_rows):,} CDS ({n_seg:,} in or across a segment)",
          file=sys.stderr)
    if unknown:
        print(f"  {len(unknown)} GFF sequences are not regions, skipped", file=sys.stderr)
    print(f"  {tsv_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
