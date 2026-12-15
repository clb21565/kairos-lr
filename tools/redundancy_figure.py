#!/usr/bin/env python3
"""A figure: a contig can only be detected if some of its sequence is its own.

Panel A  per contig, the share of `--read-len` windows holding no k-mer that is unique in the
         catalogue (tools/kmer_redundancy.py). A read from such a window cannot be placed on
         this contig rather than its copies, so it ties at MAPQ 0.
Panel B  (with --depth, from benchmarks/sbr_deep/mapq_depth.sh) the consequence in the same
         samples: mean depth with every read counted, against depth at the pipeline's MAPQ bar.

Writes a standalone SVG (and the same markup wrapped in HTML with --html, to look at it).

    python tools/redundancy_figure.py \\
        --redundancy benchmarks/sbr_deep/brown2024/mpha_kmer_redundancy.tsv \\
        --highlight 146_TBBIJ6883B_HS --highlight-label "predicted donor" \\
        --label-others "predicted recipients" --out figure.svg
"""
import argparse
import html
import math
import sys

import pandas as pd

INK, INK2 = "#191919", "#666666"            # primary / secondary text
GRID, BASE, SURF = "#e7e7e7", "#c2c2c2", "#ffffff"
ACCENT, MUTED = "#257de0", "#8f8f8f"        # validated categorical slot 1; gray clears 3:1 on white
ACCENT_LIGHT = "#9dc8f7"                    # same hue, step 200: "every read" in panel B
FONT = "system-ui, -apple-system, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif"
ROW, BAR, PAD = 23, 13, 4                   # row pitch, bar thickness, rounded data-end


def esc(s):
    return html.escape(str(s), quote=True)


def text(x, y, s, size=12, fill=INK2, anchor="start", weight=400):
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" font-size="{size}" '
            f'fill="{fill}" text-anchor="{anchor}" font-weight="{weight}">{esc(s)}</text>')


def bar(x, y, w, h, fill, r=PAD):
    """A bar with rounded data-end and square baseline end (grows to the right)."""
    w = max(w, 0.1)
    r = min(r, w)
    return (f'<path d="M{x:.1f},{y:.1f} h{w - r:.1f} a{r},{r} 0 0 1 {r},{r} '
            f'v{h - 2 * r:.1f} a{r},{r} 0 0 1 {-r},{r} H{x:.1f} z" fill="{fill}"/>')


def panel_bars(df, x0, y0, w, hi, col="frac_windows_no_unique_anchor"):
    """Ranked horizontal bars, 0-100%, emphasis on the highlighted contig."""
    out = [text(x0, y0 - 26, "A", 13, INK, weight=700),
           text(x0 + 16, y0 - 26, "Sequence that is not its own", 13, INK, weight=600),
           text(x0 + 16, y0 - 10, "share of 150 bp windows with no unique k-mer", 11.5, INK2)]
    for f in (0, .25, .5, .75, 1):
        x = x0 + f * w
        out.append(f'<line x1="{x:.1f}" y1="{y0:.1f}" x2="{x:.1f}" '
                   f'y2="{y0 + len(df) * ROW:.1f}" stroke="{GRID if f else BASE}" stroke-width="1"/>')
        out.append(text(x, y0 + len(df) * ROW + 15, f"{f:.0%}", 11, INK2, "middle"))
    for i, r in enumerate(df.itertuples()):
        y = y0 + i * ROW + (ROW - BAR) / 2
        on = r.contig == hi
        out.append(bar(x0, y, getattr(r, col) * w, BAR, ACCENT if on else MUTED))
        out.append(text(x0 - 8, y + BAR - 2.5, r.contig, 11, INK if on else INK2, "end",
                        600 if on else 400))
        if on or i in (0, len(df) - 1):     # label selectively: the axis carries the rest
            out.append(text(x0 + getattr(r, col) * w + 7, y + BAR - 2.5, f"{getattr(r, col):.0%}",
                            10.5, INK if on else INK2, "start", 600 if on else 400))
    return out


def panel_depth(df, x0, y0, w, hi, q):
    """Dumbbell per contig: mean depth with every read, against depth at MAPQ >= q."""
    hi_v = max(df["meandepth_q0"].max(), df[f"meandepth_q{q}"].max(), 1)
    hi_v = 1.0 if pd.isna(hi_v) else float(hi_v)
    out = [text(x0, y0 - 26, "B", 13, INK, weight=700),
           text(x0 + 16, y0 - 26, "What the pipeline is allowed to count", 13, INK, weight=600),
           text(x0 + 16, y0 - 10, f"mean depth, MAPQ ≥ {q} vs every read", 11.5, INK2)]
    step = nice_step(hi_v / 2)
    ticks = [t * step for t in range(int(hi_v // step) + 1)]
    hi_v = max(hi_v, ticks[-1])
    for t in ticks:
        x = x0 + (t / hi_v) * w
        out.append(f'<line x1="{x:.1f}" y1="{y0:.1f}" x2="{x:.1f}" '
                   f'y2="{y0 + len(df) * ROW:.1f}" stroke="{GRID if t else BASE}" stroke-width="1"/>')
        out.append(text(x, y0 + len(df) * ROW + 15, f"{t:,.0f}", 11, INK2, "middle"))
    for i, r in enumerate(df.itertuples()):
        y = y0 + i * ROW + ROW / 2
        if pd.isna(r.meandepth_q0) or pd.isna(getattr(r, f"meandepth_q{q}")):
            # no depth for this contig (dereplication merged it away): say so, draw nothing
            out.append(text(x0 + 4, y + 4, "not in the catalogue after dereplication", 10, INK2))
            continue
        a = x0 + (r.meandepth_q0 / hi_v) * w
        b = x0 + (getattr(r, f"meandepth_q{q}") / hi_v) * w
        out.append(f'<line x1="{a:.1f}" y1="{y:.1f}" x2="{b:.1f}" y2="{y:.1f}" '
                   f'stroke="{MUTED}" stroke-width="2" stroke-linecap="round"/>')
        for cx, fill in ((a, ACCENT_LIGHT), (b, ACCENT if r.contig == hi else MUTED)):
            out.append(f'<circle cx="{cx:.1f}" cy="{y:.1f}" r="4.5" fill="{fill}" '
                       f'stroke="{SURF}" stroke-width="2"/>')
    return out


def nice_step(x):
    """A round axis step (1, 2 or 5 times a power of ten) at or above x."""
    if x <= 0:
        return 1.0
    e = 10 ** math.floor(math.log10(x))
    return float(next(m * e for m in (1, 2, 5, 10) if x <= m * e))


def legend(x, y, items):
    out = []
    for lab, fill in items:
        out.append(f'<circle cx="{x + 5:.1f}" cy="{y - 4:.1f}" r="4.5" fill="{fill}" '
                   f'stroke="{SURF}" stroke-width="2"/>')
        out.append(text(x + 15, y, lab, 11.5, INK2))
        x += 17 + 7 * len(lab)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--redundancy", required=True, help="tools/kmer_redundancy.py --out-contigs")
    ap.add_argument("--depth", default="", help="benchmarks/sbr_deep/mapq_depth.sh output")
    ap.add_argument("--mapq", type=int, default=20, help="the MAPQ bar used in --depth")
    ap.add_argument("--highlight", default="", help="the contig to put in the accent colour")
    ap.add_argument("--highlight-label", default="highlighted")
    ap.add_argument("--label-others", default="the rest")
    ap.add_argument("--title", default="A contig is detected only where its sequence is its own")
    ap.add_argument("--subtitle", default="")
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--out", required=True, help="SVG path")
    ap.add_argument("--html", default="", help="also write this HTML wrapper, to look at it")
    a = ap.parse_args(argv)

    df = pd.read_csv(a.redundancy, sep="\t").sort_values("frac_windows_no_unique_anchor")
    dep = None
    if a.depth:
        d = pd.read_csv(a.depth, sep="\t")
        dep = (d.groupby("contig")[["meandepth_q0", f"meandepth_q{a.mapq}"]].mean().reset_index())
        dep = dep.set_index("contig").reindex(df["contig"]).reset_index()
        if dep[["meandepth_q0", f"meandepth_q{a.mapq}"]].isna().all().all():
            print("no depth rows match the contigs; drawing panel A only", file=sys.stderr)
            dep = None

    left, gap, bw = 170, 46, 300
    top, bottom = 108, 74
    sub = a.subtitle or f"{len(df)} catalogue contigs, canonical 31-mers, {a.read_len} bp windows"
    # wide enough for the panels, and for the title and subtitle set at 44 px margins
    width = max(left + bw + (gap + 30 + bw if dep is not None else 0) + 64,
                int(88 + max(len(a.title) * 8.3, len(sub) * 6.1)))
    height = top + len(df) * ROW + bottom
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
         f'viewBox="0 0 {width} {height}" role="img" '
         f'aria-label="{esc(a.title)}"><rect width="{width}" height="{height}" fill="{SURF}"/>',
         text(44, 36, a.title, 15.5, INK, weight=700)]
    s.append(text(44, 56, sub, 12, INK2))
    s += panel_bars(df, left, top, bw, a.highlight)
    if dep is not None:
        s += panel_depth(dep, left + bw + gap + 30, top, bw, a.highlight, a.mapq)
    items = [(a.highlight_label, ACCENT), (a.label_others, MUTED)]
    if dep is not None:
        items.append(("every read (MAPQ 0)", ACCENT_LIGHT))
    s += legend(left, height - 26, items)
    s.append("</svg>")
    svg = "\n".join(s)
    open(a.out, "w").write(svg + "\n")
    if a.html:
        open(a.html, "w").write(
            f'<!DOCTYPE html><meta charset="utf-8"><title>{esc(a.title)}</title>'
            f'<body style="margin:0;background:#f9f9f9">{svg}</body>\n')
    print(f"{a.out}: {width} x {height}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
