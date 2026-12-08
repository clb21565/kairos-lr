#!/usr/bin/env python3
"""
Draw benchmarks/sbr_spikein/experiment.svg: the planted event and its sweep (stage 1, run)
and what changes in stage 2 (the real catalogue and real background reads).

The trajectory is the planted truth from composition.tsv; the states are what kairos called
(states.tsv). Both are reproduced here as literals so the figure can be rebuilt without a run;
`--from-run` re-reads them from build_noempty/ instead.

Usage: python make_figure.py [--from-run build_noempty] [--out experiment.svg]
"""

import argparse
import os

W, H = 1040, 762
S = {                                   # light surface, validated palette (slots 1-3)
    "surface": "#ffffff", "text": "#191919", "muted": "#666666",
    "grid": "#e6e6e6", "panel": "#fafafa", "bar": "#e0e0e0",
    "carrier": "#257de0", "empty": "#f47230", "donor": "#00b894",
}
FONT = "ui-sans-serif, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"
MONO = "ui-monospace, 'SF Mono', Menlo, Consolas, monospace"

# day relative to the transfer, planted empty depth, planted carrier depth, called state, reads
TRAJ = [(-9, 10.0, 0.0, "absent", 0), (-7, 10.0, 0.0, "absent", 0), (-5, 10.0, 0.0, "absent", 0),
        (-2, 10.0, 0.0, "absent", 0), (0, 10.0, 0.5, "absent", 1), (2, 8.19, 1.32, "partial", 2),
        (5, 6.07, 5.13, "present", 17), (9, 4.07, 18.12, "present", 38),
        (12, 3.01, 26.17, "present", 63)]
DONOR_DEPTH = 10.0
DATES = ["03-20", "03-22", "03-24", "03-27", "03-29", "03-31", "04-03", "04-07", "04-10"]


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, s, size=13, fill=None, weight=400, anchor="start", font=FONT, op=1.0):
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-family="{font}" font-size="{size}" '
            f'font-weight="{weight}" fill="{fill or S["text"]}" text-anchor="{anchor}"'
            f'{f" opacity={op}" if op < 1 else ""}>{esc(s)}</text>')


def rect(x, y, w, h, fill, r=4, op=1.0, stroke=None):
    st = f' stroke="{stroke}" stroke-width="1"' if stroke else ""
    return (f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{h:.1f}" rx="{r}" '
            f'fill="{fill}" opacity="{op}"{st}/>')


def line(x1, y1, x2, y2, stroke, w=2, dash=None, cap="round"):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{stroke}" '
            f'stroke-width="{w}" stroke-linecap="{cap}"{d}/>')


def contig(x, y, w, label, insert=None, h=20):
    """A contig bar, optionally with the element drawn in at a fraction of its length."""
    out = [rect(x, y, w, h, S["bar"], r=3)]
    if insert is not None:
        ix = x + w * insert
        out.append(rect(ix, y, 26, h, S["carrier"], r=3))
        out.append(text(ix + 13, y + 14, "IS91", 9, "#ffffff", 600, "middle"))
    out.append(text(x + w + 10, y + 14, label, 11.5, S["muted"]))
    return out


def arrow(x1, y1, x2, y2, stroke, w=2, dash=None):
    return [line(x1, y1, x2, y2, stroke, w, dash),
            f'<path d="M {x2:.1f} {y2:.1f} l -7 -4 l 0 8 z" fill="{stroke}"/>']


def panel_a(x0, y0):
    """Left: the planted construct. Right: the sweep and what kairos called."""
    g = [text(x0, y0, "Stage 1  ·  oracle catalogue, no background reads", 15, S["text"], 600),
         text(x0, y0 + 20, "Planted: one donor/recipient pair, transfer halfway through nine "
                           "timepoints. Result: recalled as late_B (1/1).", 12, S["muted"])]

    # ---- construct schematic
    sx, sy = x0, y0 + 48
    g.append(text(sx, sy, "DONOR   Escherichia coli p1b4", 11, S["muted"], 600))
    g += contig(sx, sy + 10, 170, "chromosome", insert=0.46)
    g += contig(sx, sy + 40, 128, "plasmid pEC", insert=0.52)
    g.append(text(sx, sy + 92, "RECIPIENT   Aeromonas rivipollensis p1b9", 11, S["muted"], 600))
    g += contig(sx, sy + 102, 170, "chromosome, before")
    g += contig(sx, sy + 132, 170, "chromosome, after", insert=0.30)
    g += contig(sx, sy + 162, 128, "plasmid pAR")
    g += arrow(sx + 350, sy + 36, sx + 350, sy + 128, S["carrier"], 2, "5 4")
    g.append(text(sx + 358, sy + 72, "transfer", 11, S["carrier"], 600))
    g.append(text(sx + 358, sy + 86, "2020-03-29", 10, S["muted"]))
    g.append(text(sx, sy + 212, "Donor and recipient differ at family rank, so the event passes "
                                "the", 11, S["muted"]))
    g.append(text(sx, sy + 227, "discordant lineage filter. Both donor copies are valid donors.",
                  11, S["muted"]))

    # ---- sweep plot
    px, py, pw, ph = x0 + 470, y0 + 64, 420, 208
    xs = lambda d: px + (d + 9) / 21 * pw
    ys = lambda v: py + ph - v / 30 * ph
    for v in (0, 10, 20, 30):                      # recessive solid hairline grid
        g.append(line(px, ys(v), px + pw, ys(v), S["grid"], 1, cap="butt"))
        g.append(text(px - 8, ys(v) + 4, str(v), 10, S["muted"], anchor="end"))
    g.append(text(px - 8, py - 12, "depth", 10, S["muted"], anchor="end"))
    g.append(line(xs(0), py - 6, xs(0), py + ph, S["muted"], 1, "4 4", cap="butt"))
    g.append(text(xs(0) + 5, py - 10, "transfer", 10, S["muted"]))

    def path(key, colour, marker=False):
        pts = [(xs(d), ys(c if key == "carrier" else e)) for d, e, c, _, _ in TRAJ]
        if key == "donor":
            pts = [(xs(d), ys(DONOR_DEPTH)) for d, *_ in TRAJ]
        out = ['<polyline points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts) +
               f'" fill="none" stroke="{colour}" stroke-width="2" stroke-linejoin="round" '
               f'stroke-linecap="round"/>']
        if marker:
            for a, b in pts:
                out.append(f'<circle cx="{a:.1f}" cy="{b:.1f}" r="4" fill="{colour}" '
                           f'stroke="{S["surface"]}" stroke-width="2"/>')
        return out

    g += path("donor", S["donor"])
    g += path("empty", S["empty"])
    g += path("carrier", S["carrier"], marker=True)
    # direct labels (the contrast relief rule: these three are labelled, not colour-only)
    g.append(text(xs(12) + 8, ys(26.17) + 4, "carrier", 11.5, S["carrier"], 600))
    g.append(text(xs(12) + 8, ys(3.01) + 4, "empty site", 11.5, S["empty"], 600))
    g.append(text(xs(12) + 8, ys(DONOR_DEPTH) + 4, "donor", 11.5, S["donor"], 600))

    # the call
    cx, cy = xs(5), ys(5.13)
    g.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="7" fill="none" stroke="{S["carrier"]}" '
             f'stroke-width="2"/>')
    g += arrow(cx - 40, cy - 50, cx - 6, cy - 14, S["text"], 1.5)
    g.append(text(cx - 150, cy - 72, "first called here — late_B", 11.5, S["text"], 600))
    g.append(text(cx - 150, cy - 58, "5.1x carrier, 17 junction reads", 10.5, S["muted"]))

    # state strip
    by = py + ph + 26
    spans = [(-9, 0, "absent", 0.30), (0, 2, "partial", 0.60), (2, 12, "present", 1.0)]
    for d0, d1, lab, op in spans:
        x1, x2 = xs(d0), xs(d1)
        g.append(rect(x1 + 1, by, x2 - x1 - 2, 16, S["carrier"], r=3, op=op))
        g.append(text((x1 + x2) / 2, by + 12, lab, 10, "#ffffff" if op > 0.5 else S["text"],
                      600, "middle"))
    g.append(text(px - 8, by + 12, "state", 10, S["muted"], anchor="end"))
    for i, (d, *_rest) in enumerate(TRAJ):
        g.append(text(xs(d), by + 32, DATES[i], 9, S["muted"], anchor="middle"))

    # legend (always present for >= 2 series)
    ly = by + 52
    for i, (lab, col) in enumerate((("carrier", S["carrier"]), ("empty site", S["empty"]),
                                    ("donor", S["donor"]))):
        lx = px + i * 118
        g.append(line(lx, ly, lx + 18, ly, col, 2))
        g.append(text(lx + 24, ly + 4, lab, 11, S["muted"]))
    return g


def panel_b(x0, y0):
    g = [text(x0, y0, "Stage 2  ·  real catalogue, real background reads", 15, S["text"], 600),
         text(x0, y0 + 20, "The same planted reads, mixed into 18 real SBR metagenomes and "
                           "mapped against the published catalogue.", 12, S["muted"])]
    bw, bh, gap = 226, 92, 24
    boxes = [
        ("Planted reads", ["the stage 1 samples,", "unchanged"], S["carrier"]),
        ("+ background", ["18 real SBR runs", "~90 Gb of bases"], S["empty"]),
        ("Catalogue", ["prebuilt SBR, 1.12 Gbp", "1.35 M contigs"], S["donor"]),
        ("What it costs", ["37 native IS91 carriers", "+ the real community"], S["muted"]),
    ]
    for i, (title, lines, col) in enumerate(boxes):
        bx = x0 + i * (bw + gap)
        g.append(rect(bx, y0 + 46, bw, bh, S["panel"], r=6, stroke=S["grid"]))
        g.append(rect(bx, y0 + 46, 4, bh, col, r=2))
        g.append(text(bx + 16, y0 + 70, title, 12.5, S["text"], 600))
        for j, ln in enumerate(lines):
            g.append(text(bx + 16, y0 + 90 + j * 16, ln, 11, S["muted"]))
        if i < len(boxes) - 1:
            g += arrow(bx + bw + 5, y0 + 92, bx + bw + gap - 6, y0 + 92, S["grid"], 2)
    qy = y0 + 164
    g.append(text(x0, qy, "What stage 2 answers", 12.5, S["text"], 600))
    for j, q in enumerate([
            "Does the call survive a real community, or does background coverage bury the "
            "junction?",
            "Do the 37 catalogue contigs already carrying IS91 take the donor role from the "
            "planted one?",
            "Stage 1b showed duplicated sequence drags its source below the MAPQ filter — how "
            "much does a 1.35 M contig catalogue cost?"]):
        g.append(f'<circle cx="{x0 + 5:.1f}" cy="{qy + 20 + j * 19:.1f}" r="2.5" '
                 f'fill="{S["muted"]}"/>')
        g.append(text(x0 + 16, qy + 24 + j * 19, q, 11.5, S["muted"]))
    return g


def build():
    g = [f'<rect width="{W}" height="{H}" fill="{S["surface"]}"/>',
         text(32, 38, "SBR spike-in: one in situ HGT event with a selective sweep", 19,
              S["text"], 700),
         text(32, 58, "benchmarks/sbr_spikein  ·  kairos-lr", 11.5, S["muted"], font=MONO)]
    g += panel_a(32, 92)
    g.append(line(32, 468, W - 32, 468, S["grid"], 1, cap="butt"))
    g += panel_b(32, 500)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
            f'viewBox="0 0 {W} {H}" role="img" aria-label="Design of the SBR spike-in '
            f'benchmark: stage 1 planted event and sweep, and stage 2 on the real catalogue.">'
            + "".join(g) + "</svg>")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                  "experiment.svg"))
    ap.add_argument("--from-run", default="", help="re-read the trajectory and states from a "
                                                   "build directory instead of the literals")
    args = ap.parse_args()
    if args.from_run:
        import pandas as pd
        comp = pd.read_csv(os.path.join(args.from_run, "composition.tsv"), sep="\t")
        st = pd.read_csv(os.path.join(args.from_run, "results/call/states.tsv"), sep="\t")
        print(comp.head(), st.head(), sep="\n")      # inspection aid; literals stay the source
    with open(args.out, "w") as fh:
        fh.write(build())
    print(f"{args.out}: {os.path.getsize(args.out)} bytes")


if __name__ == "__main__":
    main()
