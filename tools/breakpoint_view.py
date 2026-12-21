#!/usr/bin/env python3
"""
kairos breakpoint-view | read recruitment around the breakpoints of chosen events, as one HTML page

For each event, both contigs are drawn (whole contig if short, else the shared segment +- --pad)
with, per sample:
  depth      primary reads, MAPQ >= --min-mapq (dark) and all MAPQ (light): where the light area
             stands above the dark one, reads were tied with another catalogue copy (MAPQ 0-ish)
  per breakpoint: span (reads across it with >= --overhang bp each side, MAPQ >= --junction-min-mapq),
             tied (the same at lower MAPQ), clipped (reads soft-clipped >= --min-clip bp within
             --clip-tol bp of it: their other part belongs elsewhere, e.g. an empty site or
             another junction), and the reads themselves within +- --zoom bp (up to --max-reads)
  empty      reads of the same sample supporting the contig WITHOUT the segment: one alignment
             jumping from the left breakpoint straight to the right one (deletion or SA split),
             or a pair with one mate each side and an insert the segment longer. They are the
             carrier's competitors, so they are counted per side, drawn in their own colour in
             the read view, and set beside the counted evidence from assess
             (<sample>.empty_site_counts.tsv, which also has empty_remap from the second pass).
             carrier = span / (span + empty) over the segment's breakpoints (a recomputation for the eye;
             states.tsv carrier_frac_empty is the call's own).
and the call for each observation from states.tsv (state, n_left/n_right, lambda, contig state),
lineages (--taxonomy) and ARG hits on the contigs (--card, diamond outfmt from diamond_annotate).

Typical use (from the run directory):
  python tools/breakpoint_view.py --events-file results/call_deep/insitu_events.partial.tsv \\
      --features results/detect/sbr_spikein.features --samples benchmarks/sbr_deep/samples.tsv \\
      --call-dir results/call_deep --taxonomy results/detect/sbr_spikein.assignRes2.tsv \\
      --card results/detect/sbr_spikein-card.tsv --out breakpoints.html
The page is self-contained (data embedded); open it in any browser.
"""

import argparse
import json
import os
import re
import sys

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--event-ids", default="", help="comma-separated event IDs")
    p.add_argument("--events-file", action="append", default=[],
                   help="TSV with an event_id column (e.g. insitu_events.tsv); repeatable")
    p.add_argument("--contigs", default="",
                   help="comma-separated contigs: adds every event that touches one of them")
    p.add_argument("--max-events", type=int, default=60)
    p.add_argument("--features", required=True, help="results/detect/<name>.features")
    p.add_argument("--samples", required=True, help="sample sheet (sample, timepoint, compartment)")
    p.add_argument("--assess-dir", default="results/assess")
    p.add_argument("--call-dir", default="", help="call dir with states.tsv and segments.tsv")
    p.add_argument("--taxonomy", default="", help="assignRes2.tsv (contig lineages)")
    p.add_argument("--card", default="", help="diamond_annotate output for CARD")
    p.add_argument("--pad", type=int, default=1500, help="bp shown beyond the shared segment")
    p.add_argument("--max-span", type=int, default=20000, help="contigs up to this long are shown whole")
    p.add_argument("--bins", type=int, default=400)
    p.add_argument("--zoom", type=int, default=250, help="bp each side of a breakpoint in the read view")
    p.add_argument("--max-reads", type=int, default=150, help="reads drawn per breakpoint and sample")
    p.add_argument("--max-depth-reads", type=int, default=3_000_000,
                   help="stop counting depth in a window after this many reads (marked capped)")
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--junction-min-mapq", type=int, default=1)
    p.add_argument("--overhang", type=int, default=25)
    p.add_argument("--min-clip", type=int, default=20)
    p.add_argument("--clip-tol", type=int, default=10)
    p.add_argument("--empty-tolerance", type=int, default=50,
                   help="how far (bp) an alignment break may be from a breakpoint to count as "
                        "empty-site evidence (count_features --empty-tolerance)")
    p.add_argument("--max-insert", type=int, default=1000,
                   help="largest ordinary insert size, for empty-site read pairs")
    p.add_argument("--out", required=True)
    return p.parse_args(argv)


def pick_events(args, ev):
    ids = [x for x in args.event_ids.split(",") if x]
    for f in args.events_file:
        t = pd.read_csv(f, sep="\t", usecols=["event_id"], dtype=str)
        ids += t["event_id"].tolist()
    if args.contigs:
        cs = set(args.contigs.split(","))
        ids += ev.loc[ev["contig_1"].isin(cs) | ev["contig_2"].isin(cs), "event_id"].tolist()
    ids = list(dict.fromkeys(ids))
    missing = [i for i in ids if i not in set(ev["event_id"])]
    if missing:
        print(f"not in events.tsv (skipped): {', '.join(missing[:10])}"
              f"{' ...' if len(missing) > 10 else ''}", file=sys.stderr)
    ids = [i for i in ids if i not in missing]
    if len(ids) > args.max_events:
        print(f"{len(ids)} events; drawing the first {args.max_events} (--max-events)", file=sys.stderr)
        ids = ids[:args.max_events]
    if not ids:
        sys.exit("no events selected")
    return ids


def ok(read):
    return not (read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail
                or read.is_supplementary)


def blocks(read, max_gap=10):
    out = []
    for s, e in read.get_blocks():
        if out and s - out[-1][1] <= max_gap:
            out[-1][1] = e
        else:
            out.append([s, e])
    return out


def clips(read):
    """(left soft clip, right soft clip) lengths."""
    c = read.cigartuples or []
    left = c[0][1] if c and c[0][0] == 4 else 0
    right = c[-1][1] if c and c[-1][0] == 4 else 0
    return left, right


REF_OPS = {0, 2, 3, 7, 8}            # M, D, N, =, X consume the reference
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def ref_len(cigar):
    return sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in "MDN=X")


def empty_support(bam, contig, s, e, args):
    """Template names supporting the contig WITHOUT [s, e): deletion jump, SA split, or a pair.

    The same evidence count_features.py counts (empty_split, empty_pairs), recomputed here so
    the reads can be drawn; empty_remap needs the second pass and comes from assess instead."""
    tol, ov = args.empty_tolerance, args.overhang
    split, pairs = set(), set()
    for r in bam.fetch(contig, max(0, s - tol - 1), s + tol):
        if r.is_unmapped or r.is_secondary or r.is_duplicate or r.is_qcfail:
            continue
        if r.mapping_quality < args.junction_min_mapq:
            continue
        ref = r.reference_start
        for op, length in (r.cigartuples or []):
            if op in (2, 3) and abs(ref - s) <= tol and abs(ref + length - e) <= tol:
                if r.reference_start <= ref - ov and r.reference_end >= ref + length + ov:
                    split.add(r.query_name)
            if op in REF_OPS:
                ref += length
        if (abs(r.reference_end - s) <= tol and r.reference_start <= s - ov and r.has_tag("SA")):
            strand = "-" if r.is_reverse else "+"
            for sa in str(r.get_tag("SA")).rstrip(";").split(";"):
                f = sa.split(",")
                if len(f) < 5:
                    continue
                if (f[0] == contig and f[2] == strand and int(f[4]) >= args.junction_min_mapq
                        and abs(int(f[1]) - 1 - e) <= tol and ref_len(f[3]) >= ov):
                    split.add(r.query_name)
        if (r.is_paired and not r.mate_is_unmapped and not r.is_reverse and r.mate_is_reverse
                and not r.is_supplementary and r.next_reference_id == r.reference_id
                and r.reference_end <= s + tol and r.next_reference_start >= e - tol
                and 0 < r.template_length - (e - s) <= args.max_insert):
            pairs.add(r.query_name)
    return {"split": split, "pairs": pairs, "names": split | pairs}


def read_empty_counts(assess_dir, sample, es_ids):
    """The empty-site counts assess wrote for this sample (includes empty_remap)."""
    p = os.path.join(assess_dir, sample, f"{sample}.empty_site_counts.tsv")
    if not es_ids or not os.path.exists(p):
        return {}
    t = pd.read_csv(p, sep="\t", dtype={"es_id": str})
    t = t[t["es_id"].isin(es_ids)]
    return {r.es_id: {"empty_split": int(r.empty_split), "empty_pairs": int(r.empty_pairs),
                      "empty_remap": int(r.empty_remap), "empty": int(r.empty)}
            for r in t.itertuples()}


def depth_track(bam, contig, start, end, nbins, args):
    """Binned mean depth, MAPQ >= min_mapq and all MAPQ (primary reads)."""
    L = end - start
    hi = np.zeros(L + 1, np.int64)
    lo = np.zeros(L + 1, np.int64)
    n = 0
    capped = False
    for r in bam.fetch(contig, start, end):
        if not ok(r):
            continue
        n += 1
        if n > args.max_depth_reads:
            capped = True
            break
        for s, e in r.get_blocks():
            s, e = max(s, start) - start, min(e, end) - start
            if e <= s:
                continue
            lo[s] += 1
            lo[e] -= 1
            if r.mapping_quality >= args.min_mapq:
                hi[s] += 1
                hi[e] -= 1
    hi, lo = np.cumsum(hi)[:L], np.cumsum(lo)[:L]
    edges = np.linspace(0, L, min(nbins, L) + 1).astype(int)
    f = lambda a: [round(float(a[edges[i]:edges[i + 1]].mean()), 2) if edges[i + 1] > edges[i] else 0
                   for i in range(len(edges) - 1)]
    return {"x0": start, "x1": end, "hi": f(hi), "all": f(lo), "capped": capped}


def breakpoint_reads(bam, contig, pos, args, empty_names=frozenset()):
    span = tied = clipped = empty = 0
    reads = []
    z0, z1 = max(0, pos - args.zoom), pos + args.zoom
    for r in bam.fetch(contig, z0, z1):
        if not ok(r):
            continue
        bl = blocks(r)
        sp = any(s <= pos - args.overhang and e >= pos + args.overhang for s, e in bl)
        if sp:
            if r.mapping_quality >= args.junction_min_mapq:
                span += 1
            else:
                tied += 1
        lc, rc = clips(r)
        clip_here = ((lc >= args.min_clip and abs(r.reference_start - pos) <= args.clip_tol) or
                     (rc >= args.min_clip and abs(r.reference_end - pos) <= args.clip_tol))
        clipped += clip_here
        is_empty = r.query_name in empty_names
        empty += is_empty
        if len(reads) < args.max_reads:
            reads.append([r.reference_start, r.reference_end, r.mapping_quality, lc, rc,
                          int(sp), int(clip_here), int(is_empty)])
    return {"span": span, "tied": tied, "clipped": clipped, "empty": empty, "reads": reads,
            "z0": z0, "z1": z1}


def carrier_fraction(track):
    """span / (span + empty) over the segment's breakpoints, or None where there is neither.

    The counted empty evidence from assess (which includes empty_remap) is used when it is
    there, since that is what the call itself saw; otherwise the reads found here. This is a
    recomputation for the eye and is close to, not identical with, the call's own
    carrier_frac_empty in states.tsv: that one counts the junction reads detect_state used
    (bridging pairs included), this one only the reads this view drew."""
    empty = track["empty"]["counted"].get("empty", track["empty"]["n"])
    span = sum(c["span"] for c in track["bps"].values())
    total = span + empty
    return round(span / total, 3) if total else None


def read_states(call_dir, segs):
    if not call_dir:
        return {}
    keep = ["segment_id", "timepoint", "compartment", "state", "n", "n_left", "n_right",
            "boundaries", "n_breakpoints", "lam", "contig_state", "contig_depth", "contig_breadth",
            "contig_window_pass", "n_window", "empty", "samples"]
    out = []
    path = os.path.join(call_dir, "states.tsv")
    for c in pd.read_csv(path, sep="\t", chunksize=2_000_000, dtype=str, keep_default_na=False):
        out.append(c.loc[c["segment_id"].isin(segs), [k for k in keep if k in c.columns]])
    st = pd.concat(out) if out else pd.DataFrame()
    return {s: g.drop(columns="segment_id").to_dict("records") for s, g in st.groupby("segment_id")}


def read_card(path, contigs):
    if not path:
        return {}
    out = {}
    with open(path) as fh:
        for line in fh:
            q, s, pid = line.rstrip("\n").split("\t")[:3]
            orf = q.split()[0]
            contig = orf.rsplit("_", 1)[0]
            if contig in contigs:
                gene = s.split("|")[-1].split()[0] if "|" in s else s.split()[0]
                out.setdefault(contig, []).append(f"{gene} ({float(pid):.0f}%)")
    return out


def read_lineage(path, contigs):
    if not path:
        return {}
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in contigs:
                out[f[0]] = f[-1]
    return out


def main(argv=None):
    args = parse_args(argv)
    fd = args.features
    ev = pd.read_csv(os.path.join(fd, "events.tsv"), sep="\t", dtype=str, keep_default_na=False)
    bps = pd.read_csv(os.path.join(fd, "breakpoints.tsv"), sep="\t", dtype=str,
                      keep_default_na=False).set_index("bp_id")
    ids = pick_events(args, ev)
    ev = ev.set_index("event_id").loc[ids]

    samples = pd.read_csv(args.samples, sep="\t", dtype=str, keep_default_na=False)
    samples = samples.sort_values(["timepoint", "compartment", "sample"])
    bams = {}
    for s in samples["sample"]:
        p = os.path.join(args.assess_dir, s, f"{s}.bam")
        if os.path.exists(p):
            bams[s] = pysam.AlignmentFile(p)
        else:
            print(f"no BAM for {s}: {p}", file=sys.stderr)

    contigs = set(ev["contig_1"]) | set(ev["contig_2"])
    lineage = read_lineage(args.taxonomy, contigs)
    card = read_card(args.card, contigs)

    es_ids = {x for c in ("empty_site_1", "empty_site_2") if c in ev.columns for x in ev[c] if x}
    empty_counts = {s: read_empty_counts(args.assess_dir, s, es_ids) for s in bams}

    seg_of = {}     # (event_id, contig) -> segment_id (segment coords may be snapped, so not by position)
    if args.call_dir:
        sg = pd.read_csv(os.path.join(args.call_dir, "segments.tsv"), sep="\t", dtype=str,
                         keep_default_na=False)
        sg = sg[sg["contig"].isin(contigs)]
        for r in sg.itertuples():
            for x in r.events.split(";"):
                if x in ev.index:
                    seg_of[(x, r.contig)] = r.segment_id
    states = read_states(args.call_dir, set(seg_of.values()))

    any_bam = next(iter(bams.values()), None)
    clen = {}
    if any_bam is not None:
        clen = dict(zip(any_bam.references, any_bam.lengths))

    events = []
    for n, (eid, e) in enumerate(ev.iterrows(), 1):
        print(f"[{n}/{len(ev)}] {eid}", file=sys.stderr)
        sides = []
        for i in ("1", "2"):
            contig = e[f"contig_{i}"]
            s0, s1 = int(e[f"shared_start_{i}"]), int(e[f"shared_end_{i}"])
            L = clen.get(contig, s1)
            if L <= args.max_span:
                w0, w1 = 0, L
            else:
                w0, w1 = max(0, s0 - args.pad), min(L, s1 + args.pad)
            bplist = []
            for k in ("bp_left", "bp_right"):
                b = e[f"{k}_{i}"]
                if b and b in bps.index:
                    bplist.append({"id": b, "pos": int(bps.loc[b, "pos"]), "side": bps.loc[b, "side"]})
            seg = seg_of.get((eid, contig), "")
            es_id = e.get(f"empty_site_{i}", "")
            # empty-site evidence needs both breakpoints: a contig-end region has no empty site
            has_empty = len(bplist) == 2
            tracks = []
            for s in samples.itertuples():
                if s.sample not in bams:
                    continue
                bam = bams[s.sample]
                emp = (empty_support(bam, contig, s0, s1, args) if has_empty
                       else {"split": set(), "pairs": set(), "names": set()})
                tr = {"sample": s.sample, "timepoint": s.timepoint, "compartment": s.compartment,
                      "depth": depth_track(bam, contig, w0, w1, args.bins, args),
                      "empty": {"split": len(emp["split"]), "pairs": len(emp["pairs"]),
                                "n": len(emp["names"]),
                                "counted": empty_counts.get(s.sample, {}).get(es_id, {})},
                      "bps": {b["id"]: breakpoint_reads(bam, contig, b["pos"], args, emp["names"])
                              for b in bplist}}
                tr["carrier_frac"] = carrier_fraction(tr)
                tracks.append(tr)
            sides.append({"contig": contig, "length": L, "shared": [s0, s1], "window": [w0, w1],
                          "segment": seg, "empty_site": es_id, "breakpoints": bplist,
                          "lineage": lineage.get(contig, ""),
                          "args": card.get(contig, []), "states": states.get(seg, []),
                          "tracks": tracks})
        events.append({"event_id": eid, "identity": e.get("identity", ""), "refined": e.get("refined", ""),
                       "strand": e.get("strand", ""), "shared_len": e.get("shared_len", ""),
                       "sides": sides})

    meta = {k: getattr(args, k) for k in ("min_mapq", "junction_min_mapq", "overhang", "min_clip",
                                          "clip_tol", "zoom", "max_reads")}
    html = PAGE.replace("/*DATA*/null", json.dumps({"meta": meta, "events": events},
                                                   separators=(",", ":")))
    with open(args.out, "w") as fh:
        fh.write(html)
    print(f"wrote {args.out} ({len(events)} events, {os.path.getsize(args.out) / 1e6:.1f} MB)",
          file=sys.stderr)


PAGE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>kairos breakpoint view</title>
<style>
:root{--fg:#1d2433;--muted:#6b7280;--line:#d6dae1;--bg:#fff;--panel:#f6f7f9;--hi:#2f5d9e;--all:#b9c8e0;
--seg:#e9a23b;--span:#1f8a5b;--tied:#9aa3b2;--clip:#c2412d;--read:#7b8aa3;--empty:#8257c9}
@media (prefers-color-scheme:dark){:root{--fg:#e6e8ec;--muted:#9aa3b2;--line:#353b47;--bg:#15181e;
--panel:#1d2129;--hi:#7aa7e8;--all:#3a4a66;--seg:#e0a040;--span:#4cc38a;--tied:#6b7280;--clip:#f06b55;--read:#5c6b85;--empty:#a98ae0}}
body{margin:0;font:13px/1.45 system-ui,sans-serif;color:var(--fg);background:var(--bg)}
header{padding:12px 18px;border-bottom:1px solid var(--line);display:flex;gap:12px;align-items:center;flex-wrap:wrap}
h1{font-size:15px;margin:0 12px 0 0}
select,input{font:inherit;padding:3px 6px;border:1px solid var(--line);background:var(--bg);color:var(--fg);border-radius:4px}
main{padding:12px 18px}
.side{margin:10px 0 22px;padding:10px 12px;background:var(--panel);border-radius:6px}
.side h2{font-size:13px;margin:0 0 4px}
.meta{color:var(--muted);font-size:12px;margin-bottom:6px}
table{border-collapse:collapse;font-size:12px;margin:6px 0}
td,th{padding:2px 8px;border-bottom:1px solid var(--line);text-align:right;font-variant-numeric:tabular-nums}
th{color:var(--muted);font-weight:500}
td:first-child,th:first-child{text-align:left}
.st-present{color:var(--span);font-weight:600}.st-partial{color:var(--seg);font-weight:600}
.st-absent{color:var(--clip)}.st-undetermined{color:var(--muted)}
svg{display:block}
.legend span{display:inline-flex;align-items:center;gap:4px;margin-right:12px;color:var(--muted)}
.legend i{display:inline-block;width:14px;height:8px;border-radius:2px}
.note{color:var(--muted);font-size:12px;max-width:900px}
</style></head><body>
<header><h1>kairos breakpoint view</h1>
<label>event <select id="ev"></select></label>
<label><input type="checkbox" id="logy"> log depth</label>
<span class="legend"><span><i style="background:var(--hi)"></i>depth MAPQ ≥ <b id="mq"></b></span>
<span><i style="background:var(--all)"></i>all MAPQ (tied above dark)</span>
<span><i style="background:var(--seg)"></i>shared segment</span>
<span><i style="background:var(--span)"></i>spanning read</span>
<span><i style="background:var(--clip)"></i>clipped at breakpoint</span>
<span><i style="background:var(--empty)"></i>empty-site read (no segment)</span>
<span><i style="background:var(--read)"></i>other read</span></span>
</header>
<main id="m"></main>
<script>
const D=/*DATA*/null;
const $=s=>document.querySelector(s), css=v=>getComputedStyle(document.documentElement).getPropertyValue(v).trim();
$('#mq').textContent=D.meta.min_mapq;
const sel=$('#ev');
D.events.forEach((e,i)=>{const o=document.createElement('option');o.value=i;
 const st=e.sides.map(s=>{const p=s.states.filter(x=>x.state==='present').length,q=s.states.filter(x=>x.state==='partial').length;return `${p}P/${q}p`}).join(' · ');
 o.textContent=`${e.event_id}  (${st})`;sel.appendChild(o)});
sel.onchange=draw;$('#logy').onchange=draw;
const NS='http://www.w3.org/2000/svg';
function el(t,a,p){const n=document.createElementNS(NS,t);for(const k in a)n.setAttribute(k,a[k]);if(p)p.appendChild(n);return n}
function esc(s){return String(s).replace(/[&<>]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;'}[c]))}
function draw(){
 const e=D.events[+sel.value||0], m=$('#m'); m.innerHTML='';
 const h=document.createElement('div');h.className='note';
 h.innerHTML=`<b>${esc(e.event_id)}</b> · shared ${esc(e.shared_len)} bp · identity ${esc(e.identity)} · refined ${esc(e.refined)} · strand ${esc(e.strand)}`;
 m.appendChild(h);
 e.sides.forEach(s=>m.appendChild(side(s)));
}
function side(s){
 const d=document.createElement('div');d.className='side';
 d.innerHTML=`<h2>${esc(s.contig)} <span class="meta">${s.length.toLocaleString()} bp · segment ${esc(s.segment||'–')} · shared ${s.shared[0]}–${s.shared[1]}</span></h2>
 <div class="meta">${esc(s.lineage||'unclassified')}${s.args.length?' · ARGs: '+esc(s.args.join(', ')):''}</div>`;
 if(s.states.length){
  const cols=['timepoint','compartment','state','n_left','n_right','boundaries','n_breakpoints','lam','contig_state','contig_depth','contig_breadth','contig_window_pass','empty'].filter(c=>c in s.states[0]);
  let t='<table><tr>'+cols.map(c=>`<th>${c}</th>`).join('')+'</tr>';
  s.states.forEach(r=>{t+='<tr>'+cols.map(c=>{let v=r[c];if(['lam','contig_depth','contig_breadth'].includes(c)&&v!=='')v=(+v).toFixed(2);
   return `<td class="${c==='state'?'st-'+v:''}">${esc(v)}</td>`}).join('')+'</tr>'});
  d.insertAdjacentHTML('beforeend',t+'</table>');
 }
 if(s.empty_site){
  let t=`<div class="meta" style="margin-top:6px">Carrier vs empty site (${esc(s.empty_site)}): spanning reads carry the segment, empty reads skip it. <i>counted</i> is what assess counted (includes the second-pass remap); <i>found here</i> is recomputed from the BAM without it.</div>`;
  t+='<table><tr><th>timepoint</th><th>compartment</th><th>sample</th><th>span (both bp)</th><th>empty counted</th><th>split</th><th>pairs</th><th>remap</th><th>empty found here</th><th>carrier (view)</th></tr>';
  s.tracks.forEach(t2=>{const c=t2.empty.counted||{}, sp=Object.values(t2.bps).reduce((a,x)=>a+x.span,0);
   const g=v=>v===undefined?'–':v;
   t+=`<tr><td>${esc(t2.timepoint)}</td><td>${esc(t2.compartment)}</td><td>${esc(t2.sample)}</td><td>${sp}</td>`
    +`<td>${g(c.empty)}</td><td>${g(c.empty_split)}</td><td>${g(c.empty_pairs)}</td><td>${g(c.empty_remap)}</td>`
    +`<td>${t2.empty.n}</td><td>${t2.carrier_frac===null?'–':t2.carrier_frac}</td></tr>`});
  d.insertAdjacentHTML('beforeend',t+'</table>');
 }
 const W=Math.min(1100,window.innerWidth-80), lab=190, pw=W-lab, rowH=46, gap=8;
 const n=s.tracks.length, H=24+n*(rowH+gap);
 const svg=el('svg',{width:W,height:H});
 const [w0,w1]=s.window, X=x=>lab+(x-w0)/(w1-w0)*pw;
 el('rect',{x:X(Math.max(w0,s.shared[0])),y:4,width:Math.max(1,X(Math.min(w1,s.shared[1]))-X(Math.max(w0,s.shared[0]))),height:10,fill:css('--seg'),rx:2},svg);
 el('line',{x1:lab,x2:W,y1:9,y2:9,stroke:css('--line')},svg);
 const tx=el('text',{x:lab-6,y:13,'text-anchor':'end','font-size':11,fill:css('--muted')},svg);tx.textContent=`${w0.toLocaleString()}–${w1.toLocaleString()}`;
 const logy=$('#logy').checked, f=v=>logy?Math.log10(1+v):v;
 s.tracks.forEach((t,i)=>{
  const y0=24+i*(rowH+gap), dp=t.depth, nb=dp.all.length, mx=Math.max(1e-9,...dp.all.map(f)), bw=pw/nb;
  const l=el('text',{x:0,y:y0+14,'font-size':11,fill:css('--fg')},svg);l.textContent=`${t.timepoint} ${t.compartment}`;
  const l2=el('text',{x:0,y:y0+28,'font-size':10,fill:css('--muted')},svg);l2.textContent=t.sample.length>28?t.sample.slice(0,27)+'…':t.sample;
  const cf=t.carrier_frac===null?'':` · carrier ${t.carrier_frac}`;
  const l3=el('text',{x:0,y:y0+41,'font-size':10,fill:css('--muted')},svg);l3.textContent=`max ${Math.max(...dp.all).toFixed(1)}x${dp.capped?' (capped)':''}${cf}`;
  dp.all.forEach((v,k)=>{const hh=f(v)/mx*rowH;if(hh>0)el('rect',{x:lab+k*bw,y:y0+rowH-hh,width:bw+.3,height:hh,fill:css('--all')},svg)});
  dp.hi.forEach((v,k)=>{const hh=f(v)/mx*rowH;if(hh>0)el('rect',{x:lab+k*bw,y:y0+rowH-hh,width:bw+.3,height:hh,fill:css('--hi')},svg)});
  el('line',{x1:lab,x2:W,y1:y0+rowH,y2:y0+rowH,stroke:css('--line')},svg);
  s.breakpoints.forEach(b=>{const x=X(b.pos), c=t.bps[b.id];
   el('line',{x1:x,x2:x,y1:y0,y2:y0+rowH,stroke:css('--clip'),'stroke-dasharray':'3 2'},svg);
   const tt=el('text',{x:x+(b.side==='L'?-4:4),y:y0+10,'font-size':10,'text-anchor':b.side==='L'?'end':'start',fill:css('--fg')},svg);
   tt.textContent=`span ${c.span} · tied ${c.tied} · clip ${c.clipped}${c.empty?' · empty '+c.empty:''}`;});
 });
 d.appendChild(svg);
 if(s.breakpoints.length){
  const z=document.createElement('div');z.className='meta';z.style.marginTop='8px';
  z.textContent=`Reads within ±${D.meta.zoom} bp of each breakpoint (up to ${D.meta.max_reads} per sample; thin = MAPQ < ${D.meta.junction_min_mapq}, end ticks = soft clips). Per sample: span/tied/clipped/empty.`;
  d.appendChild(z);
  const wrap=document.createElement('div');wrap.style.display='flex';wrap.style.gap='14px';wrap.style.flexWrap='wrap';
  s.breakpoints.forEach(b=>wrap.appendChild(zoom(s,b)));
  d.appendChild(wrap);
 }
 return d;
}
function zoom(s,b){
 const W=520, lab=120, pw=W-lab, lane=3, box=document.createElement('div');
 let y=16; const parts=[];
 s.tracks.forEach(t=>{const c=t.bps[b.id], lanes=[];
  const rows=c.reads.slice().sort((a,b)=>a[0]-b[0]).map(r=>{let k=lanes.findIndex(e=>e<r[0]-2);if(k<0){k=lanes.length;lanes.push(0)}lanes[k]=r[1];return [k,r]});
  parts.push({t,c,rows,y,h:Math.max(10,Math.min(lanes.length,40)*lane)});y+=Math.max(10,Math.min(lanes.length,40)*lane)+14});
 const svg=el('svg',{width:W,height:y});
 const tt=el('text',{x:0,y:11,'font-size':11,fill:css('--fg')},svg);tt.textContent=`${b.id} (${b.side}) at ${b.pos.toLocaleString()}`;
 parts.forEach(p=>{const {c,t}=p, X=x=>lab+(x-c.z0)/(c.z1-c.z0)*pw;
  const l=el('text',{x:0,y:p.y+9,'font-size':10,fill:css('--muted')},svg);l.textContent=`${t.timepoint} ${t.compartment} (${c.span}/${c.tied}/${c.clipped}/${c.empty||0})`;
  const sx0=Math.max(c.z0,s.shared[0]), sx1=Math.min(c.z1,s.shared[1]);
  if(sx1>sx0)el('rect',{x:X(sx0),y:p.y,width:X(sx1)-X(sx0),height:p.h,fill:css('--seg'),opacity:.13},svg);
  el('line',{x1:X(b.pos),x2:X(b.pos),y1:p.y-2,y2:p.y+p.h+2,stroke:css('--clip'),'stroke-dasharray':'3 2'},svg);
  p.rows.forEach(([k,r])=>{if(k>=40)return;const yy=p.y+k*lane+1,
   col=r[7]?css('--empty'):r[5]?css('--span'):r[6]?css('--clip'):css('--read');
   el('line',{x1:X(Math.max(c.z0,r[0])),x2:X(Math.min(c.z1,r[1])),y1:yy,y2:yy,stroke:col,'stroke-width':r[2]<D.meta.junction_min_mapq?0.8:2},svg);
   if(r[3]>=D.meta.min_clip&&r[0]>=c.z0)el('line',{x1:X(r[0]),x2:X(r[0]),y1:yy-1.5,y2:yy+1.5,stroke:css('--clip'),'stroke-width':1.5},svg);
   if(r[4]>=D.meta.min_clip&&r[1]<=c.z1)el('line',{x1:X(r[1]),x2:X(r[1]),y1:yy-1.5,y2:yy+1.5,stroke:css('--clip'),'stroke-width':1.5},svg);});
 });
 box.appendChild(svg);return box;
}
draw();
</script></body></html>
"""

if __name__ == "__main__":
    main()
