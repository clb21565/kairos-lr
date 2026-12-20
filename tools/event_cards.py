#!/usr/bin/env python3
"""
One card per in situ event, to judge by eye whether the call is plausible.

A tier A call says: this segment is in the sludge contig, and in the influent the same contig was
there with reads that should have crossed its junctions and did not. Whether that is believable
rests on things a table of calls does not show -- how much depth stood behind the absent call,
whether the host was seen without the element at all, whether the junction belongs to one contig
or to many, and how deep the two lineages differ. Each card draws the recipient and donor
segments and puts those numbers beside them, per sample.

For every event it writes:
  * the segment drawn on its contig, with the breakpoints and the empty site
  * per sample and side: state, junction reads n against lambda (what the flank predicted),
    p_miss, empty-site reads, contig depth and breadth, and how many window reads were ties
  * the lineage pair and discordant rank, the resolved host taxon, junction class status
  * a checklist: what supports the call and what weakens it (never a verdict)

Events are ordered by how few weaknesses they carry, so the ones worth reading first come first.

The checklist flags, per event:
  shared junction       the recipient junction is carried by other contigs: the host is a group
  no empty-site reads   nothing was seen of the host without the element; absence rests on the
                        junction count alone
  shallow discordance   the lineages differ only at species or genus, which strain variation and
                        misbinning also produce
  capped end            a segment end sat on the alignment window edge, so its junction is not
                        where the element really stops
  unrefined             the region pair could not be aligned; the ends are ORF ends
  thin host             the recipient contig's depth in the prior sample is low, so the absent
                        call had little to work with
  ties dominate         most window reads at the recipient junction are MAPQ 0 in the prior
                        sample: the aligner could not place them

Usage, from the run directory:
  python tools/event_cards.py --call-dir results/call_aalborg_w \\
      --features results/detect/aalborg_w.features --prior INF \\
      --out event_cards.html --json event_cards.json
  (defaults: tier A only; --tier any, --direction any, --events ID[,ID...], --max N for others)

--out writes one self-contained HTML file: open it, nothing else needed. --json writes the same
data compactly, to paste or to draw elsewhere. The catalogue .fai, if found, sets contig lengths
so the drawings are to scale.
"""

import argparse
import html
import json
import os
import sys

import pandas as pd

OBS_COLS = ["group", "timepoint", "compartment", "samples", "sample"]
# per-sample numbers worth seeing next to a call
STATE_NUM = ["n", "n_left", "n_right", "n_breakpoints", "boundaries", "lam", "p_miss", "empty",
             "flank_depth", "contig_depth", "contig_breadth", "n_span", "n_window",
             "n_window_tied", "junction_loci", "carrier_frac_depth", "carrier_frac_empty"]
SHALLOW = {"s", "g"}
THIN = 5.0            # contig depth below this in the prior observation is too little to look hard


def num(x, default=None):
    v = pd.to_numeric(pd.Series([x]), errors="coerce").iloc[0]
    return default if pd.isna(v) else float(v)


def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, **kw)


def pick_events(ev, a):
    if a.events:
        want = {e for s in a.events for e in s.split(",") if e}
        ev = ev[ev["event_id"].isin(want)]
    if a.tier != "any" and "tier" in ev.columns:
        ev = ev[ev["tier"] == a.tier]
    if a.direction != "any" and "direction" in ev.columns:
        ev = ev[ev["direction"] == a.direction]
    return ev.head(a.max) if a.max else ev


def states_for(path, segments, chunk):
    """states.tsv rows for the wanted segments, as {segment_id: [row dicts]}."""
    out, obs = {}, None
    for c in pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, chunksize=chunk):
        if obs is None:
            obs = [k for k in OBS_COLS if k in c.columns]
        c = c[c["segment_id"].isin(segments)]
        for r in c.to_dict("records"):
            out.setdefault(r["segment_id"], []).append(r)
    return out, obs or []


def fai_lengths(path):
    if not path or not os.path.exists(path):
        return {}
    with open(path) as f:
        return {l.split("\t")[0]: int(l.split("\t")[1]) for l in f if l.strip()}


def roles(e):
    """(order key, observed value, prior value): which observation the event calls present, and
    which one it rests on. insitu.py orders by timepoint or by compartment, and names the prior
    observation in prev_timepoint under either (see its label map)."""
    key = "compartment" if e.get("order_by") == "compartment" else "timepoint"
    return key, e.get("timepoint", ""), e.get("prev_timepoint", "")


def side_block(seg_id, segs, st, bps, lengths, e, obs_cols):
    """Everything one side of an event needs: its segment, its breakpoints, its per-sample rows."""
    key, now, before = roles(e)
    s = segs.get(seg_id, {})
    contig = s.get("contig", "")
    bp_ids = [s.get(k, "") for k in ("bp_left", "bp_right")]
    bp = [{"bp_id": b, "pos": num(bps.get(b, {}).get("pos"), 0), "side": bps.get(b, {}).get("side", ""),
           "status": bps.get(b, {}).get("status", ""), "n_loci": num(bps.get(b, {}).get("n_loci"), 1),
           "n_contigs": num(bps.get(b, {}).get("n_contigs"), 1)}
          for b in bp_ids if b]
    rows = []
    for r in sorted(st.get(seg_id, []), key=lambda r: [r.get(k, "") for k in obs_cols]):
        row = {k: r.get(k, "") for k in obs_cols}
        row["state"] = r.get("state", "")
        row["contig_state"] = r.get("contig_state", "")
        at = r.get(key, "")
        row["role"] = ("observed" if at == now and
                       r.get("compartment", "") == e.get("recipient_compartment", r.get("compartment", ""))
                       else ("prior" if before and at == before else ""))
        for k in STATE_NUM:
            if k in r:
                row[k] = num(r[k])
        rows.append(row)
    return {"segment_id": seg_id, "contig": contig, "contig_len": lengths.get(contig, 0),
            "shared_start": num(s.get("shared_start"), 0), "shared_end": num(s.get("shared_end"), 0),
            "empty_site": s.get("empty_site", ""), "breakpoints": bp, "samples": rows}


def checklist(e, rec, don):
    """(strengths, weaknesses): what a reader should weigh. Never a verdict.

    The prior observation's numbers come from the event row (prev_lam, prev_p_miss,
    prev_empty_reads), which is what insitu.py itself called the event on; the state rows are
    only for display. Picking them out of states.tsv by compartment gets the wrong rows whenever
    the design orders by timepoint."""
    good, bad = [], []
    prior = [r for r in rec["samples"] if r["role"] == "prior"]
    obsd = [r for r in rec["samples"] if r["role"] == "observed"] or \
           [r for r in rec["samples"] if r["role"] != "prior"]
    # prev_lam / prev_p_miss exist from 77dccbf (2026-12-15); fall back to the prior rows without them
    worst = num(e.get("prev_p_miss"))
    lam = num(e.get("prev_lam"), 0) or 0
    if worst is None and prior:
        worst = min((r.get("p_miss") for r in prior if r.get("p_miss") is not None), default=None)
        lam = max((r.get("lam") or 0 for r in prior), default=0)
    jc = num(e.get("recipient_junction_contigs"), 0)
    if jc and jc > 0:
        bad.append(("shared junction", f"{int(jc)} other contigs carry the recipient junction"))
    else:
        good.append(("unique junction", "no other catalogue contig carries it"))
    empty = num(e.get("prev_empty_reads"))
    if empty is None:
        empty = max((r.get("empty") or 0 for r in prior), default=0)
    if empty > 0:
        good.append(("empty site seen", f"{int(empty)} reads across the host without the element"))
    else:
        bad.append(("no empty-site reads", "absence rests on the missing junction reads alone"))
    if worst is not None:
        (good if worst <= 0.01 else bad).append(
            ("absent call" + ("" if worst <= 0.01 else " is near the line"),
             f"p_miss {worst:.3g} at lambda {lam:.1f}"))
    rank = e.get("discordant_rank", "")
    if rank in SHALLOW:
        bad.append(("shallow discordance", f"lineages differ only at {rank}"))
    elif rank:
        good.append(("discordant at " + rank, "deeper than strain variation"))
    for k, lab in (("recipient_capped", "recipient"), ("donor_capped", "donor")):
        if e.get(k, "").strip("-"):
            bad.append(("capped end", f"{lab} segment end on the window edge ({e[k]})"))
    if e.get("refined", "True").lower() in {"false", "0"}:
        bad.append(("unrefined", "the region pair could not be aligned; ORF ends were kept"))
    depth = max((r.get("contig_depth") or 0 for r in prior), default=None)
    if depth is not None and depth < THIN:
        bad.append(("thin host", f"recipient contig depth {depth:.1f} in the prior observation"))
    if not prior:
        bad.append(("prior not shown", f"no states row for {e.get('prev_timepoint', '?')}; "
                                       "the checklist used the event's own prev_* columns"))
    for r in prior:
        w, t = r.get("n_window") or 0, r.get("n_window_tied") or 0
        if w and t / w > 0.5:
            bad.append(("ties dominate",
                        f"{int(t)} of {int(w)} window reads MAPQ 0 in {r.get('samples', '') or 'the prior observation'}"))
            break
    n = num(e.get("recipient_reads"), 0) or max((r.get("n") or 0 for r in obsd), default=0)
    if n:
        good.append(("reads in the recipient", f"{int(n)} junction reads where it is present"))
    return good, bad


def build(a):
    call, feat = a.call_dir, a.features
    ev = read_tsv(os.path.join(call, "insitu_events.tsv"))
    if not len(ev):
        sys.exit(f"{call}/insitu_events.tsv has no events")
    ev = pick_events(ev, a)
    if not len(ev):
        sys.exit("no events left after --tier / --direction / --events")
    segs = {r["segment_id"]: r for r in
            read_tsv(os.path.join(call, "segments.tsv")).to_dict("records")}
    want = set(ev["recipient_segment"]) | set(ev["donor_segment"])
    st, obs_cols = states_for(os.path.join(call, "states.tsv"), want, a.chunk)

    bps = {}
    bpp = os.path.join(feat, "breakpoints.tsv") if feat else ""
    if bpp and os.path.exists(bpp):
        keep = {s.get("bp_left", "") for s in segs.values()} | {s.get("bp_right", "") for s in segs.values()}
        for c in pd.read_csv(bpp, sep="\t", dtype=str, keep_default_na=False, chunksize=a.chunk):
            for r in c[c["bp_id"].isin(keep)].to_dict("records"):
                bps[r["bp_id"]] = r
        jcp = os.path.join(feat, "junction_classes.tsv")
        if os.path.exists(jcp):
            for c in pd.read_csv(jcp, sep="\t", dtype=str, keep_default_na=False, chunksize=a.chunk):
                for r in c[c["bp_id"].isin(bps)].to_dict("records"):
                    bps[r["bp_id"]].update({k: r.get(k, "") for k in ("status", "n_loci", "n_contigs")})
    lengths = fai_lengths(a.catalogue_fai or (os.path.join(os.path.dirname(feat.rstrip("/")),
                                                           os.path.basename(feat.rstrip("/")).replace(".features", ".fa") + ".fai")
                                              if feat else ""))
    cards = []
    for e in ev.to_dict("records"):
        rec = side_block(e.get("recipient_segment", ""), segs, st, bps, lengths, e, obs_cols)
        don = side_block(e.get("donor_segment", ""), segs, st, bps, lengths, e, obs_cols)
        good, bad = checklist(e, rec, don)
        cards.append({"event": {k: v for k, v in e.items() if v != ""},
                      "recipient": rec, "donor": don,
                      "strengths": good, "weaknesses": bad})
    cards.sort(key=lambda c: (len(c["weaknesses"]), -len(c["strengths"])))
    return {"call_dir": call, "n_events": len(cards), "obs_cols": obs_cols, "cards": cards}


# ---------------------------------------------------------------- HTML

PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
:root{color-scheme:light dark;--bg:light-dark(#fff,#1a1a19);--ink:light-dark(#111,#ecece8);--mute:light-dark(#555,#a8a8a2);--plane:light-dark(#d8d8d4,#33332f);--acc:#ffe600;--acc-ink:#111;--bad:light-dark(#b23c17,#ff9e7a)}
*{box-sizing:border-box;min-width:0}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 "Hanken Grotesk",system-ui,sans-serif}
.band{padding:clamp(24px,4vw,48px) max(5vw,16px)}.band>*{max-width:1040px;margin-inline:auto}
h1{font-size:clamp(28px,4vw,42px);line-height:1.05;margin:0 0 12px}
h2{font-size:20px;margin:0 0 6px}h3{font-size:15px;margin:18px 0 6px;color:var(--mute);font-weight:500}
p{max-width:70ch;margin:0 0 10px}.lede{font-size:18px}.mute{color:var(--mute);font-size:14px}
code{font-size:.92em;overflow-wrap:anywhere}
.card{background:var(--plane);padding:20px 22px;margin:18px 0}
.hd{display:flex;flex-wrap:wrap;gap:8px;align-items:baseline;margin-bottom:4px}
.chip{font-size:13px;padding:2px 8px;background:var(--bg)}
.chip.y{background:var(--acc);color:var(--acc-ink);font-weight:700}
svg{display:block;width:100%;height:auto}
table{border-collapse:collapse;font-size:14px;width:100%;margin-top:4px}
th,td{text-align:right;padding:5px 8px;border-bottom:1px solid var(--bg);white-space:nowrap}
th:first-child,td:first-child{text-align:left}
th{font-weight:500;color:var(--mute)}
.scroll{overflow-x:auto}
.two{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,320px),1fr));gap:18px;margin-top:12px}
ul{padding-left:1.1em;margin:4px 0}li{margin-bottom:5px;font-size:14px}
li b{font-weight:700}.w li b{color:var(--bad)}
.st{font-weight:700}.st.present{color:var(--acc-ink);background:var(--acc);padding:0 5px}
.st.absent{color:var(--bad)}
.pill{display:inline-block;font-size:12px;padding:1px 6px;background:var(--bg);margin-left:6px}
.pill.prior{background:var(--ink);color:var(--bg)}.pill.observed{background:var(--acc);color:var(--acc-ink)}
</style></head><body>
<header class="band"><div>
<h1>__TITLE__</h1>
<p class="lede">__LEDE__</p>
<p class="mute">Ordered by how few weaknesses each carries. The checklist is evidence to weigh, not a verdict: a call with no flags can still be wrong, and a flagged one can still be real.</p>
</div></header>
<main class="band" id="cards"></main>
<script id="data" type="application/json">__DATA__</script>
<script>
const D=JSON.parse(document.getElementById('data').textContent);
const esc=s=>String(s==null?'':s).replace(/[&<>]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;'}[c]));
const f=(v,d=2)=>v==null?'\\u2013':(Math.abs(v)>=100||Number.isInteger(v)?Math.round(v):v.toFixed(d));
function draw(s){
  const L=s.contig_len||Math.max(s.shared_end*1.2,1000), W=700,H=74,pad=14;
  const x=p=>pad+(W-2*pad)*Math.min(Math.max(p/L,0),1);
  const a=x(s.shared_start),b=x(s.shared_end);
  let m='';
  for(const bp of s.breakpoints||[]){const px=x(bp.pos);
    m+=`<line x1="${px}" y1="22" x2="${px}" y2="52" stroke="var(--ink)" stroke-width="2"/>`
     +`<text x="${px}" y="66" font-size="10" text-anchor="middle" fill="var(--mute)">${esc(bp.side||'')}${bp.n_loci>1?' \\u00b7 '+bp.n_loci+' loci':''}</text>`;}
  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="segment on contig ${esc(s.contig)}">
  <line x1="${pad}" y1="37" x2="${W-pad}" y2="37" stroke="var(--mute)" stroke-width="2"/>
  <rect x="${a}" y="27" width="${Math.max(b-a,2)}" height="20" fill="var(--acc)"/>
  <text x="${(a+b)/2}" y="20" font-size="11" text-anchor="middle" fill="var(--mute)">shared segment ${f(s.shared_end-s.shared_start)} bp</text>
  ${m}<text x="${pad}" y="12" font-size="11" fill="var(--mute)">${esc(s.contig)}${s.contig_len?' \\u00b7 '+f(s.contig_len)+' bp':''}</text></svg>`;
}
function tbl(s,obs){
  const cols=[['state','state'],['n','junction reads'],['lam','\\u03bb expected'],['p_miss','p_miss'],
    ['empty','empty-site reads'],['flank_depth','flank depth'],['contig_depth','contig depth'],
    ['contig_breadth','breadth'],['n_window_tied','tied window reads']];
  const head=obs.map(o=>`<th>${esc(o)}</th>`).join('')+cols.slice(1).map(c=>`<th>${c[1]}</th>`).join('')+'<th>state</th>';
  const rows=(s.samples||[]).map(r=>{
    const k=obs.map(o=>`<td>${esc(r[o])}${r.role?'<span class="pill '+r.role+'">'+r.role+'</span>':''}</td>`).join('');
    const v=cols.slice(1).map(c=>`<td>${f(r[c[0]])}</td>`).join('');
    return `<tr>${k}${v}<td><span class="st ${esc(r.state)}">${esc(r.state)}</span></td></tr>`;}).join('');
  return `<div class="scroll"><table><thead><tr>${head}</tr></thead><tbody>${rows}</tbody></table></div>`;
}
function list(items,cls){return items.length?`<ul class="${cls}">`+items.map(([h,d])=>`<li><b>${esc(h)}</b> \\u2014 ${esc(d)}</li>`).join('')+'</ul>':'<p class="mute">none</p>';}
document.getElementById('cards').innerHTML=D.cards.map(c=>{
  const e=c.event;
  const chips=[['tier '+(e.tier||'?'),'y'],[e.direction||'',''],[e.discordant_rank?'discordant at '+e.discordant_rank:'',''],
    [e.recipient_host_taxon?'host '+e.recipient_host_taxon+(e.recipient_host_rank?' ('+e.recipient_host_rank+')':''):'',''],
    [e.prev_state?'was '+e.prev_state:'',''],[e.persistence&&e.persistence!='NA'?'persists '+e.persistence:'','']]
    .filter(x=>x[0]).map(x=>`<span class="chip ${x[1]}">${esc(x[0])}</span>`).join('');
  return `<section class="card"><div class="hd"><h2>${esc(e.event_id)}</h2>${chips}</div>
  <p class="mute">recipient <code>${esc(c.recipient.contig)}</code> \\u2190 donor <code>${esc(c.donor.contig)}</code>${e.recipient_lineage?'<br>'+esc(e.recipient_lineage)+'<br>'+esc(e.donor_lineage):''}</p>
  <h3>Recipient</h3>${draw(c.recipient)}${tbl(c.recipient,D.obs_cols)}
  <h3>Donor</h3>${draw(c.donor)}${tbl(c.donor,D.obs_cols)}
  <div class="two"><div><h3>What supports it</h3>${list(c.strengths,'s')}</div>
  <div><h3>What weakens it</h3>${list(c.weaknesses,'w')}</div></div></section>`;}).join('');
</script></body></html>
"""


def write_html(data, path, title):
    lede = (f"{data['n_events']} events from <code>{html.escape(data['call_dir'])}</code>. "
            "Each card draws the shared segment on both contigs and puts the per-sample evidence "
            "beside it: junction reads against the &lambda; the flank predicted, empty-site reads, "
            "contig depth, and how many window reads the aligner could not place.")
    page = (PAGE.replace("__TITLE__", html.escape(title))
            .replace("__LEDE__", lede)
            .replace("__DATA__", json.dumps(data).replace("</", "<\\/")))
    with open(path, "w") as f:
        f.write(page)
    return path


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--call-dir", default="results/call")
    p.add_argument("--features", default="", help="<catalogue>.features, for breakpoint positions and class status")
    p.add_argument("--catalogue-fai", default="", help="catalogue .fa.fai, for contig lengths (default: beside --features)")
    p.add_argument("--tier", default="A", help="A, B or any (default A)")
    p.add_argument("--direction", default="any", help="directed, unresolved or any (default any)")
    p.add_argument("--events", action="append", default=[], help="event IDs, comma separated (repeat)")
    p.add_argument("--max", type=int, default=0, help="at most this many events (0 = all)")
    p.add_argument("--out", default="event_cards.html", help="self-contained HTML ('' to skip)")
    p.add_argument("--json", default="", help="also write the data as JSON")
    p.add_argument("--title", default="In situ events, one card each")
    p.add_argument("--chunk", type=int, default=1_000_000)
    a = p.parse_args(argv)
    data = build(a)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(data, f, indent=1)
        print(f"{a.json}: {data['n_events']} events", file=sys.stderr)
    if a.out:
        write_html(data, a.out, a.title)
        print(f"{a.out}: {data['n_events']} events, open it in a browser", file=sys.stderr)
    for c in data["cards"][:10]:
        e = c["event"]
        print(f"{e['event_id']:>12}  {len(c['weaknesses'])} weaknesses  "
              f"{', '.join(w[0] for w in c['weaknesses']) or 'none'}")


if __name__ == "__main__":
    main()
