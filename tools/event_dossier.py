#!/usr/bin/env python3
"""
kairos event-dossier | one reviewable table and summary for a set of called in situ events

insitu_events.tsv says what was called. To judge whether a call is plausible you also need what
the element is, how much host context each contig has, how well powered the upstream absence
was, and how many other contigs could have carried the junction -- which live in the features,
the annotations, the taxonomy and the catalogue index. This gathers them into:

  <out>.tsv       one row per event: the call, then the element (length, identity, genes found
                  inside the shared segment), the host context either side (bp outside the
                  segment, genes there), lineages to genus, the evidence (junction reads each
                  side, carrier fractions, prev_lam / prev_p_miss, persistence) and the
                  ambiguity (junction-sharing contigs, resolved host taxon, excess_ratio)
  <out>.txt       what the set encompasses: tiers and directions, how many independent element
                  families (contigs linked by events), segment sizes, host phyla, what the
                  elements carry, and where the evidence is thin

Both are small: meant to be read, and to travel off a cluster. Nothing is filtered -- a call
this cannot support is still printed, with the reason visible in its row.

    python tools/event_dossier.py \\
        --events results/call_deep_greedy_seq/insitu_events.tsv \\
        --call-dir results/call_deep_greedy_seq \\
        --features results/detect/sbr_greedy.features \\
        --taxonomy results/detect/sbr_greedy.assignRes2.tsv \\
        --fai results/detect/sbr_greedy.fa.fai \\
        --annotate card=results/detect/sbr_greedy-card.tsv \\
        --annotate ripdb=results/detect/sbr_greedy-ripdb.tsv \\
        --orf-coords results/detect/sbr_greedy.ffn_coords.tsv \\
        --out results/call_deep_greedy_seq/dossier
"""

import argparse
import os
import sys
from collections import Counter, defaultdict

import pandas as pd

RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--events", required=True, help="insitu_events.tsv")
    p.add_argument("--excluded", default="", help="insitu_excluded.tsv, counted in the summary")
    p.add_argument("--call-dir", required=True, help="the call dir (segments.tsv)")
    p.add_argument("--features", required=True, help="results/detect/<name>.features")
    p.add_argument("--taxonomy", default="", help="assignRes2.tsv (contig lineages)")
    p.add_argument("--fai", default="", help="<catalogue>.fa.fai, for contig lengths")
    p.add_argument("--annotate", action="append", default=[], metavar="NAME=PATH",
                   help="diamond_annotate output, e.g. card=results/detect/x-card.tsv; repeatable")
    p.add_argument("--orf-coords", default="", help="<name>.ffn_coords.tsv, to place annotation hits")
    p.add_argument("--min-reads", type=int, default=2,
                   help="call.min_reads of the run, to flag absences nobody could have detected")
    p.add_argument("--out", required=True, help="prefix: writes <out>.tsv and <out>.txt")
    return p.parse_args(argv)


def read_lineages(path):
    """contig -> names per rank (d..s); mmseqs createtsv with --tax-lineage 1."""
    if not path:
        return {}
    tax = pd.read_csv(path, sep="\t", header=None)
    out = {}
    for contig, lineage in zip(tax[0], tax[tax.columns[-1]]):
        parts = [] if pd.isna(lineage) else str(lineage).split(";")
        ranked = {x[0]: x[2:] for x in parts if len(x) > 2 and x[1] == "_" and x[0] in RANKS}
        out[str(contig)] = [ranked.get(r, "") for r in RANKS]
    return out


def read_orf_coords(path):
    """orf id -> (contig, start, end). prodigal coords, as kairos writes them (no header)."""
    if not path:
        return {}
    t = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2],
                    names=["orf", "start", "end"], dtype={0: str})
    return {r.orf: (r.orf.rsplit("_", 1)[0], int(r.start), int(r.end)) for r in t.itertuples()}


def gene_name(stitle):
    """A short gene label from a diamond subject title (CARD pipes, else the first token)."""
    s = str(stitle)
    if "|" in s:
        s = s.split("|")[-1]
    return s.split()[0] if s.split() else s


def read_annotations(specs, coords, contigs):
    """name -> contig -> [(gene, start, end)] for the contigs asked for."""
    out = {}
    for spec in specs:
        if "=" not in spec:
            sys.exit(f"--annotate wants NAME=PATH, got {spec}")
        name, path = spec.split("=", 1)
        if not os.path.exists(path):
            print(f"--annotate {name}: {path} is not there, skipped", file=sys.stderr)
            continue
        hits = defaultdict(list)
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 2:
                    continue
                orf = f[0].split()[0]
                contig, start, end = coords.get(orf, (orf.rsplit("_", 1)[0], None, None))
                if contig in contigs:
                    hits[contig].append((gene_name(f[1]), start, end))
        out[name] = hits
        print(f"{name}: hits on {len(hits)} of {len(contigs)} event contigs", file=sys.stderr)
    return out


def genes_in(hits, contig, start, end, inside=True):
    """Gene labels on a contig, inside [start, end) or outside it; unplaced hits count as outside."""
    out = []
    for gene, s, e in hits.get(contig, []):
        if s is None or start is None:
            placed = False
        else:
            placed = min(e, end) - max(s, start) > 0
        if placed == inside:
            out.append(gene)
    return sorted(set(out))


def fmt_genes(genes, limit=6):
    if not genes:
        return ""
    c = Counter(genes)
    parts = [g if n == 1 else f"{g}x{n}" for g, n in c.most_common(limit)]
    return ",".join(parts) + (" ..." if len(c) > limit else "")


def lineage_at(lin, contig, rank):
    parts = lin.get(contig)
    return parts[RANKS.index(rank)] if parts else ""


def components(pairs):
    """Connected components over contigs linked by events: independent element families."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    groups = defaultdict(set)
    for x in parent:
        groups[find(x)].add(x)
    return list(groups.values())


def num(s):
    return pd.to_numeric(s, errors="coerce")


def build(args):
    ev = pd.read_csv(args.events, sep="\t", dtype=str, keep_default_na=False)
    if not len(ev):
        return ev, {}, {}
    feat = pd.read_csv(os.path.join(args.features, "events.tsv"), sep="\t", dtype=str,
                       keep_default_na=False).set_index("event_id")
    seg = pd.read_csv(os.path.join(args.call_dir, "segments.tsv"), sep="\t", dtype=str,
                      keep_default_na=False).set_index("segment_id")
    lin = read_lineages(args.taxonomy)
    clen = {}
    if args.fai:
        fai = pd.read_csv(args.fai, sep="\t", header=None, usecols=[0, 1],
                          names=["contig", "length"], dtype={0: str})
        clen = dict(zip(fai["contig"], fai["length"]))

    contigs = set(ev["recipient_contig"]) | set(ev["donor_contig"])
    ann = read_annotations(args.annotate, read_orf_coords(args.orf_coords), contigs)

    rows = []
    for e in ev.itertuples(index=False):
        f = feat.loc[e.event_id] if e.event_id in feat.index else None
        r = {"event_id": e.event_id, "timepoint": e.timepoint, "tier": e.tier,
             "direction": e.direction}
        r["segment_bp"] = f["shared_len"] if f is not None else ""
        r["identity"] = f["identity"] if f is not None else ""
        for side, contig, segment in (("rec", e.recipient_contig, e.recipient_segment),
                                      ("don", e.donor_contig, e.donor_segment)):
            s = seg.loc[segment] if segment in seg.index else None
            s0 = int(s["shared_start"]) if s is not None and s["shared_start"] else None
            s1 = int(s["shared_end"]) if s is not None and s["shared_end"] else None
            L = int(clen.get(contig, 0)) or None
            r[f"{side}_contig"] = contig
            r[f"{side}_contig_bp"] = L or ""
            # host context: what the contig is besides the element. A transfer needs some.
            r[f"{side}_context_bp"] = (L - (s1 - s0)) if (L and s0 is not None) else ""
            r[f"{side}_region_type"] = s["region_type"] if s is not None else ""
            r[f"{side}_phylum"] = lineage_at(lin, contig, "p")
            r[f"{side}_genus"] = lineage_at(lin, contig, "g")
            for name, hits in ann.items():
                r[f"{side}_{name}_element"] = fmt_genes(genes_in(hits, contig, s0, s1, True))
                r[f"{side}_{name}_context"] = fmt_genes(genes_in(hits, contig, s0, s1, False))
        for c in ("lineage_relation", "discordant_rank", "shared_rank", "excess_ratio",
                  "recipient_reads_left", "recipient_reads_right", "samples_present",
                  "recipient_contig_breadth", "recipient_carrier_frac_depth",
                  "recipient_carrier_frac_empty", "prev_timepoint", "prev_state",
                  "prev_empty_reads", "prev_lam", "prev_p_miss", "persistence",
                  "recipient_junction_contigs", "recipient_junction_discordant",
                  "recipient_junction_repeat", "recipient_host_rank", "recipient_host_taxon",
                  "donor_junction_contigs", "donor_junction_discordant",
                  "donor_last_timepoint", "recipient_capped", "donor_capped"):
            if c in ev.columns:
                r[c] = getattr(e, c)
        rows.append(r)
    return ev, pd.DataFrame(rows), ann


def table(title, counts, total=None):
    out = [f"{title}:"]
    for k, n in counts:
        share = f"  ({n / total:.0%})" if total else ""
        out.append(f"    {str(k) or '(none)':<34} {n:>5}{share}")
    return out


def summarise(ev, d, args, ann):
    n = len(d)
    L = [f"{n} in situ events from {args.events}", ""]
    if not n:
        return "\n".join(L + ["nothing to describe"])

    L += table("Tier", Counter(d["tier"]).most_common(), n)
    L += table("Direction", Counter(d["direction"]).most_common(), n)
    L += table("Timepoint called", sorted(Counter(d["timepoint"]).items()), n)
    if "lineage_relation" in d:
        L += table("Lineage relation", Counter(d["lineage_relation"]).most_common(), n)
    if "discordant_rank" in d:
        L += table("Shallowest rank the pair differs at", Counter(d["discordant_rank"]).most_common(), n)
    L.append("")

    # how much of this is one element seen several times
    pairs = list(zip(d["rec_contig"], d["don_contig"]))
    comp = components(pairs)
    sizes = sorted((len(c) for c in comp), reverse=True)
    L.append(f"Independent element families (contigs linked by events): {len(comp)}")
    L.append(f"    contigs per family, largest first: {', '.join(map(str, sizes[:12]))}"
             + (" ..." if len(sizes) > 12 else ""))
    L.append(f"    distinct contigs {len(set(d['rec_contig']) | set(d['don_contig']))}, "
             f"recipients {d['rec_contig'].nunique()}, donors {d['don_contig'].nunique()}")
    rep = Counter(d["rec_contig"]).most_common(3)
    if rep and rep[0][1] > 1:
        L.append("    recipients called more than once: "
                 + ", ".join(f"{c} x{k}" for c, k in rep if k > 1))
    L.append("")

    bp = num(d["segment_bp"]).dropna()
    if len(bp):
        L.append(f"Shared segment (the element): median {bp.median():,.0f} bp, "
                 f"range {bp.min():,.0f}-{bp.max():,.0f}, "
                 f"{(bp < 1000).sum()} under 1 kb, {(bp > 10000).sum()} over 10 kb")
    for side, label in (("rec", "recipient"), ("don", "donor")):
        ctx = num(d[f"{side}_context_bp"]).dropna()
        if len(ctx):
            L.append(f"Host context on the {label} contig: median {ctx.median():,.0f} bp, "
                     f"{(ctx < 2000).sum()} of {len(ctx)} under 2 kb "
                     f"(little context = the contig is mostly the element)")
    L.append("")

    for name in ann:
        inside = [g for col in (f"rec_{name}_element", f"don_{name}_element")
                  for v in d[col] for g in str(v).split(",") if g]
        outside = [g for col in (f"rec_{name}_context", f"don_{name}_context")
                   for v in d[col] for g in str(v).split(",") if g]
        carry = ((d[f"rec_{name}_element"] != "") | (d[f"don_{name}_element"] != "")).sum()
        L.append(f"{name}: {carry} of {n} events have a hit inside the shared segment")
        L.append(f"    in the element: {fmt_genes(inside, 12) or '(none)'}")
        L.append(f"    in host context: {fmt_genes(outside, 12) or '(none)'}")
    if ann:
        L.append("")

    # evidence
    reads = (num(d.get("recipient_reads_left")).fillna(0)
             + num(d.get("recipient_reads_right")).fillna(0)) if "recipient_reads_left" in d else None
    if reads is not None:
        L.append(f"Junction reads at the recipient: median {reads.median():.0f}, "
                 f"{(reads < 5).sum()} events under 5, {(reads >= 20).sum()} at 20 or more")
    if "prev_lam" in d:
        lam = num(d["prev_lam"])
        weak = (lam < args.min_reads) | lam.isna()
        L.append(f"Upstream power (prev_lam, expected reads if it had been there): "
                 f"median {lam.median():.2f}; {int(weak.sum())} of {n} below call.min_reads "
                 f"({args.min_reads}) -- those absences nobody could have detected")
        ta = d["tier"] == "A"
        L.append(f"    tier A events with prev_lam < {args.min_reads}: "
                 f"{int((ta & weak).sum())} of {int(ta.sum())}")
    if "persistence" in d:
        L += table("Persistence at the next timepoint", Counter(d["persistence"]).most_common(), n)
    if "samples_present" in d:
        sp = num(d["samples_present"])
        L.append(f"Libraries calling the recipient present: median {sp.median():.0f}, "
                 f"{int((sp <= 1).sum())} events rest on a single library")
    L.append("")

    if "recipient_junction_contigs" in d:
        jc = num(d["recipient_junction_contigs"]).fillna(0)
        jd = num(d.get("recipient_junction_discordant")).fillna(0) if "recipient_junction_discordant" in d else None
        L.append(f"Junction shared with other contigs (recipient side): "
                 f"{int((jc > 0).sum())} of {n} events, median {jc.median():.0f} other contigs")
        if jd is not None:
            L.append(f"    of those, {int((jd > 0).sum())} share it with a discordant lineage "
                     f"(the host is argued from the taxon, not the contig)")
    if "recipient_host_rank" in d:
        L += table("Resolved host rank", Counter(d["recipient_host_rank"]).most_common(), n)
    if "excess_ratio" in d:
        x = num(d["excess_ratio"]).dropna()
        if len(x):
            L.append(f"excess_ratio (1 = the pair shares its regions and nothing else): "
                     f"median {x.median():.2f}, max {x.max():.2f}")
    L.append("")

    if args.excluded and os.path.exists(args.excluded):
        ex = pd.read_csv(args.excluded, sep="\t", dtype=str, keep_default_na=False)
        L += table(f"Excluded alongside these ({len(ex)} events)",
                   Counter(ex["reason"]).most_common() if "reason" in ex else [], len(ex) or None)

    L += ["", "Read the per-event table beside this; tools/breakpoint_view.py draws the reads."]
    return "\n".join(L)


def main(argv=None):
    args = parse_args(argv)
    ev, d, ann = build(args)
    out_tsv, out_txt = args.out + ".tsv", args.out + ".txt"
    d.to_csv(out_tsv, sep="\t", index=False)
    text = summarise(ev, d, args, ann)
    with open(out_txt, "w") as fh:
        fh.write(text + "\n")
    print(text)
    print(f"\nwrote {out_tsv} ({len(d)} events, {len(d.columns)} columns) and {out_txt}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
