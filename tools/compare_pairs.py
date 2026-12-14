#!/usr/bin/env python3
"""
kairos compare-pairs | follow an external list of potential-HGT contig pairs through kairos-lr

For each contig pair (e.g. the potential HGTs of Brown et al. 2024, Supplementary Data 5-9:
benchmarks/sbr_deep/brown2024/potential_pairs.tsv) this reports how far it gets:

  in_catalogue   both contigs are in the catalogue (.fai)
  events         kairos-lr events between the two contigs (detect: shared segment found)
  refined        an event whose segment ends were placed by alignment
  breakpoints    breakpoints of the best event on each contig (2 = internal segment, the only
                 kind that can be called present; 0-1 = the segment runs off a contig end)
  states         per observation, the state of each side's segment (present / partial / absent /
                 undetermined), with junction reads left/right and the window rule
  calls          whether an insitu events table (--insitu label=path, repeatable) calls the event,
                 or its excluded table removed it, and why

and prints the funnel for all pairs and for a flagged subset (column --flag, e.g. mphA).
Writes one row per pair (--out). Run from the run directory, e.g.:
  python tools/compare_pairs.py --pairs benchmarks/sbr_deep/brown2024/potential_pairs.tsv \\
      --features results/detect/sbr_spikein.features --fai results/detect/sbr_spikein.fa.fai \\
      --call-dir results/call_deep \\
      --insitu strict=results/call_deep/insitu_events.present.tsv \\
      --insitu relaxed=results/call_deep/insitu_events.partial.tsv \\
      --insitu window=results/call_deep/insitu_events.window.tsv \\
      --flag mphA --out results/call_deep/brown2024_pairs.tsv
"""

import argparse
import os
import sys

import pandas as pd

ORDER = {"present": 0, "partial": 1, "absent": 2, "undetermined": 3, "": 4}


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--pairs", required=True, help="TSV with contig1, contig2 (other columns kept)")
    p.add_argument("--features", required=True, help="results/detect/<name>.features")
    p.add_argument("--fai", default="", help="catalogue .fai (contig lengths)")
    p.add_argument("--call-dir", required=True)
    p.add_argument("--insitu", action="append", default=[],
                   help="label=insitu_events TSV; its insitu_excluded twin is read too if present")
    p.add_argument("--clusters", default="",
                   help="derep clusters.tsv (representative, member): pairs are looked up by representative")
    p.add_argument("--flag", default="", help="0/1 column of --pairs to report as a subset")
    p.add_argument("--out", required=True)
    return p.parse_args(argv)


def excluded_path(path):
    d, f = os.path.split(path)
    return os.path.join(d, f.replace("insitu_events", "insitu_excluded", 1))


def main(argv=None):
    a = parse_args(argv)
    pairs = pd.read_csv(a.pairs, sep="\t", dtype=str, keep_default_na=False)
    if a.clusters:
        cl = pd.read_csv(a.clusters, sep="\t", header=None, dtype=str, names=["rep", "member"])
        to_rep = dict(zip(cl["member"], cl["rep"]))
        pairs["orig1"], pairs["orig2"] = pairs["contig1"], pairs["contig2"]
        pairs["contig1"] = pairs["contig1"].map(lambda c: to_rep.get(c, c))
        pairs["contig2"] = pairs["contig2"].map(lambda c: to_rep.get(c, c))
        pairs["merged"] = (pairs["contig1"] == pairs["contig2"]).astype(int).astype(str)
        print(f"--clusters: {int((pairs['orig1'] != pairs['contig1']).sum() + (pairs['orig2'] != pairs['contig2']).sum()):,} "
              f"pair contigs renamed to their representative; {int((pairs['merged'] == '1').sum()):,} pairs "
              f"merged into one contig (no longer a pair)", file=sys.stderr)
    contigs = set(pairs["contig1"]) | set(pairs["contig2"])

    clen = {}
    if a.fai:
        fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0, 1], dtype={0: str})
        clen = dict(zip(fai[0], fai[1]))

    cols = ["event_id", "contig_1", "contig_2", "bp_left_1", "bp_right_1", "bp_left_2", "bp_right_2",
            "refined", "shared_len", "identity"]
    ev = []
    for c in pd.read_csv(os.path.join(a.features, "events.tsv"), sep="\t", dtype=str,
                         keep_default_na=False, usecols=cols, chunksize=1_000_000):
        ev.append(c[c["contig_1"].isin(contigs) & c["contig_2"].isin(contigs)])
    ev = pd.concat(ev)
    ev["nbp_1"] = (ev["bp_left_1"] != "").astype(int) + (ev["bp_right_1"] != "").astype(int)
    ev["nbp_2"] = (ev["bp_left_2"] != "").astype(int) + (ev["bp_right_2"] != "").astype(int)
    ev["refined_b"] = ev["refined"].str.lower().isin({"true", "1"})
    ev["key"] = [tuple(sorted(x)) for x in zip(ev["contig_1"], ev["contig_2"])]

    sg = pd.read_csv(os.path.join(a.call_dir, "segments.tsv"), sep="\t", dtype=str,
                     keep_default_na=False, usecols=["segment_id", "contig", "events"])
    sg = sg[sg["contig"].isin(contigs)]
    evset = set(ev["event_id"])
    seg_of = {}
    for r in sg.itertuples():
        for x in r.events.split(";"):
            if x in evset:
                seg_of[(x, r.contig)] = r.segment_id

    want = set(seg_of.values())
    st = []
    for c in pd.read_csv(os.path.join(a.call_dir, "states.tsv"), sep="\t", dtype=str,
                         keep_default_na=False, chunksize=2_000_000):
        st.append(c[c["segment_id"].isin(want)])
    st = pd.concat(st) if st else pd.DataFrame(columns=["segment_id"])
    st = st.sort_values(["timepoint", "compartment"])
    win = "contig_window_pass" in st.columns
    by_seg = {}
    for s, g in st.groupby("segment_id"):
        best = min(g["state"], key=lambda x: ORDER.get(x, 4))
        desc = " ".join(f"{r.timepoint}/{r.compartment}:{r.state}({r.n_left or '-'}/{r.n_right or '-'}"
                        f"{',W' if win and str(r.contig_window_pass).lower() in ('true', '1') else ''})"
                        for r in g.itertuples())
        wpass = win and g["contig_window_pass"].str.lower().isin({"true", "1"}).any()
        by_seg[s] = (best, desc, wpass)

    calls = {}
    for spec in a.insitu:
        label, path = spec.split("=", 1)
        called = set(pd.read_csv(path, sep="\t", dtype=str, usecols=["event_id"])["event_id"])
        ex = {}
        xp = excluded_path(path)
        if os.path.exists(xp):
            x = pd.read_csv(xp, sep="\t", dtype=str, keep_default_na=False, usecols=["event_id", "reason"])
            ex = dict(zip(x["event_id"], x["reason"]))
        calls[label] = (called, ex)

    groups = {k: g for k, g in ev.groupby("key")}
    rows = []
    for p in pairs.itertuples(index=False):
        key = tuple(sorted((p.contig1, p.contig2)))
        r = p._asdict()
        r["len1"], r["len2"] = clen.get(p.contig1, ""), clen.get(p.contig2, "")
        r["in_catalogue"] = int(p.contig1 in clen and p.contig2 in clen) if clen else ""
        g = groups.get(key)
        r["n_events"] = 0 if g is None else len(g)
        if g is None:
            rows.append(r)
            continue
        g = g.assign(score=g["refined_b"].astype(int) * 10 + g[["nbp_1", "nbp_2"]].max(axis=1))
        b = g.sort_values("score", ascending=False).iloc[0]
        r["best_event"] = b["event_id"]
        r["refined"] = int(g["refined_b"].any())
        r["shared_len"], r["identity"] = b["shared_len"], b["identity"]
        side = {b["contig_1"]: "1", b["contig_2"]: "2"}
        for i, c in (("1", p.contig1), ("2", p.contig2)):
            r[f"nbp{i}"] = int(b[f"nbp_{side[c]}"])
            seg = seg_of.get((b["event_id"], c), "")
            best, desc, wpass = by_seg.get(seg, ("", "", False))
            r[f"seg{i}"], r[f"best_state{i}"], r[f"window{i}"], r[f"states{i}"] = seg, best, int(wpass), desc
        r["max_nbp"] = max(r["nbp1"], r["nbp2"])
        ids = set(g["event_id"])
        for label, (called, ex) in calls.items():
            hit = ids & called
            r[f"call_{label}"] = ",".join(sorted(hit)) if hit else ""
            reasons = sorted({ex[i] for i in ids if i in ex})
            r[f"excluded_{label}"] = ",".join(reasons)
        rows.append(r)

    out = pd.DataFrame(rows)
    out.to_csv(a.out, sep="\t", index=False)

    def funnel(d, name):
        n = len(d)
        print(f"\n## {name}: {n:,} pairs")
        if n == 0:
            return
        f = lambda m, label: print(f"   {label}: {int(m.sum()):,} ({m.mean():.1%})")
        if clen:
            f(d["in_catalogue"] == 1, "both contigs in the catalogue")
        has = d["n_events"] > 0
        f(has, "a kairos-lr event between them")
        dd = d[has]
        if len(dd):
            f(d["refined"].fillna(0).astype(float) == 1, "a refined event")
            for k in (0, 1, 2):
                f(d["max_nbp"].fillna(-1) == k, f"best event: max breakpoints on a side = {k}")
            for s in ("present", "partial", "absent", "undetermined"):
                f((d["best_state1"] == s) | (d["best_state2"] == s), f"a side ever {s}")
            f((d["best_state1"] == "present") & (d["best_state2"] == "present"), "both sides ever present")
            f((d.get("window1", 0) == 1) | (d.get("window2", 0) == 1), "a side passes the window rule")
            for label in calls:
                f(d[f"call_{label}"].fillna("") != "", f"called ({label})")
                ex = d[f"excluded_{label}"].fillna("")
                for reason, k in ex[ex != ""].value_counts().items():
                    print(f"      excluded ({label}) {reason}: {k}")
        if clen:
            L = pd.to_numeric(pd.concat([d["len1"], d["len2"]]), errors="coerce")
            print(f"   contig length: median {L.median():,.0f} bp, <1 kb {(L < 1000).mean():.0%}, "
                  f">=5 kb {(L >= 5000).mean():.0%}")

    funnel(out, "all pairs")
    if a.flag and a.flag in out.columns:
        funnel(out[out[a.flag] == "1"], f"{a.flag} pairs")
    print(f"\nwrote {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
