#!/usr/bin/env python3
"""
What a finished run called: a plain-text summary of results/call, to paste back.

  in situ events   rows, distinct events and contigs; by direction x tier, observation,
                   compartment, persistence; lineage (discordant rank, recipient/donor phylum
                   pairs) and host placement (recipient_host_rank / _relation, shared junctions)
  excluded         by reason, and by reason x tier
  states           (--states) segment states per observation, read in chunks (the file can hold
                   millions of rows), and the share of absent / present calls whose junction is
                   unique, from --junction-classes

Every section only uses the columns it finds, so it runs on any config (taxonomy off, no
junction classes). Nothing is written; redirect stdout to keep it.

Usage, from the run directory:
  python tools/insitu_summary.py --call-dir results/call
  python tools/insitu_summary.py --call-dir results/call --states \\
      --junction-classes results/detect/aalborg_w.features/junction_classes.tsv
"""

import argparse
import os
import sys

import pandas as pd

RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def table(df, cols, top=None, title=None):
    cols = [c for c in cols if c in df.columns]
    if not cols or not len(df):
        return
    vc = df[cols].fillna("").astype(str).replace("", "-").value_counts()
    print(f"\n  {title or ' x '.join(cols)}" + (f" (top {top} of {len(vc)})" if top and len(vc) > top else ""))
    for k, n in (vc.head(top) if top else vc).items():
        k = k if isinstance(k, tuple) else (k,)
        print(f"    {n:>7}  " + "  ".join(k))


def rank_name(lineage, rank):
    if not isinstance(lineage, str) or not lineage:
        return "unclassified"
    parts = lineage.split(";")
    i = RANKS.index(rank)
    return parts[i] if i < len(parts) and parts[i] else "unclassified"


def events_section(p, top):
    ev = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    print(f"== in situ events ({p})")
    print(f"  {len(ev)} rows, {ev['event_id'].nunique() if len(ev) else 0} distinct events", end="")
    if len(ev):
        print(f", {ev['recipient_contig'].nunique()} recipient contigs, {ev['donor_contig'].nunique()} donor contigs")
    else:
        print()
        return
    table(ev, ["direction", "tier"])
    # tier A is the evidence set: the recipient was confidently absent in a prior compartment.
    # Tier B rests on an undetermined or partial prior, which is usually a power limit, not a
    # negative, so the two should never be added together.
    a = ev[ev["tier"] == "A"] if "tier" in ev.columns else ev.iloc[:0]
    print(f"\n  tier A (recipient confidently absent before): {len(a)} of {len(ev)}")
    if len(a):
        table(a, ["direction", "prev_state"], title="tier A: direction x prev_state")
        if "recipient_junction_contigs" in a.columns:
            jc = pd.to_numeric(a["recipient_junction_contigs"], errors="coerce").fillna(0)
            u = pd.DataFrame({"recipient_junction": ["unique" if n == 0 else "shared" for n in jc],
                              "direction": a["direction"].values})
            table(u, ["recipient_junction", "direction"], title="tier A: recipient junction x direction")
        table(a, ["lineage_relation", "discordant_rank"], title="tier A: lineage")
        table(a, ["recipient_host_rank"], title="tier A: host rank")
    table(ev, ["group", "timepoint"])
    table(ev, ["recipient_compartment", "donor_last_compartment"])
    table(ev, ["prev_state", "tier"])
    table(ev, ["persistence"])
    table(ev, ["refined"])
    table(ev, ["recipient_capped", "donor_capped"])
    if "lineage_relation" in ev.columns:
        table(ev, ["lineage_relation", "discordant_rank"])
        rp = ev["recipient_lineage"].map(lambda x: rank_name(x, "p"))
        dp = ev["donor_lineage"].map(lambda x: rank_name(x, "p"))
        table(pd.DataFrame({"recipient_phylum": rp, "donor_phylum": dp}),
              ["recipient_phylum", "donor_phylum"], top=top)
    if "recipient_junction_contigs" in ev.columns:
        jc = pd.to_numeric(ev["recipient_junction_contigs"], errors="coerce").fillna(0)
        uniq = pd.Series(["unique (no other contig)" if n == 0 else "shared (other contigs carry it)"
                          for n in jc], name="recipient_junction")
        table(pd.DataFrame({"recipient_junction": uniq,
                            "tier": ev["tier"].values}), ["recipient_junction", "tier"])
        table(ev, ["recipient_junction_repeat"])
    table(ev, ["recipient_host_rank", "recipient_host_relation"])
    table(ev, ["recipient_host_taxon"], top=top)
    # the events themselves, when there are few enough to read
    if ev["event_id"].nunique() <= top:
        show = [c for c in ["group", "timepoint", "event_id", "direction", "tier", "recipient_contig",
                            "recipient_reads", "recipient_carrier_frac_depth", "prev_state",
                            "prev_empty_reads", "donor_contig", "persistence", "discordant_rank",
                            "recipient_host_rank", "recipient_host_taxon"] if c in ev.columns]
        print("\n  events:")
        print("    " + ev[show].to_string(index=False).replace("\n", "\n    "))


def excluded_section(p):
    ex = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    print(f"\n== excluded ({p})")
    print(f"  {len(ex)} rows, {ex['event_id'].nunique() if len(ex) else 0} distinct events")
    table(ex, ["reason"])
    table(ex, ["reason", "tier"])


def states_section(p, classes, chunk):
    print(f"\n== states ({p})")
    st = None
    uniq = None
    if classes:
        jc = pd.read_csv(classes, sep="\t", dtype=str, usecols=["bp_id", "status"])
        status = dict(zip(jc["bp_id"], jc["status"]))
        seg = pd.read_csv(os.path.join(os.path.dirname(p), "segments.tsv"), sep="\t", dtype=str,
                          keep_default_na=False)
        # a segment is unique when every breakpoint it has is in a unique class
        def seg_status(r):
            s = {status.get(b, "?") for b in (r["bp_left"], r["bp_right"]) if b}
            return "unique" if s == {"unique"} else ("none" if not s else "shared")
        uniq = dict(zip(seg["segment_id"], seg.apply(seg_status, axis=1)))
    obs = None
    for c in pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, chunksize=chunk):
        if obs is None:
            obs = [k for k in ["group", "timepoint", "compartment", "samples", "sample"] if k in c.columns]
        c = c[obs + ["segment_id", "state"]]
        if uniq is not None:
            c = c.assign(junction=c["segment_id"].map(uniq).fillna("?"))
        g = c.drop(columns="segment_id").value_counts()
        st = g if st is None else st.add(g, fill_value=0)
    if st is None:
        print("  empty")
        return
    st = st.astype(int).rename("n").reset_index()
    wide = st.pivot_table(index=obs, columns="state", values="n", aggfunc="sum", fill_value=0)
    print("  segments by state, per observation:")
    print("    " + wide.to_string().replace("\n", "\n    "))
    if uniq is not None:
        w2 = st.pivot_table(index=["junction"], columns="state", values="n", aggfunc="sum", fill_value=0)
        print("\n  segment-observations by junction status x state (all observations):")
        print("    " + w2.to_string().replace("\n", "\n    "))
        w3 = st.pivot_table(index=obs + ["junction"], columns="state", values="n", aggfunc="sum", fill_value=0)
        print("\n  per observation:")
        print("    " + w3.to_string().replace("\n", "\n    "))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--call-dir", default="results/call")
    p.add_argument("--states", action="store_true", help="also summarise states.tsv (slow on a big run)")
    p.add_argument("--junction-classes", default="", help="junction_classes.tsv: split states by unique/shared")
    p.add_argument("--top", type=int, default=20, help="rows shown in long tables; events listed when fewer")
    p.add_argument("--chunk", type=int, default=2_000_000)
    a = p.parse_args(argv)
    pe = os.path.join(a.call_dir, "insitu_events.tsv")
    px = os.path.join(a.call_dir, "insitu_excluded.tsv")
    if not os.path.exists(pe):
        sys.exit(f"{pe} is not there")
    events_section(pe, a.top)
    if os.path.exists(px):
        excluded_section(px)
    if a.states:
        states_section(os.path.join(a.call_dir, "states.tsv"), a.junction_classes, a.chunk)


if __name__ == "__main__":
    main()
