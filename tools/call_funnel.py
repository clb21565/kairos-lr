#!/usr/bin/env python3
"""
Where do candidate events drop out before an in situ call? A diagnostic over results/call.

Reads segments.tsv, event_segments.tsv and states.tsv (in chunks, a few columns only; states.tsv
can be several GB) and reports, for one group:

  1. segments by number of breakpoints (present needs >= --min-boundaries, i.e. internal regions)
  2. segment x observation states, and for partial rows why they are not present
  3. segments ever present / ever partial, and when each is first seen
  4. the in situ rules replayed per segment (recipient new, donor first) -> candidate calls,
     before the unrefined and lineage filters that insitu.py applies afterwards

Step 3-4 are done three times: strict (present only, as insitu.py), relaxed (partial counts as
present too), and window (the original kairos assess rule: the segment's contig has reads in
> window_min_prop of its breakpoint windows; from the catalogue BAM, not a remap to the windows). --pool sample states are combined the way
insitu.py does it (any sample present -> present).

Usage:
  python tools/call_funnel.py --call-dir results/call --observed ML [--prior ""]
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from insitu import time_order  # noqa: E402


def sid(s):
    """SG0001234 -> 1234."""
    return s.str[2:].astype(np.int64)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--call-dir", default="results/call")
    ap.add_argument("--observed", default="", help="comma-separated; empty = all (as call.observed_compartments)")
    ap.add_argument("--prior", default="", help="comma-separated; empty = all (as call.prior_compartments)")
    ap.add_argument("--min-boundaries", type=int, default=2)
    ap.add_argument("--chunksize", type=int, default=5_000_000)
    args = ap.parse_args(argv)
    d = args.call_dir

    seg = pd.read_csv(os.path.join(d, "segments.tsv"), sep="\t", keep_default_na=False)
    nseg = int(sid(seg["segment_id"]).max()) + 1
    nbp = np.zeros(nseg, dtype=np.int8)
    nbp[sid(seg["segment_id"])] = (seg["bp_left"] != "").astype(int) + (seg["bp_right"] != "").astype(int)
    print(f"## 1. segments: {len(seg):,} on {seg['contig'].nunique():,} contigs")
    for k, v in pd.Series(nbp[sid(seg["segment_id"])]).value_counts().sort_index().items():
        print(f"   {k} breakpoints: {v:,} ({v / len(seg):.1%})"
              + ("   <- can never be present" if k < args.min_boundaries else ""))

    # pass over states: per segment a bitmask of observations where it is present / partial
    obs_ix, pres, part = {}, np.zeros(nseg, np.int64), np.zeros(nseg, np.int64)
    win = np.zeros(nseg, np.int64)   # original kairos assess: contig_window_pass
    n_win = 0
    counts, why = {}, {"too few breakpoints": 0, "contig not detected": 0, "a boundary below k": 0}
    cols = ["group", "timepoint", "compartment", "segment_id", "state", "boundaries", "n_breakpoints",
            "contig_state", "contig_window_pass"]
    for c in pd.read_csv(os.path.join(d, "states.tsv"), sep="\t", usecols=cols, chunksize=args.chunksize,
                         dtype={"group": str, "timepoint": str, "compartment": str},
                         keep_default_na=False):
        key = list(zip(c["group"], c["timepoint"], c["compartment"]))
        for k in set(key):
            obs_ix.setdefault(k, len(obs_ix))
        if len(obs_ix) > 62:
            sys.exit("more than 62 observations: this diagnostic packs them into one int64")
        o = np.array([obs_ix[k] for k in key], dtype=np.int64)
        s = sid(c["segment_id"]).to_numpy()
        for st, v in c["state"].value_counts().items():
            counts[st] = counts.get(st, 0) + v
        m = (c["state"] == "present").to_numpy()
        np.bitwise_or.at(pres, s[m], np.left_shift(1, o[m]))
        m = c["contig_window_pass"].astype(str).str.lower().isin({"true", "1"}).to_numpy()
        n_win += int(m.sum())
        np.bitwise_or.at(win, s[m], np.left_shift(1, o[m]))
        m = (c["state"] == "partial").to_numpy()
        np.bitwise_or.at(part, s[m], np.left_shift(1, o[m]))
        p = c[m]
        few = p["n_breakpoints"] < args.min_boundaries
        noc = ~few & (p["contig_state"] != "present")
        why["too few breakpoints"] += int(few.sum())
        why["contig not detected"] += int(noc.sum())
        why["a boundary below k"] += int((~few & ~noc).sum())

    groups = {g for g, _, _ in obs_ix}
    if len(groups) != 1:
        sys.exit(f"one group at a time, found {sorted(groups)}")
    group = groups.pop()
    total = sum(counts.values())
    print(f"\n## 2. states: {total:,} segment x observation rows, {len(obs_ix)} observations (group {group})")
    for k, v in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"   {k}: {v:,} ({v / total:.1%})")
    print(f"   rows whose contig passes the original kairos window rule (contig_window_pass): {n_win:,}")
    print("   partial rows, why not present:")
    for k, v in why.items():
        print(f"     {k}: {v:,}")

    comps = {f for _, _, f in obs_ix}
    observed = set(args.observed.split(",")) - {""} or comps
    prior = set(args.prior.split(",")) - {""} or comps
    order = time_order([t for _, t, _ in obs_ix])
    times = sorted(set(order.values()))
    label = {v: k for k, v in order.items()}

    def bits(pred):
        b = 0
        for (_, t, f), i in obs_ix.items():
            if pred(order[t], f):
                b |= 1 << i
        return b
    prior_times = sorted({order[t] for (_, t, f) in obs_ix if f in prior})
    print(f"   timepoints: {', '.join(label[t] for t in times)}; observed {sorted(observed)}, prior {sorted(prior)}")

    ev = pd.read_csv(os.path.join(d, "event_segments.tsv"), sep="\t", keep_default_na=False)
    e1, e2 = sid(ev["segment_1"]).to_numpy(), sid(ev["segment_2"]).to_numpy()

    for name, what, mask in (("strict", "present", pres), ("relaxed", "present or partial", pres | part),
                             ("window", "its contig passes the kairos window rule", win)):
        print(f"\n## 3-4. {name}: a segment counts as seen when {what}")
        seen = mask & bits(lambda t, f: f in observed or f in prior)
        print(f"   segments ever {what} in an observed/prior compartment: {int((seen != 0).sum()):,}")
        # first time seen
        first = np.full(nseg, -1)
        for t in times:
            hit = (first < 0) & ((seen & bits(lambda tt, f, t=t: tt == t)) != 0)
            first[hit] = t
        for t in times:
            n = int((first == t).sum())
            if n:
                print(f"     first seen {label[t]}: {n:,}")
        # recipient new at first time t: seen in an observed compartment at t, t after the first
        # prior time, and at t not also seen in another prior compartment
        new = np.zeros(nseg, bool)
        if prior_times:
            for t in times:
                if t <= prior_times[0]:
                    continue
                at = first == t
                for f in observed:
                    here = (mask & bits(lambda tt, ff, t=t, f=f: tt == t and ff == f)) != 0
                    other = (mask & bits(lambda tt, ff, t=t, f=f: tt == t and ff in prior and ff != f)) != 0
                    new |= at & here & ~other
        print(f"   recipient new (first seen after {label[prior_times[0]] if prior_times else '-'}, "
              f"in {sorted(observed)}): {int(new.sum()):,} segments")
        # donor first: present in a prior compartment before t (directed), or new at t too (unresolved)
        before = {t: bits(lambda tt, f, t=t: tt < t and f in prior) for t in times}
        directed = unresolved = 0
        called = np.zeros(len(ev), bool)
        for rec, don in ((e1, e2), (e2, e1)):
            r_new = new[rec]
            t = first[rec]
            dir_ = np.zeros(len(ev), bool)
            unr = np.zeros(len(ev), bool)
            for tt in times:
                sel = r_new & (t == tt)
                if not sel.any():
                    continue
                dmask = mask[don[sel]]
                d_before = (dmask & before[tt]) != 0
                d_now = (dmask & bits(lambda x, f, tt=tt: x == tt)) != 0
                idx = np.flatnonzero(sel)
                dir_[idx[d_before]] = True
                unr[idx[~d_before & d_now]] = True
            directed += int(dir_.sum())
            unresolved += int((unr & ~dir_).sum())
            called |= dir_ | unr
        n_rec = int((new[e1] | new[e2]).sum())
        print(f"   events with a new recipient side: {n_rec:,} of {len(ev):,}")
        print(f"   ... and a donor seen first: {int(called.sum()):,} events "
              f"(directed {directed:,}, unresolved {unresolved:,} recipient sides)")
        if "refined" in ev.columns:
            ref = ev["refined"].astype(str).str.lower().isin({"true", "1"}).to_numpy()
            print(f"   ... of which refined: {int((called & ref).sum()):,} "
                  "(insitu.py then applies the lineage filter)")


if __name__ == "__main__":
    main()
