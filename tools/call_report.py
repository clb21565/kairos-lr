#!/usr/bin/env python3
"""One compact summary of a call directory, to paste into a report.

Covers what a rerun changes: junction classes (assess.junction_classes), the state table,
the in situ calls and their exclusions, and, with --pairs, the Brown et al. segments.
With --compare, every state is set against the same segment/observation in an earlier run.

    python tools/call_report.py --call-dir results/call_deep_derep \\
        --features results/detect/sbr_derep.features \\
        --compare results/call_deep_derep_preclass \\
        --pairs results/call_deep_derep/brown2024_pairs.tsv > report.txt
"""
import argparse
import os
import time
import sys

import numpy as np
import pandas as pd

STATES = ["present", "partial", "absent", "undetermined"]
SCODE = {s: i for i, s in enumerate(STATES)}


def sid(s):
    """SG0001234 -> 1234."""
    return s.str[2:].astype(np.int64)


def pct(n, tot):
    return f"{n:,} ({n / tot:.1%})" if tot else f"{n:,}"


def read_states(path, chunksize, cols):
    have = pd.read_csv(path, sep="\t", nrows=0).columns
    use = [c for c in cols if c in have]
    key = [c for c in ("group", "timepoint", "compartment", "sample") if c in have]
    for ch in pd.read_csv(path, sep="\t", usecols=list(dict.fromkeys(use + key)),
                          chunksize=chunksize, keep_default_na=False):
        yield ch, key


def state_vectors(path, chunksize):
    """{observation: int8 array over segment ids} of state codes, -1 where unseen."""
    out, nseg = {}, 0
    for ch, key in read_states(path, chunksize, ["segment_id", "state"]):
        i = sid(ch["segment_id"])
        nseg = max(nseg, int(i.max()) + 1)
        code = ch["state"].map(SCODE).fillna(-1).astype(np.int8).to_numpy()
        for obs, g in ch.groupby([ch[k] for k in key] if key else [pd.Series("all", ch.index)],
                                 sort=False):
            o = " ".join(map(str, obs if isinstance(obs, tuple) else (obs,)))
            a = out.setdefault(o, np.full(nseg, -1, np.int8))
            if len(a) < nseg:
                a = np.concatenate([a, np.full(nseg - len(a), -1, np.int8)])
                out[o] = a
            a[i[g.index].to_numpy()] = code[g.index - ch.index[0]]
    return {o: (np.concatenate([a, np.full(nseg - len(a), -1, np.int8)]) if len(a) < nseg else a)
            for o, a in out.items()}


def section(t):
    print(f"\n## {t}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--call-dir", required=True)
    ap.add_argument("--features", default="", help="results/detect/<name>.features (junction classes)")
    ap.add_argument("--compare", default="", help="an earlier call dir, same catalogue")
    ap.add_argument("--pairs", default="", help="brown2024_pairs.tsv from compare_pairs.py")
    ap.add_argument("--chunksize", type=int, default=5_000_000)
    args = ap.parse_args(argv)
    d = args.call_dir
    print(f"# {d}")

    # 1. junction classes
    if args.features:
        f = os.path.join(args.features, "junction_classes.tsv")
        if os.path.exists(f):
            cl = pd.read_csv(f, sep="\t", dtype={"bp_id": str})
            section(f"junction classes ({len(cl):,} breakpoints, "
                    f"{cl['junction_class'].nunique():,} classes)")
            for k, v in cl["status"].value_counts().items():
                print(f"   {k}: {pct(v, len(cl))}")
            sh = cl[cl["status"] != "unique"]
            if len(sh):
                q = sh["n_loci"].quantile([.5, .9, .99]).astype(int)
                print(f"   loci per shared/repeat breakpoint: median {q.iloc[0]}, "
                      f"p90 {q.iloc[1]}, p99 {q.iloc[2]}, max {int(sh['n_loci'].max())}")
                print(f"   contigs per class: max {int(sh['n_contigs'].max())}")
        else:
            print(f"\n(no {f})", file=sys.stderr)

    # 2. states
    st_path = os.path.join(d, "states.tsv")
    counts = {s: 0 for s in STATES}
    tot = helped = shared_rows = shared_present = 0
    by_shared = {s: 0 for s in STATES}
    for ch, _ in read_states(st_path, args.chunksize,
                             ["segment_id", "state", "n_span", "n_span_own", "n_span_class",
                              "junction_loci"]):
        tot += len(ch)
        for k, v in ch["state"].value_counts().items():
            counts[k] = counts.get(k, 0) + int(v)
        if "junction_loci" in ch:
            m = ch["junction_loci"] > 1
            shared_rows += int(m.sum())
            for k, v in ch.loc[m, "state"].value_counts().items():
                by_shared[k] = by_shared.get(k, 0) + int(v)
            # n_span_class vs n_span_own, not n_span: under pool n_span *is* the class count,
            # under block_absent it stays the segment's own, so comparing n_span would report
            # 0.0% for every mode but pool and look like the classes were never counted
            if "n_span_own" in ch and "n_span_class" in ch:
                helped += int((ch["n_span_class"] > ch["n_span_own"]).sum())
    section(f"states.tsv: {tot:,} segment x observation rows")
    for s in STATES:
        print(f"   {s}: {pct(counts.get(s, 0), tot)}")
    if shared_rows:
        print(f"   rows at a shared/repeat junction: {pct(shared_rows, tot)}"
              f"   of them " + ", ".join(f"{s} {by_shared.get(s, 0):,}" for s in STATES))
        print(f"   rows where the class count beats the segment's own reads: {pct(helped, tot)}")

    # 3. state changes against an earlier run
    if args.compare:
        a = state_vectors(os.path.join(args.compare, "states.tsv"), args.chunksize)
        b = state_vectors(st_path, args.chunksize)
        section(f"state changes vs {args.compare}")
        obs = [o for o in b if o in a]
        if not obs:
            print(f"   no shared observations ({sorted(a)[:3]} vs {sorted(b)[:3]})")
        for o in obs:
            x, y = a[o], b[o]
            n = min(len(x), len(y))
            x, y = x[:n], y[:n]
            m = (x >= 0) & (y >= 0) & (x != y)
            print(f"   {o}: {int(m.sum()):,} of {int(((x >= 0) & (y >= 0)).sum()):,} rows changed")
            for (i, j), v in pd.Series(list(zip(x[m], y[m]))).value_counts().head(8).items():
                print(f"      {STATES[i]} -> {STATES[j]}: {v:,}")

    # 4. in situ
    section("in situ")
    # the --seen variants are produced by a separate pass, so a re-run of call leaves them
    # behind untouched and they go on being read as if they were current. Say so loudly:
    # twice today a comparison was made against files a day older than the run.
    fresh = os.path.getmtime(os.path.join(d, "states.tsv")) \
        if os.path.exists(os.path.join(d, "states.tsv")) else 0
    stale = []
    for name in sorted(os.listdir(d)):
        if not name.startswith("insitu_"):
            continue
        p = os.path.join(d, name)
        t = pd.read_csv(p, sep="\t", keep_default_na=False, dtype=str)
        bits = []
        for c in ("reason", "tier", "lineage_relation", "direction"):
            if c in t.columns and len(t):
                bits.append(c + " " + ", ".join(f"{k} {v}" for k, v in t[c].value_counts().items()))
        old = fresh and os.path.getmtime(p) < fresh - 60
        if old:
            stale.append(name)
        print(f"   {name}: {len(t):,} rows" + ("; " + "; ".join(bits) if bits else "")
              + ("   <-- STALE, older than states.tsv" if old else ""))
        if name.startswith("insitu_events") and 0 < len(t) <= 20:
            keep = [c for c in ("event_id", "recipient_contig", "donor_contig", "date", "tier",
                                "lineage_relation", "recipient_junction_contigs",
                                "recipient_junction_discordant") if c in t.columns]
            print(t[keep].to_string(index=False, max_colwidth=28))

    if stale:
        print(f"\n   !! {len(stale)} file(s) predate this run and describe an earlier one:")
        for n in stale:
            print(f"      {n}  ({time.strftime('%Y-%m-%d %H:%M', time.localtime(os.path.getmtime(os.path.join(d, n))))})")
        print("      re-run the --seen variants before comparing them with anything above.")

    # 5. the paper's pairs
    if args.pairs and os.path.exists(args.pairs):
        p = pd.read_csv(args.pairs, sep="\t", keep_default_na=False, dtype=str)
        section(f"Brown et al. pairs ({args.pairs})")
        for c in ("outcome", "status", "stage", "call"):
            if c in p.columns:
                print(f"   {c}: " + ", ".join(f"{k} {v}" for k, v in p[c].value_counts().head(10).items()))
        if "mphA" in p.columns:
            m = p[pd.to_numeric(p["mphA"], errors="coerce") == 1]
            print(f"   mphA pairs: {len(m)}")
            cols = [c for c in m.columns if c not in ("annotation",)]
            print(m[cols].to_string(index=False, max_colwidth=22))
    return 0


if __name__ == "__main__":
    sys.exit(main())
