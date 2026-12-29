#!/usr/bin/env python3
"""
kairos cmp-verdicts | both calls' verdict for every segment in a contig_tracks bundle

A bundle built with --compare-call-dir carries each segment's verdict under two call dirs. This
prints them side by side with the detail line, which says whether the evidence behind a verdict is
the segment's own or its junction class's -- the thing that decides whether a candidate belongs to
the contig or to any locus sharing its junction.

  python tools/cmp_verdicts.py mpha_tracks_cmp.json
  python tools/cmp_verdicts.py mpha_tracks_cmp.json --differs-only --brief
  python tools/cmp_verdicts.py mpha_tracks_cmp.json --reason "gates pass"
"""
import argparse
import collections
import json
import sys


def rows(bundle):
    return [(c["contig"], s) for c in bundle["contigs"]
            for s in c["segments"] if s.get("segment_id")]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("bundle")
    p.add_argument("--differs-only", action="store_true",
                   help="only rows where the two calls disagree")
    p.add_argument("--reason", default="",
                   help="only rows whose reason, under either call, contains this text")
    p.add_argument("--brief", action="store_true", help="reasons only, no detail lines")
    p.add_argument("--labels", default="A,B",
                   help="what to call the two call dirs, e.g. pool,strict")
    args = p.parse_args(argv)

    b = json.load(open(args.bundle))
    if not b["meta"].get("compare_call_dir"):
        sys.exit(f"{args.bundle} was built from one call dir; rebuild with --compare-call-dir")
    la, lb = (args.labels.split(",") + ["B"])[:2]
    w = max(len(la), len(lb))
    print(f"{la:>{w}} = {b['meta']['call_dir']}\n{lb:>{w}} = {b['meta']['compare_call_dir']}\n")

    shown = 0
    for contig, s in rows(b):
        va, vb = s.get("verdict") or {}, s.get("verdict_cmp") or {}
        if args.differs_only and not s.get("cmp_differs"):
            continue
        if args.reason and args.reason not in (va.get("reason", "") + vb.get("reason", "")):
            continue
        shown += 1
        print(f'{contig} {s["segment_id"]} {s["event_id"]}')
        for tag, v in ((la, va), (lb, vb)):
            print(f'  {tag:>{w}}: {v.get("reason", "-")}')
            if v.get("detail") and not args.brief:
                print(f'  {"":>{w}}  {v["detail"]}')

    all_rows = rows(b)
    for tag, key in ((la, "verdict"), (lb, "verdict_cmp")):
        c = collections.Counter((s.get(key) or {}).get("reason", "-") for _, s in all_rows)
        print(f'\n{tag}:')
        for k, v in c.most_common():
            print(f'  {v:>3}  {k}')
    n = sum(1 for _, s in all_rows if s.get("cmp_differs"))
    print(f'\n{n} of {len(all_rows)} rows differ between the two calls'
          + (f' ({shown} printed)' if shown != len(all_rows) else ''))


if __name__ == "__main__":
    main()
