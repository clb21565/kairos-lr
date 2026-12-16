#!/usr/bin/env python3
"""Which other catalogue contigs carry a segment's junction, and what kairos-lr made of them.

Follows up tools/junction_kmers.py: a junction whose k-mers also occur in other catalogue contigs
loses its reads to those contigs. For the flagged segments (default: flag.txt in --jk-dir) this
finds every catalogue contig carrying a junction k-mer, places the junction on it (position and
strand from the k-mer offsets), and reports per (segment, breakpoint, contig):

  hits / junction_pos / strand   junction k-mers found, inferred junction coordinate, + or -
  element_dir                    which way the shared element runs from the junction on that
                                 contig (+1 towards higher coordinates), so two copies can be
                                 compared: same element_dir and strand = same host-element boundary
  segment / segment_end          a kairos-lr segment of that contig with an end within --tol bp of
                                 the junction (none: no event placed a breakpoint there)
  states                         that segment's state per observation (state:n_span)
  event_with_anchor              the segment has an event with a segment on --anchor (e.g. the
                                 mphA contig), i.e. it is itself an alternative partner
  lineage / relation_to_query    GTDB lineage (--taxonomy) and its relation to the queried
                                 contig's (same / discordant at rank / unresolved)

Rows with contig == query contig are the queried segment itself, for comparison. Also accounts
for flagged segments that have no junction k-mers at all (why they fell out of junction_kmers).

    python tools/shared_junctions.py --jk-dir results/call_deep_derep/junction_kmers \\
        --call-dir results/call_deep_derep --fasta results/detect/sbr_derep.fa \\
        --taxonomy results/detect/sbr_derep.assignRes2.tsv --anchor 146_TBBIJ6883B_HS \\
        --out results/call_deep_derep/junction_kmers/shared_partners.tsv
"""
import argparse
import collections
import os
import statistics
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from insitu import RANKS, lineage_relation, read_lineages  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from junction_kmers import rc, read_fasta_subset  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--jk-dir", required=True, help="junction_kmers output dir (patterns.tsv, catalogue.tsv)")
    p.add_argument("--call-dir", required=True, help="segments.tsv, states.tsv, event_segments.tsv")
    p.add_argument("--fasta", required=True, help="the catalogue the segments refer to")
    p.add_argument("--ids", default="", help="segment_ids to follow (default: <jk-dir>/flag.txt)")
    p.add_argument("--taxonomy", default="", help="mmseqs assignRes2.tsv (--tax-lineage 1), optional")
    p.add_argument("--anchor", default="", help="contig to test events against (e.g. the mphA contig)")
    p.add_argument("--k", type=int, default=31)
    p.add_argument("--min-side", type=int, default=12, help="as used by junction_kmers make")
    p.add_argument("--tol", type=int, default=50, help="bp between junction and a segment end")
    p.add_argument("--out", required=True)
    return p.parse_args(argv)


def junction_offsets(seq, pos, k, m):
    """k-mer -> (offset of the junction inside the k-mer, strand) for both strands."""
    out = {}
    for i in range(max(0, pos - k + m), pos - m + 1):
        km = seq[i:i + k]
        if len(km) != k or "N" in km:
            continue
        off = pos - i                      # junction lies between km[off-1] and km[off]
        out[km] = (off, "+")
        out[rc(km)] = (k - off, "-")       # same junction, read on the other strand
    return out


def place(seq, offsets, k):
    """Hits of the junction k-mers in seq -> (n hits, junction position, strand) per strand."""
    by = collections.defaultdict(list)
    for j in range(len(seq) - k + 1):
        h = offsets.get(seq[j:j + k])
        if h:
            by[h[1]].append(j + h[0])
    return [(len(v), int(statistics.median(v)), s) for s, v in by.items()]


def main(argv=None):
    a = parse_args(argv)
    ids_path = a.ids or os.path.join(a.jk_dir, "flag.txt")
    ids = [l.split()[0] for l in open(ids_path) if l.strip()]
    seg = pd.read_csv(os.path.join(a.call_dir, "segments.tsv"), sep="\t", dtype=str, keep_default_na=False)
    seg_by_id = seg.set_index("segment_id")
    pat = pd.read_csv(os.path.join(a.jk_dir, "patterns.tsv"), sep="\t", dtype=str)
    pat = pat[pat["kind"] == "junction"]

    # flagged segments without junction k-mers: why
    print(f"{len(ids)} segments followed")
    have = set(pat["segment_id"])
    why = collections.Counter()
    for s in ids:
        if s in have:
            why["has junction k-mers"] += 1
        elif s not in seg_by_id.index:
            why["not in segments.tsv"] += 1
        elif not (seg_by_id.at[s, "bp_left"] or seg_by_id.at[s, "bp_right"]):
            why["no breakpoint (segment = whole contig or both ends capped)"] += 1
        else:
            why["breakpoint(s), but every k-mer shared with another breakpoint (dropped)"] += 1
    for r, n in why.most_common():
        print(f"  {n:>4}  {r}")

    # candidate contigs: the queried contigs + every contig catalogue.tsv saw a junction k-mer in
    cat = pd.read_csv(os.path.join(a.jk_dir, "catalogue.tsv"), sep="\t", dtype=str)
    cat = cat[(cat["kind"] == "junction") & cat["segment_id"].isin(ids)]
    if cat["labels"].fillna("").str.endswith("...").any():
        print("warning: catalogue.tsv labels were truncated at 20 contigs for some breakpoints; "
              "contigs beyond those are not followed", file=sys.stderr)
    query = {s: seg_by_id.at[s, "contig"] for s in ids if s in seg_by_id.index and s in have}
    names = set(query.values()) | {x for l in cat["labels"].dropna() for x in l.split(",") if x and x != "..."}
    if a.anchor:
        names.add(a.anchor)
    sys.stderr.write(f"reading {len(names)} contigs from {a.fasta}\n")
    seqs = read_fasta_subset(a.fasta, names)

    # segment ends per contig, states per segment, events per segment
    ends = collections.defaultdict(list)
    for r in seg.itertuples():
        if r.bp_left:
            ends[r.contig].append((int(r.shared_start), r.segment_id, "left", -1))
        if r.bp_right:
            ends[r.contig].append((int(r.shared_end), r.segment_id, "right", +1))
    st = pd.read_csv(os.path.join(a.call_dir, "states.tsv"), sep="\t", dtype=str,
                     usecols=lambda c: c in {"segment_id", "timepoint", "compartment", "state", "n_span"})
    st = st.sort_values(["timepoint", "compartment"])
    states = {s: "; ".join(f"{r.timepoint} {r.compartment}:{r.state}({float(r.n_span or 0):.0f})"
                           for r in g.itertuples()) for s, g in st.groupby("segment_id")}
    ev = pd.read_csv(os.path.join(a.call_dir, "event_segments.tsv"), sep="\t", dtype=str)
    partners = collections.defaultdict(set)
    for s1, s2 in zip(ev["segment_1"], ev["segment_2"]):
        partners[s1].add(s2)
        partners[s2].add(s1)
    anchor_segs = set(seg.loc[seg["contig"] == a.anchor, "segment_id"]) if a.anchor else set()
    lin = read_lineages(a.taxonomy) if a.taxonomy else {}

    def fmt(x):
        return ";".join(f"{r}__{n}" for r, n in zip(RANKS, x) if n) if x else ""

    rows = []
    for s, qcontig in query.items():
        q = seg_by_id.loc[s]
        qseq = seqs.get(qcontig, "")
        for side, pos, host_dir in (("left", q["shared_start"], -1), ("right", q["shared_end"], +1)):
            if not q[f"bp_{side}"]:
                continue
            offs = junction_offsets(qseq, int(pos), a.k, a.min_side)
            for contig, cseq in seqs.items():
                for nhit, jpos, strand in place(cseq, offs, a.k):
                    # element runs opposite the host; a '-' placement flips it
                    edir = -host_dir if strand == "+" else host_dir
                    near = [e for e in ends.get(contig, ()) if abs(e[0] - jpos) <= a.tol]
                    near.sort(key=lambda e: abs(e[0] - jpos))
                    sid = near[0][1] if near else ""
                    rel = ""
                    if lin.get(contig) and lin.get(qcontig):
                        r, drank, _ = lineage_relation(lin[qcontig], lin[contig])
                        rel = f"{r}@{drank}" if drank else r
                    rows.append(dict(
                        query_segment=s, query_contig=qcontig, breakpoint=q[f"bp_{side}"], side=side,
                        contig=contig, is_query=contig == qcontig, contig_len=len(cseq), hits=nhit,
                        junction_pos=jpos, strand=strand, element_dir=edir,
                        segment=sid, segment_end=near[0][2] if near else "",
                        n_segments_near=len(near),
                        event_with_anchor=bool(sid and partners[sid] & anchor_segs),
                        event_with_query=bool(sid and s in partners[sid]),
                        states=states.get(sid, ""),
                        lineage=fmt(lin.get(contig)), relation_to_query=rel))
    out = pd.DataFrame(rows)
    if out.empty:
        sys.exit("shared_junctions: no junction k-mer placed on any contig")
    out = out.sort_values(["query_segment", "side", "is_query", "hits"], ascending=[True, True, False, False])
    out.to_csv(a.out, sep="\t", index=False)

    # summary per queried breakpoint
    print(f"\nwrote {a.out}: {len(out)} rows")
    print(f"{'segment':<11}{'side':<6}{'query contig':<26}{'others':>7}{'w/ seg':>8}{'present':>8}"
          f"{'~anchor':>8}  relation of others to query")
    for (s, side), g in out.groupby(["query_segment", "side"], sort=False):
        o = g[~g["is_query"]]
        pres = o["states"].str.contains(":present").sum()
        rel = collections.Counter(o["relation_to_query"].replace("", "n/a"))
        print(f"{s:<11}{side:<6}{query[s]:<26}{len(o):>7}{(o['segment'] != '').sum():>8}{pres:>8}"
              f"{int(o['event_with_anchor'].sum()):>8}  "
              + ", ".join(f"{k} {v}" for k, v in rel.most_common()))
    if lin:
        o = out[~out["is_query"]].drop_duplicates("contig")
        print("\nother contigs by lineage (to family):")
        fam = o["lineage"].map(lambda x: ";".join(x.split(";")[:5]) or "unclassified")
        for f, n in fam.value_counts().items():
            print(f"  {n:>4}  {f}")


if __name__ == "__main__":
    main()
