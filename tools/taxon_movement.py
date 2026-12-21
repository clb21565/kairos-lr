#!/usr/bin/env python3
"""
kairos taxon-movement | in situ events as movement between groups of organisms, not contigs

On a real catalogue most called events cannot be pinned to one receiving contig: the junction
sits at several loci and the reads cannot choose between them. `insitu.py --ambiguous-host
resolve` answers the weaker question instead -- which *kind* of organism received it -- by
taking the taxon every candidate carrying that junction agrees on
(`recipient_host_rank` / `recipient_host_taxon`).

This aggregates those events into the claim they actually support: an element moving from one
group of organisms into another, counted at one rank.

  <out>.tsv   one row per donor taxon -> recipient taxon edge: events, distinct contig pairs,
              distinct recipient contigs, how many events were placed by the contig's own
              lineage and how many only by consensus, tiers, directions, the timepoints, and
              the median junction reads behind them
  <out>.txt   how much of the set could be placed at all, the edges largest first, and which
              of them cross a taxon boundary rather than staying inside one

Placing a recipient, in order: the contig's own lineage at --rank; failing that the consensus
taxon from resolve, climbed to --rank through --taxonomy when the agreement ran deeper. The
`source` columns say which was used, because an edge built from consensus is a claim about a
group, not about a contig.

ASYMMETRY, deliberate and worth stating when the table is read: `resolve` names a host for the
recipient side only. A donor is placed by its own contig lineage or not at all, so donor-side
`unplaced` is a limit of this table, not evidence that the donor is unusual.

    python tools/taxon_movement.py \\
        --events results/call_deep_greedy_pr/insitu_events.tsv \\
        --taxonomy results/detect/sbr_greedy.assignRes2.tsv \\
        --rank p --out results/call_deep_greedy_pr/taxon_movement
"""

import argparse
import os
import sys
from collections import Counter, defaultdict

import pandas as pd

RANKS = ["d", "p", "c", "o", "f", "g", "s"]
RANK_NAME = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family",
             "g": "genus", "s": "species"}
UNPLACED = "(unplaced)"


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--events", required=True, help="insitu_events.tsv (ideally from a resolve run)")
    p.add_argument("--taxonomy", default="",
                   help="assignRes2.tsv: lets a consensus taxon deeper than --rank be climbed to it")
    p.add_argument("--rank", choices=RANKS, default="p",
                   help="the rank the movement is counted at (d is every bacterium, so useless)")
    p.add_argument("--min-assigned", type=int, default=2,
                   help="classified candidate contigs a consensus needs before it counts as one. "
                        "With 1, a class of a single classified contig 'agrees' with itself and "
                        "the taxon is just that contig's lineage under another name")
    p.add_argument("--min-reads", type=int, default=2,
                   help="call.min_reads of the run: an event whose prev_lam is below it was "
                        "compared against an absence nobody could have detected")
    p.add_argument("--out", required=True, help="prefix: writes <out>.tsv and <out>.txt")
    return p.parse_args(argv)


def split_lineage(s):
    """The events file writes a lineage as d;p;c;o;f;g;s, or empty when unclassified."""
    if not s or pd.isna(s):
        return [""] * len(RANKS)
    parts = str(s).split(";")
    return (parts + [""] * len(RANKS))[:len(RANKS)]


def ancestors(path):
    """(name, rank index) -> the lineage it sits in, from the contig taxonomy.

    A consensus taxon is written as one name at the deepest agreed rank. To count movement at a
    shallower rank that name has to be climbed, which needs a table that knows its parents."""
    if not path:
        return {}
    seen = defaultdict(Counter)
    tax = pd.read_csv(path, sep="\t", header=None)
    for lineage in tax[tax.columns[-1]]:
        parts = [] if pd.isna(lineage) else str(lineage).split(";")
        ranked = {x[0]: x[2:] for x in parts if len(x) > 2 and x[1] == "_" and x[0] in RANKS}
        names = [ranked.get(r, "") for r in RANKS]
        for i, n in enumerate(names):
            if n:
                seen[(n, i)][tuple(names)] += 1
    # a name can appear under more than one lineage in a noisy table: take the commonest
    return {k: list(v.most_common(1)[0][0]) for k, v in seen.items()}


def place(lineage, host_taxon, host_rank, want, anc, n_assigned=None, min_assigned=1):
    """(name at `want`, how it was placed) for one side of an event.

    A consensus over fewer than min_assigned classified candidates is not agreement between
    contigs: with one, the "taxon every candidate agrees on" is that contig's own lineage
    relabelled, and counting it as a consensus placement would dress a single unnamed contig up
    as a group claim. Those come back as consensus_weak, so they are visible rather than silently
    merged into the unplaced pile."""
    i = RANKS.index(want)
    own = split_lineage(lineage)
    if own[i]:
        return own[i], "contig"
    if host_taxon and host_rank in RANKS:
        if n_assigned is not None and n_assigned < min_assigned:
            return UNPLACED, "consensus_weak"
        j = RANKS.index(host_rank)
        if j == i:
            return host_taxon, "consensus"
        if j > i:                       # agreed deeper than asked: climb through the table
            full = anc.get((host_taxon, j))
            if full and full[i]:
                return full[i], "consensus"
        # agreed shallower than asked: it cannot answer at this rank
    return UNPLACED, "unplaced"


def num(s):
    return pd.to_numeric(s, errors="coerce")


def build(ev, args):
    anc = ancestors(args.taxonomy)
    get = lambda r, c: getattr(r, c, "") if hasattr(r, c) else ""
    one = lambda v: num(pd.Series([v])).iloc[0]
    rows = []
    for e in ev.itertuples(index=False):
        nass = get(e, "recipient_host_assigned")
        rec, rec_src = place(get(e, "recipient_lineage"), get(e, "recipient_host_taxon"),
                             get(e, "recipient_host_rank"), args.rank, anc,
                             None if nass == "" else one(nass), args.min_assigned)
        # resolve never names a donor host: the donor stands on its own contig's lineage
        don, don_src = place(get(e, "donor_lineage"), "", "", args.rank, anc)
        rec_lin, don_lin = get(e, "recipient_lineage"), get(e, "donor_lineage")
        prev_lam = one(get(e, "prev_lam"))
        rows.append({"event_id": get(e, "event_id"), "timepoint": get(e, "timepoint"),
                     "tier": get(e, "tier"), "direction": get(e, "direction"),
                     "donor_taxon": don, "donor_source": don_src,
                     "recipient_taxon": rec, "recipient_source": rec_src,
                     "recipient_contig": get(e, "recipient_contig"),
                     "donor_contig": get(e, "donor_contig"),
                     "recipient_reads": one(get(e, "recipient_reads")),
                     "lineage_relation": get(e, "lineage_relation"),
                     # the two contigs are classified identically as far as both go: whatever
                     # else this event is, it is not movement between two named groups
                     "same_lineage": bool(rec_lin) and rec_lin == don_lin,
                     "prev_state": get(e, "prev_state"), "prev_lam": prev_lam,
                     "prev_p_miss": one(get(e, "prev_p_miss")),
                     "powered": bool(pd.notna(prev_lam) and prev_lam >= args.min_reads),
                     "host_assigned": "" if nass == "" else one(nass)})
    return pd.DataFrame(rows)


def edges(ev_t):
    out = []
    for (don, rec), g in ev_t.groupby(["donor_taxon", "recipient_taxon"]):
        out.append({
            "donor_taxon": don, "recipient_taxon": rec,
            "crosses_taxon": don != rec and UNPLACED not in (don, rec),
            "events": len(g),
            "contig_pairs": g[["recipient_contig", "donor_contig"]].drop_duplicates().shape[0],
            "recipient_contigs": g["recipient_contig"].nunique(),
            "by_contig_lineage": int((g["recipient_source"] == "contig").sum()),
            "by_consensus": int((g["recipient_source"] == "consensus").sum()),
            "tier_A": int((g["tier"] == "A").sum()),
            "directed": int((g["direction"] == "directed").sum()),
            "timepoints": ",".join(sorted(set(g["timepoint"]))),
            "median_reads": g["recipient_reads"].median(),
            # how much of the edge is evidence rather than arithmetic
            "powered": int(g["powered"].sum()),
            "prev_undetermined": int((g["prev_state"] == "undetermined").sum()),
            "median_prev_lam": g["prev_lam"].median(),
            "same_lineage": int(g["same_lineage"].sum()),
            "relation_discordant": int((g["lineage_relation"] == "discordant").sum()),
            "relation_unresolved": int((g["lineage_relation"] == "unresolved").sum()),
        })
    d = pd.DataFrame(out)
    if len(d):
        d = d.sort_values(["crosses_taxon", "events"], ascending=[False, False])
    return d


def plural(n, word):
    return f"{n} {word}" + ("" if n == 1 else "s")


def summarise(ev_t, d, args):
    n = len(ev_t)
    r = RANK_NAME[args.rank]
    L = [f"{n} in situ events as movement between groups of organisms, counted at {r}", ""]
    if not n:
        return "\n".join(L + ["nothing to describe"])

    for side in ("recipient", "donor"):
        c = Counter(ev_t[f"{side}_source"])
        L.append(f"{side.capitalize()} placed at {r}: "
                 f"{c['contig'] + c['consensus']} of {n} "
                 f"({c['contig']} by the contig's own lineage, {c['consensus']} only by consensus); "
                 f"{c['unplaced']} unplaced"
                 + (f", {c['consensus_weak']} refused as a consensus over fewer than "
                    f"{args.min_assigned} classified candidates" if c["consensus_weak"] else ""))
    L.append("    resolve names a host for the recipient side only, so donor-side unplaced is a")
    L.append("    limit of this table, not a finding about the donors.")
    L.append("")

    # Whether the events are evidence at all, before any taxon is attached to them
    powered = int(ev_t["powered"].sum())
    undet = int((ev_t["prev_state"] == "undetermined").sum())
    lam = ev_t["prev_lam"].dropna()
    L.append(f"BEFORE READING ANY EDGE: {powered} of {n} events were compared against an "
             f"absence that could have been detected")
    L.append(f"    (prev_lam >= {args.min_reads}; median prev_lam "
             f"{lam.median():.2f} over {len(lam)} events with one). {undet} have prev_state "
             f"undetermined,")
    L.append(f"    which means nobody could tell whether the segment was there before, so "
             f"'new now' is not established for them.")
    same = int(ev_t["same_lineage"].sum())
    if same:
        L.append(f"    {same} of {n} events have recipient and donor classified IDENTICALLY as "
                 f"far as both go.")
        L.append(f"    Those cannot support movement between two groups whatever this table "
                 f"says: check that the")
        L.append(f"    events file came from a run with call.lineage_filter discordant, not "
                 f"not_same or sequence.")
    L.append("")

    both = d[d["crosses_taxon"]]
    within = d[(d["donor_taxon"] == d["recipient_taxon"]) & (d["donor_taxon"] != UNPLACED)]
    L.append(f"Edges with both ends placed: {len(both)} crossing a {r} boundary "
             f"({plural(int(both['events'].sum()), 'event')}), {len(within)} staying inside one "
             f"({plural(int(within['events'].sum()), 'event')})")
    L.append("")
    if len(both):
        L.append(f"Movement across a {r} boundary, largest first:")
        for e in both.itertuples(index=False):
            L.append(f"    {e.donor_taxon} -> {e.recipient_taxon}")
            L.append(f"        {plural(e.events, 'event')}, {plural(e.contig_pairs, 'contig pair')}, "
                     f"{e.recipient_contigs} recipient contigs; "
                     f"{e.by_consensus} placed only by consensus; tier A {e.tier_A}; "
                     f"directed {e.directed}; {e.timepoints}")
            L.append(f"        powered {e.powered} of {e.events} "
                     f"(median prev_lam {e.median_prev_lam:.2f}, "
                     f"{e.prev_undetermined} with prev_state undetermined); "
                     f"lineages discordant {e.relation_discordant}, unresolved "
                     f"{e.relation_unresolved}")
            if not e.powered:
                L.append(f"        ^ no event on this edge had a detectable absence before it: "
                         f"it is a hypothesis, not evidence of movement.")
    else:
        L.append(f"No edge has both ends placed at {r}: nothing to say about movement between "
                 f"groups at this rank. Try a shallower --rank, or a run with "
                 f"--ambiguous-host resolve.")
    L.append("")
    if len(within):
        L.append(f"Inside one {r} (the same group at both ends -- an element circulating, not "
                 f"crossing):")
        for e in within.itertuples(index=False):
            L.append(f"    {e.donor_taxon}: {plural(e.events, 'event')}, "
                     f"{plural(e.contig_pairs, 'contig pair')}")
        L.append("")

    L.append("An edge counts events, which are contig pairs sharing a segment; several events "
             "may carry one element,")
    L.append("so read contig_pairs and recipient_contigs beside events before calling an edge "
             "well supported.")
    return "\n".join(L)


def main(argv=None):
    args = parse_args(argv)
    ev = pd.read_csv(args.events, sep="\t", dtype=str, keep_default_na=False)
    if "recipient_host_taxon" not in ev.columns:
        print("note: no recipient_host_taxon column -- this run was not made with "
              "--ambiguous-host resolve, so recipients rest on their contigs' own lineages",
              file=sys.stderr)
    ev_t = build(ev, args)
    d = edges(ev_t)
    d.to_csv(args.out + ".tsv", sep="\t", index=False)
    ev_t.to_csv(args.out + ".events.tsv", sep="\t", index=False)
    text = summarise(ev_t, d, args)
    with open(args.out + ".txt", "w") as fh:
        fh.write(text + "\n")
    print(text)
    print(f"\nwrote {args.out}.tsv ({len(d)} edges), {args.out}.events.tsv and {args.out}.txt",
          file=sys.stderr)


if __name__ == "__main__":
    main()
