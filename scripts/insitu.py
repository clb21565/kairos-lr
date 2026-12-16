#!/usr/bin/env python3
"""
kairos in situ | HGT events that happened within the sampled system, ordered in time

Port of get_isHGTs_weekly() (CIWARS influent/effluent study) to segment states from
detect_state.py. "Present" is detect_state's strict call: every boundary of the region has
junction reads and the host contig's own sequence is detected. Only present counts: partial
evidence (some junction reads, but not the full region + contig) neither makes a contig "seen
before" nor a recipient or donor; it only lowers the tier. (Counting partial as seen lost real
events near the detection limit: one boundary short of k reads at the transfer timepoint
blocked the call at every later timepoint.) For each event (two contigs sharing a segment),
each contig is tried as the recipient. Within a group, at timepoint t:

  1. Recipient new: its segment is present in an observed compartment f at t, was not present in
     any prior compartment at an earlier timepoint, and is not present at t in any other prior
     compartment (<=: rules out same-day import, e.g. influent -> effluent). t must have an
     earlier observation (nothing is "new" at the first timepoint).
  2. Donor first: the other contig's segment was present in a prior compartment at an earlier
     timepoint (<: this is what gives the direction). If instead it is first present at t,
     the event is kept with direction "unresolved".
  3. Tier: A if, at the previous timepoint, the recipient's segment was confidently absent
     (detect_state "absent") in a prior compartment and partial in none; B if it was partial
     (some junction reads: an earlier carrier below the full evidence), only undetermined
     (could be immigration or below detection) or not observed there.
  4. Persistence: whether the segment is still present in an observed compartment at the next
     timepoint (yes / partial / no / undetermined / NA).
  5. Segment ends (--unrefined): build_features could not align some region pairs (events.tsv
     refined False) and kept the ORF ends, which usually lie inside the shared sequence, so
     junction reads there prove nothing. exclude (default) moves those events to --excluded
     (reason unrefined); keep calls them like the rest. Every event reports refined, and
     recipient_capped / donor_capped (segment end on the alignment window edge: L, R or LR).
  6. Lineage (--contig-taxonomy): HGT is between lineages, so events whose two contigs have the
     same lineage are never reported. --lineage-filter discordant (default) keeps only events
     whose contigs are classified and differ at some rank; not_same also keeps events whose
     lineages cannot be compared (unclassified, or identical as far as both go); none keeps all.
     Removed events go to --excluded with the reason.
  7. Shared junctions (--junction-classes, --junction-loci from junction_classes.py): a junction
     sequence found at several catalogue loci is counted for all of them together, so "present"
     says the junction is in the sample, not which host carries it. recipient_junction_contigs /
     donor_junction_contigs count the other contigs carrying a junction of that side's segment;
     *_junction_discordant counts those whose lineage is discordant with the side's own contig
     (needs --contig-taxonomy); *_junction_repeat is True when a class was too repetitive to
     list completely. --ambiguous-host exclude (default) moves events whose recipient junction
     is also carried by a discordant lineage, or is a repeat, to --excluded (reason
     ambiguous_host): the transfer cannot be placed in a host. keep reports them. resolve
     (default) instead names the taxon the candidate hosts agree on -- contigs that disagree
     about which one often agree about what organism -- and keeps the event when that reaches
     --host-min-rank, recording it in recipient_host_rank/_taxon. On the SBR deep catalogue
     61% of shared junctions agree at phylum or deeper, so excluding them outright discards
     most of what is still answerable.

Per-sample states (detect_state --pool sample) have several rows per segment, timepoint and
compartment. They are combined before the rules above, without summing any counts: the cell
takes the strongest state of its samples, present > partial > absent > undetermined, and the
values of that sample (most junction reads on ties). So the cell is present if any one library
shows the full region and contig, and absent if no library has k junction reads and at least
one library is deep enough to rule the segment out. `samples_present` counts the
libraries that call the recipient present at t. With pooled states there is one row per cell
and nothing changes.

--seen changes what counts as present, everywhere above (recipient new, donor first, tier,
persistence), for comparison with looser rules (tools/call_funnel.py reports the same three):
  present  (default) detect_state's strict call, as described above
  partial  partial counts as present too (some junction reads)
  window   the original kairos assess rule: the segment's contig passes the breakpoint-window
           test (contig_window_pass); rows that are present but fail it count as partial
The state column of the output then follows that rule.

Timepoints are ordered numerically if they are all numbers, else as dates if they all parse,
else as text. Observed and prior compartments come from --observed / --prior (default: all).
"""

import argparse
import os
import sys

import pandas as pd

RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="In situ HGT calls from segment states.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--states", required=True, help="states.tsv from detect_state.py")
    parser.add_argument("--segments", required=True, help="segments.tsv from detect_state.py")
    parser.add_argument("--event-segments", required=True, help="event_segments.tsv from detect_state.py")
    parser.add_argument("--order-by", choices=["timepoint", "compartment"], default="timepoint",
                        help="what puts one observation before another. timepoint (default): the "
                             "usual in situ question, did this appear over time. compartment: "
                             "there is no time series, so the compartments themselves are the "
                             "order -- did this element arrive in a compartment's organisms "
                             "having been in another's. Use for a paired influent/sludge design: "
                             "--order-by compartment --prior INF --observed AS. The claim is then "
                             "spatial, not temporal: a hypothesis about where an element came "
                             "from, not evidence that it moved during an interval")
    parser.add_argument("--compartment-order", default="",
                        help="with --order-by compartment, the compartments earliest first, "
                             "comma separated (default: the --prior ones, then the rest)")
    parser.add_argument("--observed", default="",
                        help="comma-separated compartments in which recipients are looked for (default: all)")
    parser.add_argument("--prior", default="",
                        help="comma-separated compartments that count as having seen a contig (default: all)")
    parser.add_argument("--contig-taxonomy", default="",
                        help="mmseqs taxonomy TSV for the catalogue contigs (assignRes2.tsv), optional")
    parser.add_argument("--lineage-filter",
                        choices=["discordant", "not_same", "sequence", "none"], default="discordant",
                        help="which events to keep by lineage relation (needs --contig-taxonomy); "
                             "sequence also keeps pairs whose lineages cannot be compared, when "
                             "the sequence says they share only their regions (needs --catalogue)")
    parser.add_argument("--catalogue", default="",
                        help="the catalogue the events were called on; adds excess_ratio and "
                             "drops events whose two contigs share more than their regions")
    parser.add_argument("--max-excess", type=float, default=2.0,
                        help="excess_ratio above this means the pair shares a genome, not an "
                             "element, and the event is excluded (reason shares_genome)")
    parser.add_argument("--overlap-k", type=int, default=31,
                        help="k for the shared-sequence measure")
    parser.add_argument("--unrefined", choices=["exclude", "keep"], default="exclude",
                        help="events whose segment ends were not placed by alignment (refined False)")
    parser.add_argument("--seen", choices=["present", "partial", "window"], default="present",
                        help="what counts as present (see the module docstring)")
    parser.add_argument("--junction-classes", default="", help="junction_classes.tsv (junction_classes.py)")
    parser.add_argument("--junction-loci", default="", help="junction_loci.tsv (junction_classes.py)")
    parser.add_argument("--host-min-rank", choices=RANKS, default="p",
                        help="for --ambiguous-host resolve: shallowest rank that still counts "
                             "as placing the transfer in a host (d is every bacterium, so useless)")
    parser.add_argument("--ambiguous-host", choices=["exclude", "keep", "resolve"], default="resolve",
                        help="events whose recipient junction is shared with a discordant lineage")
    parser.add_argument("--out", required=True, help="insitu_events.tsv")
    parser.add_argument("--excluded", default="",
                        help="events removed by the unrefined or lineage filter, with the reason")
    return parser.parse_args(argv)


RANK = {"present": 0, "partial": 1, "absent": 2, "undetermined": 3}


def combine_samples(st):
    """One row per (group, timepoint, compartment, segment): the strongest per-sample state."""
    if "samples" not in st.columns:
        st = st.assign(samples="")
    key = ["group", "timepoint", "compartment", "segment_id"]
    st = st.assign(_rank=st["state"].map(RANK).fillna(3), _n=-st["n"].fillna(0))
    n_present = (st["state"] == "present").groupby([st[k] for k in key]).sum().rename("samples_present")
    best = st.sort_values(key + ["_rank", "_n"], kind="stable").drop_duplicates(key)
    best = best.merge(n_present.reset_index(), on=key)
    return best.drop(columns=["_rank", "_n"])


def apply_seen(c, seen):
    """Rewrite the state column for --seen partial / window (see the module docstring)."""
    if seen == "partial":
        c.loc[c["state"] == "partial", "state"] = "present"
    elif seen == "window":
        w = c["contig_window_pass"].astype(str).str.lower().isin({"true", "1"})
        c.loc[(c["state"] == "present") & ~w, "state"] = "partial"
        c.loc[w, "state"] = "present"
    return c


def read_states(path, chunksize=2_000_000, seen="present"):
    """states.tsv -> (state rows of segments present in at least one row, every observation).

    Every lookup in call_group is on a segment that is present somewhere (a recipient must turn
    present, a donor must be present), so other segments are dropped before combine_samples; with a
    real catalogue states.tsv has millions of segments x observations. Times and compartments come
    from all observations, not only those with a present segment."""
    dtype = {"group": str, "timepoint": str, "compartment": str}
    opts = dict(sep="\t", dtype=dtype, keep_default_na=False, na_values=[""])
    obs_key = ["group", "timepoint", "compartment"]
    present, obs = set(), []
    cols = obs_key + ["segment_id", "state"] + (["contig_window_pass"] if seen == "window" else [])
    if seen == "window":
        header = pd.read_csv(path, sep="\t", nrows=0).columns
        if "contig_window_pass" not in header:
            sys.exit("--seen window: states.tsv has no contig_window_pass column (rerun detect_state)")
    for c in pd.read_csv(path, usecols=cols, chunksize=chunksize, **opts):
        c = apply_seen(c, seen)
        present.update(c.loc[c["state"] == "present", "segment_id"])
        obs.append(c[obs_key].drop_duplicates())
    obs = pd.concat(obs).drop_duplicates()
    obs[["group", "compartment"]] = obs[["group", "compartment"]].fillna("")
    obs = obs.drop_duplicates().reset_index(drop=True)
    st = pd.concat([apply_seen(c[c["segment_id"].isin(present)].copy(), seen)
                    for c in pd.read_csv(path, chunksize=chunksize, **opts)], ignore_index=True)
    st[["group", "compartment"]] = st[["group", "compartment"]].fillna("")
    return combine_samples(st), obs


def time_order(values):
    """Map each timepoint label to its rank."""
    vals = pd.Series(sorted(set(values)))
    num = pd.to_numeric(vals, errors="coerce")
    if num.notna().all():
        key = num
    else:
        dates = pd.to_datetime(vals, errors="coerce")
        key = dates if dates.notna().all() else vals
    order = vals.iloc[key.argsort(kind="stable").values].tolist()
    return {v: i for i, v in enumerate(order)}


def _overlap_module():
    """tools/event_contig_overlap.py, loaded lazily: only --catalogue runs needs it."""
    import importlib.util
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools",
                     "event_contig_overlap.py")
    if not os.path.exists(p):
        sys.exit(f"--catalogue needs {os.path.normpath(p)}, which is not there")
    spec = importlib.util.spec_from_file_location("event_contig_overlap", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def read_lineages(path):
    """contig -> list of names per rank (d..s); mmseqs createtsv with --tax-lineage 1."""
    tax = pd.read_csv(path, sep="\t", header=None)
    out = {}
    for contig, lineage in zip(tax[0], tax[tax.columns[-1]]):
        # keep the ranks d..s only (lineages may start with root/no-rank entries)
        parts = [] if pd.isna(lineage) else str(lineage).split(";")
        ranked = {x[0]: x[2:] for x in parts if len(x) > 2 and x[1] == "_" and x[0] in RANKS}
        out[contig] = [ranked.get(r, "") for r in RANKS]
    return out


def discordant_rank(a, b):
    """First rank (d..s) at which two lineages both have a name and differ; '' if none."""
    return lineage_relation(a, b)[1]


def consensus_lineage(lineages):
    """Deepest prefix every lineage agrees on, as a RANKS-length list of names.

    Several candidate hosts that disagree about which contig may still agree about which
    organism: ambiguity between contigs is not ambiguity between taxa. A lineage that stops
    short of a rank cannot support it, so agreement ends there rather than being assumed."""
    out = []
    for i in range(len(RANKS)):
        names = {lin[i] for lin in lineages}
        if len(names) == 1 and "" not in names:
            out.append(names.pop())
        else:
            break
    return out + [""] * (len(RANKS) - len(out))


def lineage_depth(parts):
    """How many ranks a lineage names, counting only the unbroken run from domain."""
    n = 0
    for p in parts:
        if not p:
            break
        n += 1
    return n


def lineage_relation(a, b):
    """
    (relation, discordant_rank, shared_rank) for two lineages (names per rank d..s):
      discordant   both named and different at some rank (the first such rank is returned)
      same         identical names at every rank down to species
      unresolved   identical as far as both are named, but one stops before species
                   (includes unclassified contigs)
    shared_rank is the deepest rank at which both are named and equal.
    """
    shared = ""
    for r, x, y in zip(RANKS, a, b):
        if not x or not y:
            return "unresolved", "", shared
        if x != y:
            return "discordant", r, shared
        shared = r
    return "same", "", shared


class Group:
    def __init__(self, st, observed, prior, obs=None):
        """st: state rows (with t); obs: every (t, compartment) observed in the group, defaults to
        those in st. main() passes it because st only keeps segments present somewhere."""
        self.observed, self.prior = observed, prior
        obs = st if obs is None else obs
        self.times = sorted(obs["t"].unique())
        self.prior_times = sorted(obs.loc[obs["compartment"].isin(prior), "t"].unique())
        idx = st.set_index(["segment_id", "t", "compartment"])
        self.state = idx["state"].to_dict()
        self.row = idx
        self.present = self._index(st[st["state"] == "present"])

    @staticmethod
    def _index(d):
        return {seg: list(zip(x["t"], x["compartment"])) for seg, x in d.groupby("segment_id")}

    def present_at(self, seg, t=None, before=None, compartments=None):
        """(t, compartment) where seg is present, filtered."""
        hits = self.present.get(seg, [])
        return [(tt, f) for tt, f in hits
                if (t is None or tt == t) and (before is None or tt < before)
                and (compartments is None or f in compartments)]

    def recipient_new(self, seg):
        """(t, compartment) at which seg first appears as a recipient, or None."""
        hits = self.present_at(seg, compartments=self.observed | self.prior)
        if not hits:
            return None
        t = min(tt for tt, _ in hits)
        if not self.prior_times or t <= self.prior_times[0]:
            return None      # no earlier observation to compare with
        if self.present_at(seg, before=t, compartments=self.prior):
            return None
        for f in sorted(self.observed):
            if (t, f) in hits:
                others = [ff for _, ff in self.present_at(seg, t=t, compartments=self.prior)
                          if ff != f]
                if not others:
                    return t, f
        return None

    def states_at(self, seg, t, compartments):
        return [self.state.get((seg, t, f)) for f in compartments if (seg, t, f) in self.state]


def call_group(g, st, ev, observed, prior, seg_contig, obs=None):
    grp = Group(st, observed, prior, obs)
    rows = {}
    for e in ev.itertuples(index=False):
        for rec, don in ((e.segment_1, e.segment_2), (e.segment_2, e.segment_1)):
            new = grp.recipient_new(rec)
            if new is None:
                continue
            t, f = new
            donor_before = grp.present_at(don, before=t, compartments=prior)
            if donor_before:
                direction = "directed"
                t_d = max(tt for tt, _ in donor_before)
                donor_last = (t_d, ",".join(sorted({ff for tt, ff in donor_before if tt == t_d})))
            elif grp.present_at(don, t=t) and not grp.present_at(don, before=t):
                direction = "unresolved"
                donor_last = (None, "")
            else:
                continue
            key = (e.event_id, t)
            if direction == "unresolved" and key in rows:
                continue     # same event already reported from the other side
            if key in rows and rows[key]["direction"] == "directed":
                continue

            tp = max(tt for tt in grp.prior_times if tt < t)
            prev = grp.states_at(rec, tp, prior)
            prev_state = ("partial" if "partial" in prev else "absent" if "absent" in prev else
                          "undetermined" if prev else "not_observed")
            # NA when the segment has no empty site (nothing to count), not 0
            prev_vals = [grp.row.loc[(rec, tp, ff), "empty"] for ff in prior
                         if (rec, tp, ff) in grp.state and
                         pd.notna(grp.row.loc[(rec, tp, ff), "empty"])]
            prev_empty = sum(prev_vals) if prev_vals else None
            # How well powered the upstream comparison was. With compartments as the order this
            # is the whole weight of the claim: an influent sample that simply lacks the depth to
            # see a rare organism reports `absent` for want of reads, not for want of the element.
            prev_lam = max((grp.row.loc[(rec, tp, ff), "lam"] for ff in prior
                            if (rec, tp, ff) in grp.state
                            and pd.notna(grp.row.loc[(rec, tp, ff), "lam"])), default=None)
            prev_p_miss = min((grp.row.loc[(rec, tp, ff), "p_miss"] for ff in prior
                               if (rec, tp, ff) in grp.state
                               and pd.notna(grp.row.loc[(rec, tp, ff), "p_miss"])), default=None)
            tier = "A" if prev_state == "absent" else "B"

            later = [tt for tt in grp.times if tt > t]
            if later:
                nxt = grp.states_at(rec, min(later), observed)
                persistence = ("yes" if "present" in nxt else "partial" if "partial" in nxt else
                               "no" if "absent" in nxt else "undetermined" if nxt else "NA")
            else:
                persistence = "NA"

            r = grp.row.loc[(rec, t, f)]
            rows[key] = {
                "group": g, "t": t, "event_id": e.event_id, "direction": direction, "tier": tier,
                "recipient_contig": seg_contig[rec], "recipient_segment": rec, "recipient_compartment": f,
                "recipient_samples": r["samples"], "samples_present": int(r["samples_present"]),
                "recipient_reads": int(r["n"]),
                "recipient_reads_left": r.get("n_left"), "recipient_reads_right": r.get("n_right"),
                "recipient_contig_breadth": r.get("contig_breadth"),
                "recipient_carrier_frac_depth": r["carrier_frac_depth"],
                "recipient_carrier_frac_empty": r["carrier_frac_empty"],
                "prev_t": tp, "prev_state": prev_state, "prev_empty_reads": prev_empty,
                "prev_lam": prev_lam, "prev_p_miss": prev_p_miss,
                "donor_contig": seg_contig[don], "donor_segment": don,
                "donor_last_t": donor_last[0], "donor_last_compartment": donor_last[1],
                "persistence": persistence,
                "refined": e.refined,
                "recipient_capped": e.capped_1 if rec == e.segment_1 else e.capped_2,
                "donor_capped": e.capped_2 if rec == e.segment_1 else e.capped_1,
            }
    return list(rows.values())


def junction_sharing(seg, classes_path, loci_path):
    """segment_id -> (other contigs carrying one of its junctions, any class a repeat)."""
    jc = pd.read_csv(classes_path, sep="\t", dtype=str, keep_default_na=False)
    jl = pd.read_csv(loci_path, sep="\t", dtype=str, keep_default_na=False)
    contigs = jl.groupby("junction_class")["contig"].apply(set).to_dict()
    bp_class = dict(zip(jc["bp_id"], jc["junction_class"]))
    repeat = set(jc.loc[jc["status"] == "repeat", "junction_class"])
    out = {}
    for r in seg.itertuples(index=False):
        cls = [bp_class[b] for b in (r.bp_left, r.bp_right) if b and b in bp_class]
        others = set().union(*(contigs.get(c, set()) for c in cls)) - {r.contig} if cls else set()
        out[r.segment_id] = (others, any(c in repeat for c in cls))
    return out


def main(argv=None):
    args = parse_args(argv)
    st, obs = read_states(args.states, seen=args.seen)
    if args.seen != "present":
        print(f"--seen {args.seen}: present means {'present or partial' if args.seen == 'partial' else 'contig passes the kairos window rule'}",
              file=sys.stderr)
    seg = pd.read_csv(args.segments, sep="\t", keep_default_na=False)
    seg_contig = dict(zip(seg["segment_id"], seg["contig"]))
    ev = pd.read_csv(args.event_segments, sep="\t", keep_default_na=False)
    # older event_segments.tsv files have no segment-end quality columns: treat as refined
    if "refined" not in ev.columns:
        ev["refined"] = True
    ev["refined"] = ev["refined"].astype(str).str.lower().isin({"true", "1"})
    for c in ("capped_1", "capped_2"):
        if c not in ev.columns:
            ev[c] = ""

    compartments = set(obs["compartment"])
    observed = set(args.observed.split(",")) - {""} or compartments
    prior = set(args.prior.split(",")) - {""} or compartments
    for name, fs in (("--observed", observed), ("--prior", prior)):
        if fs - compartments:
            sys.exit(f"{name}: compartments not in the sample sheet: {', '.join(sorted(fs - compartments))}")

    if args.order_by == "compartment":
        given = [c for c in args.compartment_order.split(",") if c]
        unknown = set(given) - compartments
        if unknown:
            sys.exit(f"--compartment-order: not in the sample sheet: {', '.join(sorted(unknown))}")
        rank = given or sorted(prior) + sorted(compartments - prior)
        if set(rank) & observed & prior:
            sys.exit("--order-by compartment: a compartment cannot be both prior and observed, "
                     "or nothing is ever new -- give disjoint --prior and --observed")
        comp_order = {c: i for i, c in enumerate(rank)}
        sys.stderr.write("ordering by compartment: "
                         + " < ".join(rank) + "\n")

    rows = []
    for g, gobs in obs.groupby("group"):
        if args.order_by == "compartment":
            order = comp_order
            key = "compartment"
        else:
            order = time_order(gobs["timepoint"])
            key = "timepoint"
        gobs = gobs.assign(t=gobs[key].map(order))
        gst = st[st["group"] == g]
        gst = gst.assign(t=gst[key].map(order))
        if gst["t"].isna().any() or gobs["t"].isna().any():
            missing = sorted(set(gobs.loc[gobs["t"].isna(), key]))
            sys.exit(f"--compartment-order leaves {', '.join(missing)} unordered")
        label = {v: k for k, v in order.items()}
        for r in call_group(g, gst, ev, observed, prior, seg_contig, gobs):
            r["order_by"] = args.order_by
            r["timepoint"] = label[r.pop("t")]
            r["prev_timepoint"] = label.get(r.pop("prev_t"), "")
            r["donor_last_timepoint"] = label.get(r.pop("donor_last_t"), "")
            rows.append(r)

    cols = ["group", "order_by", "timepoint", "event_id", "direction", "tier",
            "recipient_contig", "recipient_segment", "recipient_compartment",
            "recipient_samples", "samples_present", "recipient_reads",
            "recipient_reads_left", "recipient_reads_right", "recipient_contig_breadth",
            "recipient_carrier_frac_depth", "recipient_carrier_frac_empty",
            "prev_timepoint", "prev_state", "prev_empty_reads", "prev_lam", "prev_p_miss",
            "donor_contig", "donor_segment", "donor_last_timepoint", "donor_last_compartment",
            "persistence", "refined", "recipient_capped", "donor_capped"]
    out = pd.DataFrame(rows, columns=cols)
    excluded = []

    if args.unrefined == "exclude":
        drop = ~out["refined"].astype(bool)
        excluded.append(out[drop].assign(reason="unrefined"))
        out = out[~drop]
        print(f"unrefined segment ends: removed {int(drop.sum())} events", file=sys.stderr)

    if args.catalogue and len(out):
        eo = _overlap_module()
        if not {"shared_start", "shared_end"} <= set(seg.columns):
            sys.exit(f"--catalogue needs shared_start and shared_end in {args.segments}, to size "
                     "each event's region")
        length = dict(zip(seg["segment_id"].astype(str),
                          (pd.to_numeric(seg["shared_end"], errors="coerce")
                           - pd.to_numeric(seg["shared_start"], errors="coerce")).abs()))
        region = [max((length.get(str(x), float("nan")) for x in (r, d)), default=float("nan"))
                  for r, d in zip(out["recipient_segment"], out["donor_segment"])]
        want = set(out["recipient_contig"]) | set(out["donor_contig"])
        sets, _ = eo.contig_kmers(args.catalogue, want, args.overlap_k)
        absent = want - set(sets)
        if absent:
            print(f"{len(absent)} of {len(want)} event contigs are not in --catalogue, so their "
                  f"events keep no excess_ratio: {', '.join(sorted(absent)[:3])}"
                  + (" ..." if len(absent) > 3 else ""), file=sys.stderr)
        shared = [eo.shared_kmers(sets[r], sets[d]) if r in sets and d in sets else float("nan")
                  for r, d in zip(out["recipient_contig"], out["donor_contig"])]
        pr, pe, ratio, over = eo.excess_over_regions(
            out["recipient_contig"], out["donor_contig"], region, shared,
            args.overlap_k, args.max_excess)
        for col, v in (("pair_region_bp", pr), ("pair_events", pe), ("excess_ratio", ratio)):
            out[col] = v.to_numpy()
        drop = pd.Series(over.to_numpy(), index=out.index).fillna(False)
        excluded.append(out[drop].assign(reason="shares_genome"))
        out = out[~drop]
        print(f"shared sequence: removed {int(drop.sum())} events whose two contigs share more "
              f"than {args.max_excess}x their own regions (a genome, not an element)",
              file=sys.stderr)
    elif args.lineage_filter == "sequence":
        sys.exit("--lineage-filter sequence needs --catalogue")

    if args.contig_taxonomy:
        lin = read_lineages(args.contig_taxonomy)
        empty = [""] * len(RANKS)

        def fmt(c):
            # unclassified contigs get an empty field, not ";;;;;;"
            parts = lin.get(c, empty)
            return ";".join(parts) if any(parts) else ""
        out["recipient_lineage"] = [fmt(c) for c in out["recipient_contig"]]
        out["donor_lineage"] = [fmt(c) for c in out["donor_contig"]]
        rel = [lineage_relation(lin.get(a, empty), lin.get(b, empty))
               for a, b in zip(out["recipient_contig"], out["donor_contig"])]
        out["lineage_relation"] = [x[0] for x in rel]
        out["discordant_rank"] = [x[1] for x in rel]
        out["shared_rank"] = [x[2] for x in rel]
        keep = {"discordant": {"discordant"}, "not_same": {"discordant", "unresolved"},
                "sequence": {"discordant", "unresolved"},
                "none": {"discordant", "unresolved", "same"}}[args.lineage_filter]
        drop = ~out["lineage_relation"].isin(keep)
        # .astype(str): with no events the column is empty and typed float, not str
        lin_ex = out[drop].assign(reason="lineage_" + out.loc[drop, "lineage_relation"].astype(str))
        excluded.append(lin_ex)
        out = out[~drop]
        print(f"lineage filter ({args.lineage_filter}): removed {int(drop.sum())} events "
              f"({', '.join(f'{k} {v}' for k, v in lin_ex['lineage_relation'].value_counts().items()) or 'none'})",
              file=sys.stderr)
    elif args.lineage_filter != "none":
        sys.exit("--lineage-filter needs --contig-taxonomy (or use --lineage-filter none)")

    if bool(args.junction_classes) != bool(args.junction_loci):
        sys.exit("--junction-classes and --junction-loci go together")
    if args.junction_classes:
        share = junction_sharing(seg, args.junction_classes, args.junction_loci)
        lin = read_lineages(args.contig_taxonomy) if args.contig_taxonomy else None
        empty = [""] * len(RANKS)
        for side in ("recipient", "donor"):
            info = [share.get(sg, (set(), False)) for sg in out[f"{side}_segment"]]
            out[f"{side}_junction_contigs"] = [len(o) for o, _ in info]
            out[f"{side}_junction_repeat"] = [rp for _, rp in info]
            if lin is not None:
                out[f"{side}_junction_discordant"] = [
                    sum(lineage_relation(lin.get(c, empty), lin.get(o, empty))[0] == "discordant" for o in others)
                    for c, (others, _) in zip(out[f"{side}_contig"], info)]
        amb = out["recipient_junction_repeat"].astype(bool)
        if lin is not None:
            amb = amb | (out["recipient_junction_discordant"] > 0)

        if args.ambiguous_host == "resolve" and lin is not None:
            # name the taxon when the contig cannot be named: the host is whatever every
            # candidate carrying this junction agrees on
            cons, nass = [], []
            for c, sg in zip(out["recipient_contig"], out["recipient_segment"]):
                cands = {c} | share.get(sg, (set(), False))[0]
                known = [lin[x] for x in cands if lin.get(x) and any(lin[x])]
                cons.append(consensus_lineage(known) if known else list(empty))
                nass.append(len(known))
            depth = [lineage_depth(p) for p in cons]
            out["recipient_host_candidates"] = [len({c} | share.get(sg, (set(), False))[0])
                                                for c, sg in zip(out["recipient_contig"],
                                                                 out["recipient_segment"])]
            out["recipient_host_assigned"] = nass
            out["recipient_host_rank"] = [RANKS[d - 1] if d else "" for d in depth]
            out["recipient_host_taxon"] = [p[d - 1] if d else "" for p, d in zip(cons, depth)]
            out["recipient_host_relation"] = [
                lineage_relation(p, lin.get(d, empty))[0]
                for p, d in zip(cons, out["donor_contig"])]
            need = RANKS.index(args.host_min_rank) + 1
            drop = amb & (pd.Series(depth, index=out.index) < need)
            excluded.append(out[drop].assign(reason="ambiguous_host"))
            kept = int((amb & ~drop).sum())
            out = out[~drop]
            print(f"ambiguous host: {int(amb.sum())} events have a shared recipient junction; "
                  f"{kept} resolve to {args.host_min_rank} or deeper and are kept, "
                  f"{int(drop.sum())} removed", file=sys.stderr)
        elif args.ambiguous_host == "exclude":
            excluded.append(out[amb].assign(reason="ambiguous_host"))
            out = out[~amb]
            print(f"ambiguous host (recipient junction shared with a discordant lineage or a repeat): "
                  f"removed {int(amb.sum())} events", file=sys.stderr)

    if args.excluded:
        ex = pd.concat(excluded, ignore_index=True) if excluded else out.head(0)
        if "reason" not in ex.columns:
            ex = ex.assign(reason=pd.Series(dtype=str))
        ex.to_csv(args.excluded, sep="\t", index=False)

    out.to_csv(args.out, sep="\t", index=False)
    print(f"{len(out)} in situ events: " + (", ".join(
        f"{d} {t}: {n}" for (d, t), n in out.groupby(["direction", "tier"]).size().items()) or "none"),
        file=sys.stderr)


if __name__ == "__main__":
    main()
