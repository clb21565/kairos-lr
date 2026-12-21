"""scripts/insitu.py --order-by compartment: influent -> sludge, with no time series."""
import importlib.util
import os
import sys

import pandas as pd
import pytest

_p = os.path.join(os.path.dirname(__file__), "..", "scripts", "insitu.py")
_s = importlib.util.spec_from_file_location("insitu_c", _p)
ins = importlib.util.module_from_spec(_s)
sys.modules["insitu_c"] = ins
_s.loader.exec_module(ins)


def states(rows):
    """rows: (timepoint, compartment, segment, state)."""
    return pd.DataFrame([
        {"group": "G", "timepoint": str(t), "compartment": f, "segment_id": seg, "state": st,
         "n": 5 if st == "present" else 0, "n_span": 0, "lam": 10, "p_miss": 0,
         "empty": float("nan"), "flank_depth": 10, "carrier_frac_depth": 0.5,
         "carrier_frac_empty": "", "n_breakpoints": 2}
        for t, f, seg, st in rows])


def run(tmp_path, rows, *extra):
    """One event: SR on contig R, SD on contig D."""
    states(rows).to_csv(tmp_path / "states.tsv", sep="\t", index=False)
    pd.DataFrame({"segment_id": ["SR", "SD"], "contig": ["R", "D"],
                  "bp_left": ["B1", "B2"], "bp_right": ["", ""]}
                 ).to_csv(tmp_path / "segments.tsv", sep="\t", index=False)
    pd.DataFrame({"event_id": ["EV1"], "segment_1": ["SR"], "segment_2": ["SD"]}
                 ).to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    ins.main(["--states", str(tmp_path / "states.tsv"),
              "--segments", str(tmp_path / "segments.tsv"),
              "--event-segments", str(tmp_path / "ev.tsv"), "--lineage-filter", "none",
              "--out", str(tmp_path / "out.tsv"), "--excluded", str(tmp_path / "ex.tsv"),
              *extra])
    return pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str, keep_default_na=False)


# one timepoint only: the element is in the influent on contig D, and in the sludge on contig R
ARRIVED = [("1", "INF", "SD", "present"), ("1", "INF", "SR", "absent"),
           ("1", "AS", "SD", "present"), ("1", "AS", "SR", "present")]


def test_timepoint_ordering_finds_nothing_without_a_time_series(tmp_path):
    """Nothing is new at the only timepoint -- which is why this design needs the other order."""
    assert len(run(tmp_path, ARRIVED, "--prior", "INF", "--observed", "AS")) == 0


def test_compartment_ordering_calls_it(tmp_path):
    out = run(tmp_path, ARRIVED, "--order-by", "compartment", "--prior", "INF",
              "--observed", "AS")
    assert len(out) == 1
    r = out.iloc[0]
    assert r.recipient_contig == "R" and r.donor_contig == "D"
    assert r.direction == "directed"          # the donor side was in the influent
    assert r.order_by == "compartment"
    assert r.timepoint == "AS"                # the "when" is a compartment here


def test_tier_a_when_the_recipient_was_confidently_absent_upstream(tmp_path):
    assert run(tmp_path, ARRIVED, "--order-by", "compartment", "--prior", "INF",
               "--observed", "AS").iloc[0].tier == "A"


def test_tier_b_when_it_was_only_partial_upstream(tmp_path):
    rows = [r if r[2] != "SR" or r[1] != "INF" else ("1", "INF", "SR", "partial")
            for r in ARRIVED]
    assert run(tmp_path, rows, "--order-by", "compartment", "--prior", "INF",
               "--observed", "AS").iloc[0].tier == "B"


def test_an_element_already_in_the_influent_host_is_not_new(tmp_path):
    """The same junction present upstream: it arrived with the water, not in the reactor."""
    rows = [("1", "INF", "SD", "present"), ("1", "INF", "SR", "present"),
            ("1", "AS", "SD", "present"), ("1", "AS", "SR", "present")]
    assert len(run(tmp_path, rows, "--order-by", "compartment", "--prior", "INF",
                   "--observed", "AS")) == 0


def test_compartment_order_can_be_given_explicitly(tmp_path):
    out = run(tmp_path, ARRIVED, "--order-by", "compartment",
              "--compartment-order", "INF,AS", "--prior", "INF", "--observed", "AS")
    assert len(out) == 1


def test_reversing_the_order_reverses_the_claim(tmp_path):
    """With sludge first, the same data says nothing arrived in the influent."""
    assert len(run(tmp_path, ARRIVED, "--order-by", "compartment",
                   "--compartment-order", "AS,INF", "--prior", "AS", "--observed", "INF")) == 0


def test_overlapping_prior_and_observed_is_refused(tmp_path):
    with pytest.raises(SystemExit):
        run(tmp_path, ARRIVED, "--order-by", "compartment", "--prior", "INF,AS",
            "--observed", "AS")


def test_an_unknown_compartment_in_the_order_is_refused(tmp_path):
    with pytest.raises(SystemExit):
        run(tmp_path, ARRIVED, "--order-by", "compartment",
            "--compartment-order", "INF,EFFLUENT", "--prior", "INF", "--observed", "AS")


# ── how well powered was the upstream absence ───────────────────────────────────────────────

def test_an_event_reports_the_power_behind_its_upstream_absence(tmp_path):
    """With compartments as the order this carries the whole claim: an influent sample too
    shallow to see a rare organism reports absent for want of reads, not want of element."""
    out = run(tmp_path, ARRIVED, "--order-by", "compartment", "--prior", "INF",
              "--observed", "AS")
    r = out.iloc[0]
    assert float(r.prev_lam) == 10.0          # the states fixture's flank depth
    assert float(r.prev_p_miss) == 0.0


def test_low_upstream_power_is_visible_on_the_row(tmp_path):
    rows = []
    for t, f, seg, st in ARRIVED:
        row = {"group": "G", "timepoint": t, "compartment": f, "segment_id": seg, "state": st,
               "n": 5 if st == "present" else 0, "n_span": 0, "lam": 10, "p_miss": 0.0,
               "empty": float("nan"), "flank_depth": 10, "carrier_frac_depth": 0.5,
               "carrier_frac_empty": "", "n_breakpoints": 2}
        if f == "INF" and seg == "SR":        # the recipient's junction, barely covered upstream
            row["lam"], row["p_miss"] = 0.4, 0.67
        rows.append(row)
    pd.DataFrame(rows).to_csv(tmp_path / "states.tsv", sep="\t", index=False)
    pd.DataFrame({"segment_id": ["SR", "SD"], "contig": ["R", "D"],
                  "bp_left": ["B1", "B2"], "bp_right": ["", ""]}
                 ).to_csv(tmp_path / "segments.tsv", sep="\t", index=False)
    pd.DataFrame({"event_id": ["EV1"], "segment_1": ["SR"], "segment_2": ["SD"]}
                 ).to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    ins.main(["--states", str(tmp_path / "states.tsv"),
              "--segments", str(tmp_path / "segments.tsv"),
              "--event-segments", str(tmp_path / "ev.tsv"), "--lineage-filter", "none",
              "--order-by", "compartment", "--prior", "INF", "--observed", "AS",
              "--out", str(tmp_path / "out.tsv"), "--excluded", str(tmp_path / "ex.tsv")])
    r = pd.read_csv(tmp_path / "out.tsv", sep="\t").iloc[0]
    assert r.prev_lam == 0.4 and r.prev_p_miss == 0.67   # still called, but the row says why to doubt it
