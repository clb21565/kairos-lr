"""tools/event_cards.py: the prior observation is the event's own, not any row in a compartment."""

import json
import os
import sys

import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "tools"))
import event_cards as ec  # noqa: E402

EV_HDR = ("group\torder_by\ttimepoint\tevent_id\tdirection\ttier\trecipient_contig\trecipient_segment\t"
          "recipient_compartment\trecipient_reads\tprev_timepoint\tprev_state\tprev_empty_reads\t"
          "prev_lam\tprev_p_miss\tdonor_contig\tdonor_segment\trecipient_junction_contigs\t"
          "discordant_rank\trefined\trecipient_capped\tdonor_capped\n")
ST_HDR = ("group\ttimepoint\tcompartment\tsamples\tsegment_id\tstate\tn\tlam\tp_miss\tempty\t"
          "flank_depth\tcontig_depth\tcontig_breadth\tn_window\tn_window_tied\n")


def write_run(d, order_by="timepoint", ev_extra="", st_rows=None, ev_cols=EV_HDR):
    call = d / "call"
    call.mkdir(parents=True, exist_ok=True)
    tp = "3" if order_by == "timepoint" else "AS"
    prev = "2" if order_by == "timepoint" else "INF"
    (call / "insitu_events.tsv").write_text(
        ev_cols +
        f"G\t{order_by}\t{tp}\tEV1\tdirected\tA\tcR\tSG1\t{'SYS' if order_by == 'timepoint' else 'AS'}\t"
        f"30\t{prev}\tabsent\t12\t9.5\t0.002\tcD\tSG2\t0\tp\tTrue\t\t\n")
    (call / "segments.tsv").write_text(
        "segment_id\tcontig\tbp_left\tbp_right\tempty_site\tshared_start\tshared_end\n"
        "SG1\tcR\tBP1\tBP2\tES1\t1000\t3000\nSG2\tcD\tBP3\t\t\t200\t2200\n")
    rows = st_rows if st_rows is not None else [
        # the prior observation, and a decoy in another compartment with nothing in it
        ("G", "2", "SYS", "s2", "SG1", "absent", "0", "9.5", "0.002", "12", "9.9", "30.0", "1.0", "8", "1"),
        ("G", "2", "INF", "i2", "SG1", "undetermined", "0", "0", "1", "0", "0", "0", "0", "0", "0"),
        ("G", "3", "SYS", "s3", "SG1", "present", "30", "9.9", "0", "0", "9.9", "30.0", "1.0", "30", "0"),
        ("G", "2", "SYS", "s2", "SG2", "present", "20", "9.5", "0", "0", "9.9", "30.0", "1.0", "20", "0"),
    ]
    (call / "states.tsv").write_text(ST_HDR + "".join("\t".join(r) + "\n" for r in rows))
    return call


def build(call, **kw):
    out = call.parent / "cards.json"
    argv = ["--call-dir", str(call), "--out", "", "--json", str(out), "--tier", "any"]
    for k, v in kw.items():
        argv += [f"--{k.replace('_', '-')}", str(v)]
    ec.main(argv)
    return json.load(open(out))


def test_prior_is_the_events_own_timepoint_not_any_compartment(tmp_path):
    """Both rows at the prior timepoint are prior observations, and the empty one -- depth 0, no
    empty-site reads -- must not flag a sound call: the checklist reads the informative one."""
    d = build(write_run(tmp_path))
    c = d["cards"][0]
    roles = {(r["timepoint"], r["compartment"]): r["role"] for r in c["recipient"]["samples"]}
    assert roles[("2", "SYS")] == "prior" and roles[("2", "INF")] == "prior"
    assert roles[("3", "SYS")] == "observed"
    assert [w[0] for w in c["weaknesses"]] == []
    heads = [g[0] for g in c["strengths"]]
    assert "unique junction" in heads and "empty site seen" in heads and "absent call" in heads


def test_order_by_compartment_takes_the_prior_compartment(tmp_path):
    rows = [("G", "2026", "INF", "AAI9", "SG1", "absent", "0", "9.5", "0.002", "12", "9.9", "30.0", "1.0", "8", "1"),
            ("G", "2026", "AS", "AAAS11", "SG1", "present", "30", "9.9", "0", "0", "9.9", "30.0", "1.0", "30", "0")]
    d = build(write_run(tmp_path, order_by="compartment", st_rows=rows))
    roles = {r["compartment"]: r["role"] for r in d["cards"][0]["recipient"]["samples"]}
    assert roles == {"INF": "prior", "AS": "observed"}


def test_weaknesses_are_flagged_and_sorted_first_last(tmp_path):
    hdr = EV_HDR
    call = write_run(tmp_path)
    # a second event: shared junction, no empty reads, shallow discordance, capped, tied, thin
    with open(call / "insitu_events.tsv", "a") as f:
        f.write("G\ttimepoint\t3\tEV2\tdirected\tA\tcR2\tSG3\tSYS\t4\t2\tabsent\t0\t5.0\t0.04\t"
                "cD2\tSG4\t7\ts\tTrue\tR\t\n")
    with open(call / "segments.tsv", "a") as f:
        f.write("SG3\tcR2\tBP4\t\t\t10\t500\nSG4\tcD2\tBP5\t\t\t10\t500\n")
    with open(call / "states.tsv", "a") as f:
        f.write("G\t2\tSYS\ts2\tSG3\tabsent\t0\t5.0\t0.04\t0\t1.0\t2.0\t0.4\t10\t9\n")
    d = build(call)
    assert [c["event"]["event_id"] for c in d["cards"]] == ["EV1", "EV2"]   # fewest weaknesses first
    bad = {w[0] for w in d["cards"][1]["weaknesses"]}
    assert {"shared junction", "no empty-site reads", "shallow discordance", "capped end",
            "ties dominate", "thin host"} <= bad
    assert "absent call is near the line" in bad
    assert hdr  # header unchanged by the appends


def test_falls_back_when_prev_lam_is_absent(tmp_path):
    """Runs before 77dccbf (2026-12-15) have no prev_lam / prev_p_miss."""
    hdr = EV_HDR.replace("prev_lam\tprev_p_miss\t", "")
    call = write_run(tmp_path, ev_cols=hdr)
    txt = (call / "insitu_events.tsv").read_text().replace("\t9.5\t0.002", "")
    (call / "insitu_events.tsv").write_text(txt)
    c = build(call)["cards"][0]
    assert "absent call" in [g[0] for g in c["strengths"]]        # taken from the prior states row
    assert [w[0] for w in c["weaknesses"]] == []


def test_html_is_self_contained(tmp_path):
    call = write_run(tmp_path)
    out = tmp_path / "cards.html"
    ec.main(["--call-dir", str(call), "--out", str(out), "--tier", "any"])
    h = out.read_text()
    assert h.startswith("<!DOCTYPE html>") and "EV1" in h
    assert "src=" not in h and "</script>" in h


def test_tier_filter_can_empty_the_set(tmp_path):
    call = write_run(tmp_path)
    with pytest.raises(SystemExit):
        ec.main(["--call-dir", str(call), "--tier", "B", "--out", ""])
