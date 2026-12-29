"""tools/contig_tracks.py: selecting contigs from the run's own annotation, and the tracks.

The point of the selection is that it comes from CARD hits placed on ORF coordinates, not from
a published contig list, and that a gene elsewhere on the contig does not make the contig a
candidate: the ORF has to lie inside the refined shared segment.
"""
import json
import os
import subprocess
import sys

import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, "tools", "contig_tracks.py")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import contig_tracks as ct  # noqa: E402


class Args:
    contigs = ""
    gene = "mphA"
    max_contigs = 40


EVENTS = pd.DataFrame([
    # carrier c1 shares the mphA-bearing segment with p1
    {"event_id": "EV1", "contig_1": "c1", "contig_2": "p1",
     "shared_start_1": "5000", "shared_end_1": "9000",
     "shared_start_2": "100", "shared_end_2": "4100"},
    # c1 also shares a segment that does NOT contain mphA, with n1
    {"event_id": "EV2", "contig_1": "c1", "contig_2": "n1",
     "shared_start_1": "20000", "shared_end_1": "22000",
     "shared_start_2": "0", "shared_end_2": "2000"},
    # c2 carries mphA but outside any shared segment
    {"event_id": "EV3", "contig_1": "c2", "contig_2": "n2",
     "shared_start_1": "1000", "shared_end_1": "2000",
     "shared_start_2": "0", "shared_end_2": "1000"},
])

CARD = [
    {"orf": "c1_4", "contig": "c1", "start": 6000, "end": 6900, "strand": "+",
     "gene": "mphA", "pident": 99.1},
    {"orf": "c1_9", "contig": "c1", "start": 30000, "end": 30800, "strand": "+",
     "gene": "sul1", "pident": 98.0},
    {"orf": "c2_2", "contig": "c2", "start": 50000, "end": 50900, "strand": "-",
     "gene": "mphA", "pident": 97.5},
]


def test_carrier_and_its_partner_are_selected_in_that_order():
    chosen, element_events, info = ct.select_contigs(Args(), EVENTS, CARD)
    assert chosen[0] == "c1", "the carrier with the most partners comes first"
    assert "p1" in chosen, "the other side of the mphA segment is a candidate recipient/donor"
    assert chosen.index("c1") < chosen.index("p1")
    assert info["n_carriers"] == 2
    assert "EV1" in element_events["c1"]


def test_a_segment_without_the_gene_does_not_make_a_partner():
    chosen, element_events, _ = ct.select_contigs(Args(), EVENTS, CARD)
    assert "n1" not in chosen, "EV2's segment carries no mphA ORF"
    assert "EV2" not in element_events.get("c1", [])


def test_a_carrier_whose_gene_is_outside_every_segment_has_no_element_event():
    chosen, element_events, info = ct.select_contigs(Args(), EVENTS, CARD)
    assert "c2" in chosen, "it is still a carrier, and still worth looking at"
    assert "n2" not in chosen, "but its partner is not a transfer candidate"
    assert not element_events.get("c2")
    assert info["n_carriers_with_element_event"] == 1


def test_selection_is_case_insensitive_and_regex():
    a = Args()
    a.gene = "mph"
    _, _, info = ct.select_contigs(a, EVENTS, CARD)
    assert info["n_carriers"] == 2


def test_explicit_contigs_bypass_the_gene_selection():
    a = Args()
    a.contigs = "x1,x2"
    chosen, _, info = ct.select_contigs(a, EVENTS, CARD)
    assert chosen == ["x1", "x2"] and info["mode"] == "given"


def test_max_contigs_caps_but_records_the_total():
    a = Args()
    a.max_contigs = 1
    chosen, _, info = ct.select_contigs(a, EVENTS, CARD)
    assert chosen == ["c1"]
    assert info["n_selected"] == 3 and info["n_shown"] == 1


def test_gene_name_from_a_card_subject_title():
    assert ct.gene_name("gb|AAA12345|ARO:3000001|mphA [Escherichia coli]") == "mphA"
    assert ct.gene_name("mphA") == "mphA"


def test_gc_track_bins_and_ignores_ambiguous_bases():
    assert ct.gc_track("GGGGAAAA", 2) == [1.0, 0.0]
    assert ct.gc_track("GCNN", 1) == [1.0], "N is not counted in the denominator"
    assert ct.gc_track("NNNN", 1) == [None]


def test_orf_coords_skips_a_header_line(tmp_path):
    p = tmp_path / "coords.tsv"
    p.write_text("orf\tstart\tend\tstrand\n"
                 "c1_1\t100\t400\t1\n"
                 "contig_x_2\t500\t900\t-1\n")
    out = ct.read_orf_coords(str(p))
    assert out["c1_1"] == ("c1", 100, 400, "1")
    assert out["contig_x_2"][0] == "contig_x", "prodigal appends _N to the contig name"


def test_cli_refuses_without_card_and_says_what_is_missing(tmp_path):
    fd = tmp_path / "x.features"
    fd.mkdir()
    EVENTS.to_csv(fd / "events.tsv", sep="\t", index=False)
    (tmp_path / "x.fa.fai").write_text("c1\t40000\t0\t60\t61\n")
    (tmp_path / "samples.tsv").write_text("sample\ttimepoint\tcompartment\ns1\t2020-01-01\tML\n")
    r = subprocess.run([sys.executable, TOOL, "--detect", str(tmp_path / "x"),
                        "--samples", str(tmp_path / "samples.tsv"),
                        "--out", str(tmp_path / "b.json")],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "CARD" in r.stderr and "--contigs" in r.stderr


def test_cli_builds_a_bundle_from_names_without_bams(tmp_path):
    fd = tmp_path / "x.features"
    fd.mkdir()
    EVENTS.to_csv(fd / "events.tsv", sep="\t", index=False)
    pd.DataFrame([{"bp_id": "BP1", "contig": "c1", "pos": 5000, "side": "L", "flank_bp": 400},
                  {"bp_id": "BP2", "contig": "c1", "pos": 9000, "side": "R", "flank_bp": 500}]
                 ).to_csv(fd / "breakpoints.tsv", sep="\t", index=False)
    (tmp_path / "x.fa.fai").write_text("c1\t40000\t0\t60\t61\n")
    (tmp_path / "samples.tsv").write_text("sample\ttimepoint\tcompartment\n"
                                          "s1\t2020-01-01\tML\ns2\t2020-01-08\tML\n")
    out = tmp_path / "b.json"
    r = subprocess.run([sys.executable, TOOL, "--detect", str(tmp_path / "x"),
                        "--samples", str(tmp_path / "samples.tsv"),
                        "--contigs", "c1", "--exclude", "s2",
                        "--no-depth", "--out", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    b = json.loads(out.read_text())
    c = b["contigs"][0]
    assert c["contig"] == "c1" and c["length"] == 40000
    assert {s["start"] for s in c["segments"]} == {5000, 20000}
    assert [x["bp_id"] for x in c["breakpoints"]] == ["BP1", "BP2"]
    assert c["gc"] == [], "no FASTA index, so no GC track, and no crash"
    ex = [s for s in b["samples"] if s["excluded"]]
    assert [s["sample"] for s in ex] == ["s2"], "an excluded day is recorded, not dropped"
    assert len(c["tracks"]) == 2 and "depth" not in c["tracks"][0]


def _tc_dir(tmp_path):
    """A class time-course OUT dir: a series sheet, provenance, counts, one stale counts file."""
    d = tmp_path / "tc"
    (d / "counts").mkdir(parents=True)
    (d / "samples.tsv").write_text(
        "sample\ttimepoint\tcompartment\treads\n"
        "SBR_2020-04-03_ML\t2020-04-03\tML\tx\n"
        "SBR_2020-03-20_ML\t2020-03-20\tML\tx\n")
    (d / "provenance.local_0.txt").write_text(
        "CAT=results/detect/sbr_greedy\nEXCLUDE=SBR_2020-03-27_ML SBR_2020-03-29_ML\n")
    (d / "patterns.tsv").write_text("kmer\tjunction_class\tkind\tcontig\nAAA\tJC1\tjunction\tc1\n")
    for s, n in (("SBR_2020-03-20_ML", 0), ("SBR_2020-04-03_ML", 7),
                 ("SBR_2020-03-27_ML", 99)):          # the third is excluded from the series
        (d / "counts" / f"{s}.tsv").write_text(f"junction_class\tkind\treads\nJC1\tjunction\t{n}\n")
        (d / "counts" / f"{s}.total").write_text("4120000\n")
    return d


def _mini_run(tmp_path):
    fd = tmp_path / "x.features"
    fd.mkdir()
    EVENTS.to_csv(fd / "events.tsv", sep="\t", index=False)
    pd.DataFrame([{"bp_id": "BP1", "contig": "c1", "pos": 5000, "side": "L", "flank_bp": 400}]
                 ).to_csv(fd / "breakpoints.tsv", sep="\t", index=False)
    pd.DataFrame([{"bp_id": "BP1", "junction_class": "JC1", "status": "shared",
                   "n_loci": 4, "n_contigs": 3, "n_bps": 2}]
                 ).to_csv(fd / "junction_classes.tsv", sep="\t", index=False)
    (tmp_path / "x.fa.fai").write_text("c1\t40000\t0\t60\t61\n")
    (tmp_path / "samples.tsv").write_text(
        "sample\ttimepoint\tcompartment\nDEEP_2020-03-20_ML\t2020-03-20\tML\n")
    return fd


def _run(tmp_path, *extra):
    out = tmp_path / "b.json"
    r = subprocess.run([sys.executable, TOOL, "--detect", str(tmp_path / "x"),
                        "--samples", str(tmp_path / "samples.tsv"),
                        "--contigs", "c1", "--no-depth", "--out", str(out), *extra],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads(out.read_text()), r.stderr


def test_timecourse_is_ordered_by_the_series_sheet_not_the_file_names(tmp_path):
    _mini_run(tmp_path)
    b, _ = _run(tmp_path, "--timecourse", str(_tc_dir(tmp_path)))
    tc = b["timecourse"]
    assert tc["samples_counted"] == ["SBR_2020-03-20_ML", "SBR_2020-04-03_ML"], \
        "sorted by timepoint from the sheet, which the file names cannot give"
    assert tc["sample_meta"]["SBR_2020-04-03_ML"]["compartment"] == "ML"
    assert tc["series"]["JC1"]["SBR_2020-04-03_ML"]["junction"] == 7


def test_a_stale_counts_file_for_an_excluded_day_is_ignored_and_named(tmp_path):
    _mini_run(tmp_path)
    b, err = _run(tmp_path, "--timecourse", str(_tc_dir(tmp_path)))
    tc = b["timecourse"]
    assert tc["ignored_counts"] == ["SBR_2020-03-27_ML"]
    assert "SBR_2020-03-27_ML" not in tc["series"]["JC1"], \
        "99 reads from a day the series dropped must not reach the figure"
    assert "ignored" in err


def test_the_series_own_exclusions_are_carried_through(tmp_path):
    _mini_run(tmp_path)
    b, _ = _run(tmp_path, "--timecourse", str(_tc_dir(tmp_path)))
    assert b["timecourse"]["provenance"]["EXCLUDE"] == "SBR_2020-03-27_ML SBR_2020-03-29_ML"


def test_an_exclude_name_in_neither_sheet_is_reported(tmp_path):
    _mini_run(tmp_path)
    _, err = _run(tmp_path, "--exclude", "SBR_2020-04-10_INF")
    assert "not in" in err and "SBR_2020-04-10_INF" in err
    assert "right sample sheet" in err, "with no time course, it is probably the wrong sheet"


def test_junction_classes_come_only_from_the_selected_contigs(tmp_path):
    """Keyed on every breakpoint in the run, this reported the whole catalogue's classes."""
    fd = _mini_run(tmp_path)
    pd.DataFrame([{"bp_id": "BP1", "contig": "c1", "pos": 5000, "side": "L", "flank_bp": 400},
                  {"bp_id": "BP9", "contig": "elsewhere", "pos": 10, "side": "R", "flank_bp": 50}]
                 ).to_csv(fd / "breakpoints.tsv", sep="\t", index=False)
    pd.DataFrame([{"bp_id": "BP1", "junction_class": "JC1", "status": "shared",
                   "n_loci": 4, "n_contigs": 3, "n_bps": 2},
                  {"bp_id": "BP9", "junction_class": "JC_OTHER", "status": "unique",
                   "n_loci": 1, "n_contigs": 1, "n_bps": 1}]
                 ).to_csv(fd / "junction_classes.tsv", sep="\t", index=False)
    b, err = _run(tmp_path, "--timecourse", str(_tc_dir(tmp_path)))
    assert b["timecourse"]["classes_on_these_contigs"] == 1, \
        "JC_OTHER belongs to a contig that was not selected"
    assert "JC_OTHER" not in b["timecourse"]["series"]
    cls = [x["junction_class"].get("junction_class") for x in b["contigs"][0]["breakpoints"]]
    assert cls == ["JC1"]


def test_an_empty_timecourse_dir_says_so(tmp_path):
    _mini_run(tmp_path)
    empty = tmp_path / "nothing"
    empty.mkdir()
    _, err = _run(tmp_path, "--timecourse", str(empty))
    assert "nothing to read" in err and "has the series been run" in err


# ── why a segment is not an in situ event ────────────────────────────────────────────────────

def _rows(*triples):
    """(timepoint, compartment, state[, lam]) -> states.tsv-shaped records."""
    out = []
    for x in triples:
        t, c, st = x[:3]
        out.append({"timepoint": t, "compartment": c, "state": st,
                    "lam": str(x[3]) if len(x) > 3 else ""})
    return out


OBS, PRI = ["ML"], ["ML", "INF"]


def test_already_there_at_the_first_timepoint_is_not_an_arrival():
    v = ct.segment_verdict(_rows(("d1", "ML", "present"), ("d2", "ML", "present")), OBS, PRI)
    assert v["verdict"] == "blocked"
    assert v["reason"] == "present at the first timepoint"


def test_never_present_counts_the_undetermined_observations():
    v = ct.segment_verdict(_rows(("d1", "ML", "undetermined"), ("d2", "ML", "absent"),
                                 ("d3", "ML", "undetermined")), OBS, PRI)
    assert v["verdict"] == "no_evidence" and v["reason"] == "never present"
    assert "2 undetermined" in v["detail"], "an absence nobody could have seen is not an absence"


def test_an_arrival_after_a_clean_earlier_day_is_a_candidate():
    v = ct.segment_verdict(_rows(("d1", "ML", "absent", 7.4), ("d2", "ML", "present")), OBS, PRI)
    assert v["verdict"] == "candidate"
    assert "tier A" in v["detail"] and "\u03bb 7.40" in v["detail"]


def test_an_undetermined_previous_day_is_tier_b_not_tier_a():
    v = ct.segment_verdict(_rows(("d1", "ML", "undetermined", 0.6), ("d2", "ML", "present")),
                           OBS, PRI)
    assert v["verdict"] == "candidate" and "tier B" in v["detail"]


def test_the_same_day_in_the_influent_blocks_the_call():
    v = ct.segment_verdict(_rows(("d1", "ML", "absent"), ("d1", "INF", "absent"),
                                 ("d2", "ML", "present"), ("d2", "INF", "present")), OBS, PRI)
    assert v["verdict"] == "blocked"
    assert v["reason"] == "same day in another compartment"


def test_first_seen_in_the_influent_is_not_looked_at_as_a_recipient():
    """insitu.py takes t as the first presence across observed|prior, so an element that shows
    up in the influent first is rejected there, not by the 'seen earlier' gate (which that
    ordering makes unreachable). This mirrors it rather than improving on it."""
    v = ct.segment_verdict(_rows(("d1", "ML", "absent"), ("d1", "INF", "absent"),
                                 ("d2", "INF", "present"), ("d3", "ML", "present")), OBS, PRI)
    assert v["verdict"] == "blocked"
    assert v["reason"] == "not in the observed compartment"
    assert "INF" in v["detail"]


def test_a_donor_never_seen_leaves_no_direction():
    rec = _rows(("d1", "ML", "absent"), ("d2", "ML", "present"))
    don = _rows(("d1", "ML", "absent"), ("d2", "ML", "absent"))
    v = ct.segment_verdict(rec, OBS, PRI, donor_rows=don)
    assert v["verdict"] == "blocked" and v["reason"] == "no donor evidence"


def test_a_donor_seen_earlier_makes_it_directed():
    rec = _rows(("d1", "ML", "absent"), ("d2", "ML", "present"))
    don = _rows(("d1", "ML", "present"), ("d2", "ML", "present"))
    v = ct.segment_verdict(rec, OBS, PRI, donor_rows=don)
    assert v["verdict"] == "candidate" and "directed" in v["detail"]


def test_no_states_at_all_is_said_plainly():
    assert ct.segment_verdict([], OBS, PRI)["reason"] == "no states"


def test_a_one_breakpoint_segment_is_capped_at_partial_not_called_absent_of_evidence():
    """A contig-edge region has one breakpoint, so `strict` can never hold and insitu, which
    only looks at `present`, never sees it -- however clean the arrival is."""
    rows = [{"timepoint": "2020-03-20", "compartment": "ML", "state": "absent", "n": "0",
             "n_breakpoints": "1", "lam": "5.04"},
            {"timepoint": "2020-03-31", "compartment": "INF", "state": "absent", "n": "0",
             "n_breakpoints": "1", "lam": "6.68"},
            {"timepoint": "2020-04-10", "compartment": "ML", "state": "partial", "n": "24",
             "n_breakpoints": "1", "lam": "24.79"}]
    v = ct.segment_verdict(rows, OBS, PRI)
    assert v["verdict"] == "blocked"
    assert v["reason"] == "only 1 breakpoint, capped at partial"
    assert "confidently absent" in v["detail"] and "n=24" in v["detail"]


def test_a_one_breakpoint_segment_with_no_reads_is_still_just_no_evidence():
    rows = [{"timepoint": "2020-03-20", "compartment": "ML", "state": "absent", "n": "0",
             "n_breakpoints": "1", "lam": "5.04"}]
    assert ct.segment_verdict(rows, OBS, PRI)["reason"] == "never present"


def _tied(t, comp, state, own, cls, loci=4, **kw):
    """A states row whose junction is shared: `own` reads of its own, `cls` across the class."""
    return {"timepoint": t, "compartment": comp, "state": state, "n": str(cls),
            "n_span_own": str(own), "n_span_class": str(cls), "junction_loci": str(loci),
            "n_breakpoints": "2", **kw}


def test_a_first_timepoint_presence_on_tied_reads_says_whose_reads_they_are():
    """pool credits a shared junction the class's span, so the t0 presence that blocks the
    arrival can be reads of any locus in the class. The block is the rule set's, not the
    contig's: the companion block_absent call has the same rows as never present."""
    v = ct.segment_verdict([_tied("d1", "ML", "present", 0, 31),
                            _tied("d2", "ML", "present", 1, 40)], OBS, PRI)
    assert v["verdict"] == "blocked"
    assert v["reason"] == "present at the first timepoint, on tied reads"
    assert "31 reads over 4 loci" in v["detail"] and "0 of this segment's own" in v["detail"]


def test_a_first_timepoint_presence_on_its_own_reads_keeps_the_plain_reason():
    v = ct.segment_verdict([_tied("d1", "ML", "present", 18, 31)], OBS, PRI)
    assert v["reason"] == "present at the first timepoint"


def test_never_present_separates_an_absent_junction_from_an_unattributable_one():
    """block_absent never lets class reads make a segment present, so `never present` alone
    reads as the element's absence when the junction is plainly in the sample."""
    v = ct.segment_verdict([_tied("d1", "ML", "undetermined", 0, 12),
                            _tied("d2", "ML", "undetermined", 1, 36)], OBS, PRI)
    assert v["verdict"] == "no_evidence"
    assert v["reason"] == "never present on its own reads"
    assert "36 reads over 4 loci" in v["detail"] and "not distinguishable" in v["detail"]
    assert "pool" in v["detail"], "the reader needs to know the companion call disagrees here"


def test_a_candidate_carried_by_tied_reads_says_the_class_arrived_not_the_contig():
    rows = [_tied("d1", "ML", "absent", 0, 0, lam="7.4"), _tied("d2", "ML", "present", 1, 24)]
    v = ct.segment_verdict(rows, OBS, PRI)
    assert v["verdict"] == "candidate" and "tier A" in v["detail"]
    assert "any locus in the class could be the one that arrived" in v["detail"]


def test_a_candidate_on_its_own_reads_is_not_qualified():
    rows = [_tied("d1", "ML", "absent", 0, 0, lam="7.4"), _tied("d2", "ML", "present", 22, 24)]
    assert "any locus in the class" not in ct.segment_verdict(rows, OBS, PRI)["detail"]


def _call_dir(tmp_path, name, with_event=True):
    """A call dir for the _mini_run fixture: one segment on c1, with or without an in situ event."""
    d = tmp_path / name
    d.mkdir()
    pd.DataFrame([{"segment_id": "SG1", "contig": "c1", "events": "EV1"}]
                 ).to_csv(d / "segments.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"segment_id": "SG1", "timepoint": "2020-03-20", "compartment": "ML", "state": "absent",
         "n": 0, "n_left": 0, "n_right": 0, "boundaries": 0, "n_breakpoints": 2, "lam": 6.0,
         "p_miss": 0.01, "contig_state": "present", "contig_depth": 30, "contig_breadth": 0.9,
         "empty": 0, "samples": "DEEP_2020-03-20_ML"},
        {"segment_id": "SG1", "timepoint": "2020-04-10", "compartment": "ML", "state": "present",
         "n": 20, "n_left": 10, "n_right": 10, "boundaries": 2, "n_breakpoints": 2, "lam": 25.0,
         "p_miss": 0.0, "contig_state": "present", "contig_depth": 70, "contig_breadth": 0.96,
         "empty": 0, "samples": "DEEP_2020-04-10_ML"},
    ]).to_csv(d / "states.tsv", sep="\t", index=False)
    rows = ([{"event_id": "EV1", "recipient_contig": "c1", "donor_contig": "c2",
              "tier": "A", "direction": "directed", "timepoint": "2020-04-10"}]
            if with_event else [])
    pd.DataFrame(rows, columns=["event_id", "recipient_contig", "donor_contig", "tier",
                                "direction", "timepoint"]
                 ).to_csv(d / "insitu_events.tsv", sep="\t", index=False)
    pd.DataFrame(columns=["event_id", "reason"]).to_csv(d / "insitu_excluded.tsv",
                                                        sep="\t", index=False)
    return d


def test_load_call_on_an_empty_dir_gives_four_empties():
    """So a caller can read a second call dir without branching on whether one was given."""
    assert ct.load_call("", {"c1"}) == ({}, {}, [], [])


def test_compare_call_dir_puts_both_verdicts_on_every_segment(tmp_path):
    """Two call dirs, one bundle. The second called no in situ event -- the block_absent case --
    so its segment falls back to the replayed gates and says why, and cmp_differs catches it."""
    _mini_run(tmp_path)
    a = _call_dir(tmp_path, "call_a", with_event=True)
    b = _call_dir(tmp_path, "call_b", with_event=False)
    bundle, _ = _run(tmp_path, "--call-dir", str(a), "--compare-call-dir", str(b))
    assert bundle["meta"]["compare_call_dir"] == str(b)
    segs = [x for x in bundle["contigs"][0]["segments"] if x.get("segment_id") == "SG1"]
    assert segs, "the segment did not reach the bundle"
    s = segs[0]
    assert s["verdict"]["reason"].startswith("in situ event")
    assert s["verdict_cmp"]["reason"] != s["verdict"]["reason"]
    assert s["cmp_differs"] is True
    assert s["states_cmp"] and bundle["insitu_events_cmp"] == []
    assert bundle["contigs"][0]["states_cmp"]["SG1"]


def test_two_identical_call_dirs_differ_nowhere(tmp_path):
    """cmp_differs must compare the verdicts, not how each side happens to word the role."""
    _mini_run(tmp_path)
    a = _call_dir(tmp_path, "call_a")
    b = _call_dir(tmp_path, "call_b")
    bundle, _ = _run(tmp_path, "--call-dir", str(a), "--compare-call-dir", str(b))
    segs = bundle["contigs"][0]["segments"]
    assert segs and all(x["cmp_differs"] is False for x in segs if "cmp_differs" in x)


def test_without_compare_call_dir_no_segment_carries_a_second_verdict(tmp_path):
    _mini_run(tmp_path)
    bundle, _ = _run(tmp_path, "--call-dir", str(_call_dir(tmp_path, "call_a")))
    assert bundle["meta"]["compare_call_dir"] == ""
    assert all("verdict_cmp" not in x for x in bundle["contigs"][0]["segments"])


def test_a_compare_dir_with_no_states_is_reported_not_silently_empty(tmp_path):
    _mini_run(tmp_path)
    _, err = _run(tmp_path, "--call-dir", str(_call_dir(tmp_path, "call_a")),
                  "--compare-call-dir", str(tmp_path / "nowhere"))
    assert "gave no states" in err
