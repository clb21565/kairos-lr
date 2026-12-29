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
