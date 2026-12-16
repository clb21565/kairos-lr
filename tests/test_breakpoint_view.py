"""Tests for tools/breakpoint_view.py: the empty-site evidence drawn beside the carrier reads."""

import argparse
import importlib.util
import os
import re

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "breakpoint_view", os.path.join(HERE, "..", "tools", "breakpoint_view.py"))
bv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bv)

CONTIG, LEN = "c1", 20000
S, E = 5000, 9000          # the shared segment: an empty-site read jumps S -> E

ARGS = argparse.Namespace(empty_tolerance=50, overhang=25, junction_min_mapq=1, max_insert=1000,
                          min_mapq=20, min_clip=20, clip_tol=10, zoom=250, max_reads=150)


def bam_with(tmp_path, reads):
    """reads: dicts with name, pos, cigar and optionally sa, mate_pos, tlen, flag_extra."""
    header = {"HD": {"VN": "1.0"}, "SQ": [{"SN": CONTIG, "LN": LEN}]}
    unsorted = str(tmp_path / "u.bam")
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for r in reads:
            a = pysam.AlignedSegment()
            a.query_name = r["name"]
            a.reference_id = 0
            a.reference_start = r["pos"]
            a.cigarstring = r["cigar"]
            a.mapping_quality = r.get("mapq", 60)
            n = sum(int(x) for x in re.findall(r"(\d+)[MIS=X]", r["cigar"]))
            a.query_sequence = "A" * n
            a.query_qualities = pysam.qualitystring_to_array("I" * n)
            a.flag = r.get("flag", 0)
            if "mate_pos" in r:
                a.next_reference_id = 0
                a.next_reference_start = r["mate_pos"]
                a.template_length = r["tlen"]
            if "sa" in r:
                a.set_tag("SA", r["sa"])
            out.write(a)
    path = str(tmp_path / "r.bam")
    pysam.sort("-o", path, unsorted)
    pysam.index(path)
    return pysam.AlignmentFile(path)


def test_deletion_read_supports_the_empty_site(tmp_path):
    bam = bam_with(tmp_path, [{"name": "del", "pos": S - 60, "cigar": f"60M{E - S}D60M"}])
    assert bv.empty_support(bam, CONTIG, S, E, ARGS)["split"] == {"del"}


def test_split_read_with_an_sa_at_the_other_breakpoint(tmp_path):
    # this piece ends at S, its SA piece starts at E on the same strand
    bam = bam_with(tmp_path, [{"name": "split", "pos": S - 60, "cigar": "60M60S",
                               "sa": f"{CONTIG},{E + 1},+,60S60M,60,0;"}])
    assert bv.empty_support(bam, CONTIG, S, E, ARGS)["split"] == {"split"}


def test_pair_across_the_segment_with_a_long_insert(tmp_path):
    # forward mate ends at S, reverse mate starts at E: the insert is the segment longer
    bam = bam_with(tmp_path, [{"name": "pair", "pos": S - 150, "cigar": "150M", "flag": 99,
                               "mate_pos": E + 10, "tlen": (E - S) + 310}])
    assert bv.empty_support(bam, CONTIG, S, E, ARGS)["pairs"] == {"pair"}


def test_a_carrier_read_is_not_empty_evidence(tmp_path):
    """A read spanning the left breakpoint into the segment says the segment is there."""
    bam = bam_with(tmp_path, [{"name": "carrier", "pos": S - 75, "cigar": "150M"}])
    emp = bv.empty_support(bam, CONTIG, S, E, ARGS)
    assert emp["names"] == set()
    bp = bv.breakpoint_reads(bam, CONTIG, S, ARGS, emp["names"])
    assert (bp["span"], bp["empty"]) == (1, 0)


def test_an_empty_read_is_marked_in_the_read_view(tmp_path):
    bam = bam_with(tmp_path, [{"name": "del", "pos": S - 60, "cigar": f"60M{E - S}D60M"}])
    emp = bv.empty_support(bam, CONTIG, S, E, ARGS)
    bp = bv.breakpoint_reads(bam, CONTIG, S, ARGS, emp["names"])
    assert bp["empty"] == 1
    assert [r[7] for r in bp["reads"]] == [1]


def test_carrier_fraction_prefers_the_counted_evidence():
    track = {"bps": {"BP1": {"span": 6}, "BP2": {"span": 8}},
             "empty": {"n": 3, "counted": {"empty": 6}}}
    assert bv.carrier_fraction(track) == 0.7          # 14 / (14 + 6), not 14 / 17
    track["empty"]["counted"] = {}
    assert bv.carrier_fraction(track) == 0.824        # falls back to what was found here
    assert bv.carrier_fraction({"bps": {}, "empty": {"n": 0, "counted": {}}}) is None
