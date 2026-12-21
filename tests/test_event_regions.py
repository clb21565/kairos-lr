"""tools/event_regions.py: the cut sequence, and the features in both coordinate systems."""

import csv
import os
import random
import sys

import pysam
import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "tools"))
import event_regions as er  # noqa: E402


def write_run(tmp_path, seg_end=9000, contig_len=20000):
    d = tmp_path
    det = d / "results" / "detect"
    feat = det / "cat.features"
    feat.mkdir(parents=True)
    rnd = random.Random(7)
    seqs = {c: "".join(rnd.choice("ACGT") for _ in range(contig_len)) for c in ("cR", "cD")}
    fa = det / "cat.fa"
    fa.write_text("".join(f">{c}\n{s}\n" for c, s in seqs.items()))
    pysam.faidx(str(fa))
    (feat / "breakpoints.tsv").write_text(
        "bp_id\tcontig\tpos\tside\twindow_start\twindow_end\tflank_bp\n"
        f"BP1\tcR\t6000\tL\t5925\t6075\t1000\nBP2\tcR\t{seg_end}\tR\t1\t2\t1000\n"
        "BP3\tcD\t6000\tL\t5925\t6075\t1000\n")
    (feat / "junction_classes.tsv").write_text(
        "bp_id\tjunction_class\tstatus\tn_loci\tn_contigs\tn_bps\n"
        "BP1\tJC1\tunique\t1\t1\t1\nBP2\tJC1\tunique\t1\t1\t1\nBP3\tJC2\tshared\t4\t4\t4\n")
    (feat / "empty_sites.tsv").write_text(
        "es_id\tcontig\tshared_start\tshared_end\tleft_start\tright_end\tjunction_pos\n"
        f"ES1\tcR\t6000\t{seg_end}\t5500\t{seg_end + 500}\t500\n")
    call = d / "results" / "call"
    call.mkdir(parents=True)
    (call / "insitu_events.tsv").write_text(
        "group\ttimepoint\tevent_id\tdirection\ttier\trecipient_segment\tdonor_segment\n"
        "G\t1\tEV1\tdirected\tA\tSG1\tSG2\nG\t1\tEV2\tunresolved\tB\tSG1\tSG2\n")
    (call / "segments.tsv").write_text(
        "segment_id\tcontig\tbp_left\tbp_right\tempty_site\tshared_start\tshared_end\n"
        f"SG1\tcR\tBP1\tBP2\tES1\t6000\t{seg_end}\nSG2\tcD\tBP3\t\t\t6000\t{seg_end}\n")
    return d, seqs, fa


def run(d, out, *extra):
    er.main(["--call-dir", str(d / "results" / "call"),
             "--features", str(d / "results" / "detect" / "cat.features"),
             "--out", str(out), *extra])
    with open(out / "regions.tsv") as f:
        return {r["name"]: r for r in csv.DictReader(f, delimiter="\t")}


def beds(out, name):
    rows = []
    for line in open(out / name):
        if line.startswith("track"):
            continue
        p = line.rstrip("\n").split("\t")
        rows.append((p[0], int(p[1]), int(p[2]), p[3]))
    return rows


def test_sequence_matches_the_catalogue_and_coords_agree(tmp_path):
    d, seqs, fa = write_run(tmp_path)
    out = tmp_path / "out"
    rows = run(d, out, "--flank", "5000")
    assert set(rows) == {"EV1.recipient", "EV1.donor"}          # tier A only, EV2 is tier B
    r = rows["EV1.recipient"]
    assert (int(r["region_start"]), int(r["region_end"])) == (1000, 14000)
    assert int(r["segment_start_local"]) == 5000 and int(r["segment_len"]) == 3000
    got = pysam.FastaFile(str(out / "regions.fa")).fetch("EV1.recipient")
    assert got == seqs["cR"][1000:14000]

    loc = {n: (s, e) for c, s, e, n in beds(out, "local.bed") if c == "EV1.recipient"}
    cat = {n.split(":", 1)[1]: (s, e) for c, s, e, n in beds(out, "catalogue.bed")
           if n.startswith("EV1.recipient:")}
    assert loc["segment:SG1"] == (5000, 8000) and cat["segment:SG1"] == (6000, 9000)
    for name, (s, e) in loc.items():                            # local = catalogue - region start
        assert (s + 1000, e + 1000) == cat[name], name
    assert "bp:BP1:L:unique" in loc and "bp:BP2:R:unique" in loc
    # the empty site is its two flank blocks, not junction_pos (which indexes the ES sequence)
    assert loc["empty:ES1:left"] == (4500, 5000) and loc["empty:ES1:right"] == (8000, 8500)
    assert not any("empty:ES1\t" in n for _, _, _, n in beds(out, "local.bed"))


def test_flank_is_clipped_at_contig_ends(tmp_path):
    d, seqs, fa = write_run(tmp_path, seg_end=19000, contig_len=20000)
    out = tmp_path / "out"
    rows = run(d, out, "--flank", "5000")
    r = rows["EV1.recipient"]
    assert (int(r["region_start"]), int(r["region_end"])) == (1000, 20000)
    assert r["flank_clipped"] == "R"
    assert pysam.FastaFile(str(out / "regions.fa")).get_reference_length("EV1.recipient") == 19000


def test_one_region_per_place_with_its_events_listed(tmp_path):
    """EV1 and EV2 share both segments: the sequence is cut once and both events are named."""
    d, seqs, fa = write_run(tmp_path)
    out = tmp_path / "out"
    rows = run(d, out, "--tier", "any")
    assert set(rows) == {"EV1.recipient", "EV1.donor"}
    assert rows["EV1.recipient"]["events"] == "EV1.recipient,EV2.recipient"


def test_sides_and_empty_selection(tmp_path):
    d, seqs, fa = write_run(tmp_path)
    assert set(run(d, tmp_path / "r", "--sides", "recipient")) == {"EV1.recipient"}
    with pytest.raises(SystemExit):
        run(d, tmp_path / "x", "--direction", "directed", "--tier", "B")


# ---------------------------------------------------------------- dotplots

def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def dot_run(tmp_path, rec_seq, don_seq, seg=(6000, 9000), **kw):
    """A run whose two contigs are given explicitly, then --dotplot over it."""
    d = tmp_path
    det = d / "results" / "detect"
    feat = det / "cat.features"
    feat.mkdir(parents=True)
    fa = det / "cat.fa"
    fa.write_text(f">cR\n{rec_seq}\n>cD\n{don_seq}\n")
    pysam.faidx(str(fa))
    (feat / "breakpoints.tsv").write_text(
        "bp_id\tcontig\tpos\tside\twindow_start\twindow_end\tflank_bp\n"
        f"BP1\tcR\t{seg[0]}\tL\t1\t2\t1000\nBP2\tcR\t{seg[1]}\tR\t1\t2\t1000\n")
    (feat / "empty_sites.tsv").write_text(
        "es_id\tcontig\tshared_start\tshared_end\tleft_start\tright_end\tjunction_pos\n")
    call = d / "results" / "call"
    call.mkdir(parents=True)
    (call / "insitu_events.tsv").write_text(
        "group\ttimepoint\tevent_id\tdirection\ttier\trecipient_segment\tdonor_segment\n"
        "G\t1\tEV1\tdirected\tA\tSG1\tSG2\n")
    (call / "segments.tsv").write_text(
        "segment_id\tcontig\tbp_left\tbp_right\tempty_site\tshared_start\tshared_end\n"
        f"SG1\tcR\tBP1\tBP2\t\t{seg[0]}\t{seg[1]}\nSG2\tcD\t\t\t\t{seg[0]}\t{seg[1]}\n")
    out = d / "out"
    er.main(["--call-dir", str(call), "--features", str(feat), "--out", str(out),
             "--flank", "5000", "--dotplot", *[str(x) for kv in kw.items() for x in kv]])
    paf = [l.split("\t") for l in (out / "pairs.paf").read_text().splitlines() if l]
    return out, paf, (out / "dotplots.html").read_text()


def seqs_for(elem_len=3000, flank=6000, seed=3):
    rnd = random.Random(seed)
    r = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))
    return r, r(elem_len)


def test_element_aligns_only_inside_the_segment(tmp_path):
    r, elem = seqs_for()
    rec = r(6000) + elem + r(6000)
    don = r(6000) + elem + r(6000)          # different flanks, same element
    out, paf, page = dot_run(tmp_path, rec, don)
    assert len(paf) == 1 and paf[0][4] == "+"
    assert "0%</b> of it outside" in page and "warn" not in page.split("<main")[1]


def test_shared_genome_shows_alignment_through_the_flanks(tmp_path):
    r, elem = seqs_for()
    whole = r(6000) + elem + r(6000)
    out, paf, page = dot_run(tmp_path, whole, whole)    # the same contig twice
    frac = int(page.split("aligned, <b>")[1].split("%")[0])
    assert frac > 50, f"a genome pair should align mostly outside the segment, got {frac}%"
    assert "warn" in page.split("<main")[1]


def test_minus_strand_blocks_stay_in_forward_coordinates(tmp_path):
    r, elem = seqs_for()
    rec = r(6000) + elem + r(6000)
    don = r(6000) + revcomp(elem) + r(6000)
    out, paf, page = dot_run(tmp_path, rec, don)
    assert len(paf) == 1 and paf[0][4] == "-"
    q_st, q_en = int(paf[0][2]), int(paf[0][3])
    assert 4900 <= q_st <= 5100 and 7900 <= q_en <= 8100    # the element, in donor-region coords
    assert "0%</b> of it outside" in page


def test_unrelated_regions_report_no_alignment(tmp_path):
    r, elem = seqs_for()
    out, paf, page = dot_run(tmp_path, r(15000), r(15000))
    assert paf == []
    assert "no alignment" in page


def test_blocks_walk_the_cigar_both_ways():
    class H:
        def __init__(self, strand):
            self.r_st, self.q_st, self.q_en, self.strand = 100, 200, 260, strand
            self.blen = 60
            self.cigar = [[20, 0], [5, 2], [10, 0], [5, 1], [25, 0]]   # M, D(target), M, I(query), M
    plus = er.blocks(H(1))
    assert plus == [(100, 200, 20), (125, 220, 10), (135, 235, 25)]
    minus = er.blocks(H(-1))
    # the query walks down from q_en, so each block's start is its lower forward coordinate
    assert minus == [(100, 240, 20), (125, 230, 10), (135, 200, 25)]
