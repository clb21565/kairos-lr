import os
import random
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools"))
import shared_junctions as sj  # noqa: E402
from junction_kmers import rc  # noqa: E402


def rand(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def test_place_both_strands():
    host, elem = rand(200, 1), rand(200, 2)
    q = host + elem                      # junction at 200, element to the right
    offs = sj.junction_offsets(q, 200, 31, 12)
    assert sj.place(q, offs, 31) == [(8, 200, "+")]
    other = rand(50, 3) + rc(q) + rand(50, 4)   # same junction, reverse strand, at 50 + 200
    (n, pos, strand), = sj.place(other, offs, 31)
    assert (n, pos, strand) == (8, 250, "-")


def test_main_finds_shared_contig(tmp_path):
    host, elem = rand(400, 5), rand(400, 6)
    q = host + elem + rand(300, 7)              # segment 400-800 on Q
    o = rand(100, 8) + rc(host[-200:] + elem)   # same left junction, reversed, at 100 + 400 = 500
    u = rand(600, 9)
    (tmp_path / "cat.fa").write_text(f">Q\n{q}\n>O\n{o}\n>U\n{u}\n")
    seg = pd.DataFrame([
        dict(segment_id="S1", contig="Q", bp_left="B1", bp_right="B2", empty_site="", shared_start=400,
             shared_end=800, region_type="_internal_", events="E1"),
        dict(segment_id="S2", contig="O", bp_left="", bp_right="B3", empty_site="", shared_start=100,
             shared_end=500, region_type="_edge_", events="E1"),
        dict(segment_id="S3", contig="U", bp_left="B4", bp_right="", empty_site="", shared_start=10,
             shared_end=300, region_type="_edge_", events="E2")])
    call = tmp_path / "call"
    call.mkdir()
    seg.to_csv(call / "segments.tsv", sep="\t", index=False)
    pd.DataFrame([dict(event_id="E1", segment_1="S1", segment_2="S2"),
                  dict(event_id="E2", segment_1="S3", segment_2="S2")]).to_csv(
        call / "event_segments.tsv", sep="\t", index=False)
    pd.DataFrame([dict(segment_id=s, timepoint="t1", compartment="A", state=x, n_span=n)
                  for s, x, n in (("S1", "absent", 0), ("S2", "present", 7))]).to_csv(
        call / "states.tsv", sep="\t", index=False)
    jk = tmp_path / "jk"
    jk.mkdir()
    (jk / "flag.txt").write_text("S1\nS9\n")
    pd.DataFrame([dict(kmer="A" * 31, segment_id="S1", side="left", kind="junction")]).to_csv(
        jk / "patterns.tsv", sep="\t", index=False)
    pd.DataFrame([dict(segment_id="S1", side="left", kind="junction", reads=2, labels="O,Q")]).to_csv(
        jk / "catalogue.tsv", sep="\t", index=False)
    out = tmp_path / "out.tsv"
    sj.main(["--jk-dir", str(jk), "--call-dir", str(call), "--fasta", str(tmp_path / "cat.fa"),
             "--anchor", "U", "--out", str(out)])
    d = pd.read_csv(out, sep="\t", keep_default_na=False)
    left = d[d["side"] == "left"].set_index("contig")
    assert set(left.index) == {"Q", "O"}
    assert left.at["O", "junction_pos"] == 500 and left.at["O", "strand"] == "-"
    assert left.at["O", "element_dir"] == -1 and left.at["Q", "element_dir"] == 1
    assert left.at["O", "segment"] == "S2" and left.at["O", "segment_end"] == "right"
    assert "present(7)" in left.at["O", "states"]
    assert left.at["O", "event_with_anchor"] and left.at["O", "event_with_query"]
