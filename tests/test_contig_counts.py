"""tools/contig_counts.py: the contig table count_features.py writes, byte for byte, in parallel."""

import os
import sys

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "tools"))
sys.path.insert(0, HERE)
import contig_counts as cc  # noqa: E402
from test_slice_run import run  # noqa: E402,F401  (fixture: a finished toy run, counted)


def test_matches_count_features(run, tmp_path):
    sdir = run / "results" / "assess" / "S1"
    out = tmp_path / "S1.contig_counts.tsv"
    cc.main(["--bam", str(sdir / "S1.bam"), "--sample", "S1", "--read-type", "ont",
             "--contigs", str(run / "results" / "detect" / "cat.features" / "contigs.bed"),
             "--min-mapq", "20", "--threads", "2", "--chunk", "1", "--out", str(out)])
    assert out.read_text() == (sdir / "S1.contig_counts.tsv").read_text()
    assert not os.path.exists(str(out) + ".tmp")
