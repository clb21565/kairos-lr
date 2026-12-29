"""count_features.py --threads / --chunk: the same bytes as one process, and no hang when one dies."""

import os
import signal
import sys
from concurrent.futures.process import BrokenProcessPool

import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))
sys.path.insert(0, HERE)
import count_features as cf  # noqa: E402
from test_slice_run import run  # noqa: E402,F401  (fixture: a finished toy run, counted)

TABLES = {"--out-breakpoints": "breakpoint", "--out-classes": "junction_class",
          "--out-empty-sites": "empty_site", "--out-contigs": "contig"}


def count(run, out, *extra):
    feat = run / "results" / "detect" / "cat.features"
    out.mkdir()
    cf.main(["--bam", str(run / "results" / "assess" / "S1" / "S1.bam"), "--sample", "S1",
             "--read-type", "ont", "--overhang", "100",
             "--breakpoints", str(feat / "breakpoints.tsv"), "--flanks", str(feat / "flanks.bed"),
             "--empty-sites", str(feat / "empty_sites.tsv"), "--contigs", str(feat / "contigs.bed"),
             "--junction-loci", str(feat / "junction_loci.tsv"), *extra,
             *(x for o, k in TABLES.items() for x in (o, str(out / k)))])
    return {k: (out / k).read_bytes() for k in TABLES.values()}


def test_same_bytes_as_the_full_run(run, tmp_path):
    want = {k: (run / "results" / "assess" / "S1" / f"S1.{k}_counts.tsv").read_bytes()
            for k in TABLES.values()}
    assert count(run, tmp_path / "one") == want
    assert count(run, tmp_path / "two", "--threads", "2", "--chunk", "1") == want


def test_mean_read_len_uses_the_same_reads(run, tmp_path, monkeypatch):
    """It comes from the first MAX_LENGTHS reads met, so workers' reads must be taken in order."""
    whole = count(run, tmp_path / "all")["breakpoint"]
    monkeypatch.setattr(cf, "MAX_LENGTHS", 3)
    want = count(run, tmp_path / "one", "--chunk", "1000")
    assert want["breakpoint"] != whole           # the cap bites on this data
    assert count(run, tmp_path / "two", "--threads", "2", "--chunk", "1") == want


def test_a_killed_worker_is_an_error(run, tmp_path, monkeypatch):
    monkeypatch.setitem(cf.COUNT, "breakpoints", lambda c, i: os.kill(os.getpid(), signal.SIGKILL))
    with pytest.raises(BrokenProcessPool):
        count(run, tmp_path / "dead", "--threads", "2")
    assert not os.listdir(tmp_path / "dead")
