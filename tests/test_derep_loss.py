"""tools/derep_loss.py: what containment dereplication discarded."""
import importlib.util
import os
import random
import sys

import numpy as np
import pandas as pd
import pytest

_p = os.path.join(os.path.dirname(__file__), "..", "tools", "derep_loss.py")
_s = importlib.util.spec_from_file_location("derep_loss", _p)
dl = importlib.util.module_from_spec(_s)
sys.modules["derep_loss"] = dl
_s.loader.exec_module(dl)


def seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_read_clusters_drops_the_self_row():
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as f:
        f.write("R1\tR1\nR1\tM1\nR1\tM2\nR2\tR2\n")
        path = f.name
    c = dl.read_clusters(path)
    assert c == {"R1": ["M1", "M2"]}          # R2 has no member of its own


def test_contained_is_one_when_the_member_is_inside_the_rep():
    rng = random.Random(0)
    g = seq(5000, rng)
    rep = np.unique(dl.kmers(g.encode(), 31))
    mem = np.unique(dl.kmers(g[:2000].encode(), 31))
    assert dl.contained(mem, rep) == 1.0


def test_contained_measures_the_part_that_left_the_catalogue():
    """-c 0.6 removes a contig when 60% of it aligns, so 40% of it can simply vanish."""
    rng = random.Random(1)
    g = seq(10000, rng)
    rep = np.unique(dl.kmers(g[:6000].encode(), 31))
    mem = np.unique(dl.kmers(g[:10000].encode(), 31))     # 60% inside, 40% beyond
    assert 0.55 < dl.contained(mem, rep) < 0.65


def test_contained_of_an_empty_member_is_nan():
    assert np.isnan(dl.contained(np.array([], dtype=np.uint64), np.array([1], dtype=np.uint64)))


def test_end_to_end_reports_the_lost_fraction(tmp_path, capsys):
    rng = random.Random(2)
    g = seq(12000, rng)
    fa = tmp_path / "raw.fasta"
    fa.write_text(f">R1\n{g[:7000]}\n>M1\n{g[:12000]}\n>M2\n{g[:7000]}\n")
    cl = tmp_path / "clusters.tsv"
    cl.write_text("R1\tR1\nR1\tM1\nR1\tM2\n")
    out = tmp_path / "loss.tsv"
    dl.main(["--catalogue", str(fa), "--clusters", str(cl), "--out", str(out)])
    df = pd.read_csv(out, sep="\t").set_index("member")
    assert df.loc["M2", "held_by_rep"] == 1.0            # identical: nothing lost
    assert 0.5 < df.loc["M1", "held_by_rep"] < 0.65      # the long one lost its tail
    err = capsys.readouterr().err
    assert "removed members checked" in err and "left the catalogue" in err


def test_exits_when_no_cluster_has_members(tmp_path):
    fa = tmp_path / "raw.fasta"
    fa.write_text(">R1\nACGT\n")
    cl = tmp_path / "clusters.tsv"
    cl.write_text("R1\tR1\n")
    with pytest.raises(SystemExit):
        dl.main(["--catalogue", str(fa), "--clusters", str(cl)])
