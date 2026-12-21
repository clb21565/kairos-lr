"""scripts/kairos-dd-v2.py: which contig pairs are called duplicates before regions are called."""
import os
import subprocess
import sys

import pandas as pd
import pytest

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "kairos-dd-v2.py")


def build(tmp_path, shared, own_a, own_b, n_orfs=None):
    """Two contigs sharing `shared` orf clusters, with `own_*` of their own each."""
    na = shared + own_a
    nb = shared + own_b
    rows = []
    for i in range(1, shared + 1):                 # one cluster per shared orf, A as the rep
        rows += [(f"A_{i}", f"A_{i}"), (f"A_{i}", f"B_{i}")]
    for i in range(shared + 1, na + 1):
        rows.append((f"A_{i}", f"A_{i}"))
    for i in range(shared + 1, nb + 1):
        rows.append((f"B_{i}", f"B_{i}"))
    clust = tmp_path / "clusts.tsv"
    clust.write_text("".join(f"{r}\t{m}\n" for r, m in rows))

    coords, fai = tmp_path / "coords.tsv", tmp_path / "fa.fai"
    coords.write_text("".join(
        f"{c}_{i}\t{i * 1000}\t{i * 1000 + 900}\t+\tx\n"
        for c, n in (("A", na), ("B", nb)) for i in range(1, n + 1)))
    fai.write_text(f"A\t{na * 1000}\t0\t60\t61\nB\t{nb * 1000}\t0\t60\t61\n")
    return clust, coords, fai


def run(tmp_path, clust, coords, fai, *extra):
    prefix = str(tmp_path / "out")
    r = subprocess.run([sys.executable, SCRIPT, "--input_clust_file", str(clust),
                        "--coords_file", str(coords), "--contigMD", str(fai),
                        "--minimum_orfs", "2", "--out_prefix", prefix, *extra],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    red = pd.read_csv(prefix + "_redundant_overlaps.tsv", sep="\t")
    keep = pd.read_csv(prefix + "_deduplicated_overlaps.tsv", sep="\t")
    return red, keep


def test_default_keeps_a_pair_with_one_unshared_orf_each(tmp_path):
    """3 of 4 orfs shared: at max_overlap 1 this is not a duplicate."""
    red, keep = run(tmp_path, *build(tmp_path, shared=3, own_a=1, own_b=1), "--max_overlap", "1")
    assert len(red) == 0 and len(keep) > 0


def test_default_removes_a_fully_contained_pair(tmp_path):
    """every orf of the smaller contig is shared: a duplicate at 1.0, as it always was."""
    red, keep = run(tmp_path, *build(tmp_path, shared=4, own_a=3, own_b=0), "--max_overlap", "1")
    assert len(red) > 0 and len(keep) == 0


def test_min_unshared_orfs_removes_the_pair_the_fraction_keeps(tmp_path):
    red, keep = run(tmp_path, *build(tmp_path, shared=3, own_a=1, own_b=1),
                    "--max_overlap", "1", "--min_unshared_orfs", "1")
    assert len(red) > 0 and len(keep) == 0


def test_min_unshared_orfs_zero_changes_nothing(tmp_path):
    """The default must be exactly the behaviour kairos has always had."""
    args = build(tmp_path, shared=3, own_a=1, own_b=1)
    a, _ = run(tmp_path, *args, "--max_overlap", "1")
    b, _ = run(tmp_path, *args, "--max_overlap", "1", "--min_unshared_orfs", "0")
    assert len(a) == len(b) == 0


def test_a_count_does_not_punish_a_short_contig(tmp_path):
    """4 orfs with 1 of its own is 0.75 shared; 40 with 1 of its own is 0.975. A fraction
    splits these two, although each has exactly one gene the pair does not share; a count
    treats them alike."""
    cases = {}
    for lab, shared in (("short", 3), ("long", 39)):
        d = tmp_path / lab
        d.mkdir()
        cases[lab] = (d, build(d, shared=shared, own_a=1, own_b=1))

    for lab, (d, args) in cases.items():
        red, _ = run(d, *args, "--max_overlap", "0.9")
        assert (len(red) > 0) == (lab == "long"), f"{lab}: the fraction should split these"
    for lab, (d, args) in cases.items():
        red, _ = run(d, *args, "--max_overlap", "1", "--min_unshared_orfs", "1")
        assert len(red) > 0, f"{lab}: the count should remove both"
