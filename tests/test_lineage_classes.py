"""tools/lineage_classes.py: selecting the classes placed inside a lineage, at any rank."""
import os
import subprocess
import sys

import pytest

TOOL = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "tools", "lineage_classes.py")
sys.path.insert(0, os.path.dirname(TOOL))
from lineage_classes import members_of  # noqa: E402

MYXO = "d__Bacteria;p__Myxococcota;c__Polyangia;o__Polyangiales;f__Polyangiaceae;g__Sorangium"
MYXO_A = "d__Bacteria;p__Myxococcota A;c__UBA796;o__UBA796"
OTHER = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales"
SHARED = "d__Bacteria;p__Pseudomonadota;c__Polyangia"  # same name, other phylum: ambiguous


def lineages(*pairs):
    from host_consensus import parse_lineage
    return {c: parse_lineage(l) for c, l in pairs}


def test_members_include_every_rank_below_the_ancestor():
    tax = lineages(("c1", MYXO), ("c2", OTHER))
    names, ambiguous = members_of(tax, "Myxococcota")
    assert {"Myxococcota", "Polyangia", "Polyangiales", "Sorangium"} <= names
    assert "Gammaproteobacteria" not in names
    assert "Bacteria" not in names, "the domain is above the ancestor, not inside it"
    assert not ambiguous


def test_gtdb_split_counts_as_the_taxon_unless_exact():
    tax = lineages(("c1", MYXO_A))
    names, _ = members_of(tax, "Myxococcota")
    assert {"Myxococcota A", "UBA796"} <= names
    exact, _ = members_of(tax, "Myxococcota", exact=True)
    assert not exact


def test_a_name_on_both_sides_is_refused_not_included():
    tax = lineages(("c1", MYXO), ("c2", SHARED))
    names, ambiguous = members_of(tax, "Myxococcota")
    assert "Polyangia" in ambiguous
    assert "Polyangia" not in names
    assert "Polyangiales" in names


def write(path, rows):
    path.write_text("".join("\t".join(r) + "\n" for r in rows))
    return str(path)


@pytest.fixture
def inputs(tmp_path):
    tax = write(tmp_path / "tax.tsv", [
        ("ctg1", MYXO), ("ctg2", MYXO_A), ("ctg3", OTHER)])
    hosts = write(tmp_path / "hosts.tsv", [
        ("junction_class", "n_assigned", "consensus_rank", "consensus_taxon",
         "consensus_rank_informative", "consensus_taxon_informative"),
        ("JC1", "3", "phylum", "Myxococcota", "phylum", "Myxococcota"),
        ("JC2", "4", "class", "Polyangia", "class", "Polyangia"),
        ("JC3", "2", "order", "Polyangiales", "order", "Polyangiales"),
        ("JC4", "9", "phylum", "Pseudomonadota", "phylum", "Pseudomonadota"),
        ("JC5", "1", "class", "Polyangia", "class", "Polyangia"),  # too few candidates
    ])
    return tax, hosts, tmp_path


def run(args):
    return subprocess.run([sys.executable, TOOL] + args, capture_output=True, text=True)


def test_selects_class_and_order_ranks_that_the_rank_filter_would_miss(inputs):
    tax, hosts, tmp = inputs
    out = str(tmp / "ids.txt")
    r = run(["--class-hosts", hosts, "--taxonomy", tax, "--within", "Myxococcota",
             "--min-assigned", "2", "--out", out])
    assert r.returncode == 0, r.stderr
    ids = open(out).read().split()
    assert ids == ["JC1", "JC2", "JC3"], "a phylum-equality filter would return JC1 alone"
    assert "JC4" not in ids and "JC5" not in ids
    assert "3 classes within Myxococcota" in r.stderr


def test_min_assigned_is_applied(inputs):
    tax, hosts, tmp = inputs
    out = str(tmp / "ids.txt")
    run(["--class-hosts", hosts, "--taxonomy", tax, "--within", "Myxococcota",
         "--min-assigned", "1", "--out", out])
    assert open(out).read().split() == ["JC1", "JC2", "JC3", "JC5"]


def test_unknown_taxon_fails_loudly(inputs):
    tax, hosts, tmp = inputs
    r = run(["--class-hosts", hosts, "--taxonomy", tax, "--within", "Nonexistentota",
             "--out", str(tmp / "ids.txt")])
    assert r.returncode != 0
    assert "no lineage" in r.stderr
    assert not os.path.exists(str(tmp / "ids.txt")), "a failed selection writes no id file"
