"""Tests for tools/event_dossier.py (the reviewable table behind a set of in situ calls)."""

import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "event_dossier", os.path.join(HERE, "..", "tools", "event_dossier.py"))
ed = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ed)

HITS = {"c1": [("mphA", 5100, 6000),      # inside the segment
               ("sul1", 1000, 1800),      # host context
               ("repA", None, None)]}     # no coordinates: cannot be placed


def test_a_gene_inside_the_segment_is_the_element():
    assert ed.genes_in(HITS, "c1", 5000, 9000, inside=True) == ["mphA"]


def test_a_gene_outside_the_segment_is_host_context():
    assert ed.genes_in(HITS, "c1", 5000, 9000, inside=False) == ["repA", "sul1"]


def test_an_unplaced_hit_is_never_counted_as_the_element():
    """Without coordinates a hit cannot be claimed for the segment, so it falls to context."""
    assert "repA" not in ed.genes_in(HITS, "c1", 5000, 9000, inside=True)


def test_a_segment_without_coordinates_leaves_every_hit_in_context():
    assert ed.genes_in(HITS, "c1", None, None, inside=True) == []
    assert len(ed.genes_in(HITS, "c1", None, None, inside=False)) == 3


def test_contigs_linked_by_events_form_one_family():
    comp = ed.components([("a", "b"), ("b", "c"), ("x", "y")])
    assert sorted(sorted(c) for c in comp) == [["a", "b", "c"], ["x", "y"]]


def test_gene_name_from_a_card_title_and_a_plain_one():
    assert ed.gene_name("gb|AAA12345|ARO:3000001|mphA [Escherichia coli]") == "mphA"
    assert ed.gene_name("RepA_plasmid_protein some description") == "RepA_plasmid_protein"


def test_repeated_genes_are_counted_not_repeated():
    assert ed.fmt_genes(["mphA", "mphA", "sul1"]) == "mphA x2,sul1".replace(" ", "")
    assert ed.fmt_genes([]) == ""
    assert ed.fmt_genes([f"g{i}" for i in range(8)], limit=3).endswith("...")
