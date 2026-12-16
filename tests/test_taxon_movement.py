"""Tests for tools/taxon_movement.py (events as movement between groups of organisms)."""

import importlib.util
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "taxon_movement", os.path.join(HERE, "..", "tools", "taxon_movement.py"))
tm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tm)

MYXO = "Bacteria;Myxococcota;Polyangia;Polyangiales;;;"
PSEUDO = "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;;;"
# (name, rank index) -> full lineage, as the taxonomy table would give it
ANC = {("Polyangia", 2): ["Bacteria", "Myxococcota", "Polyangia", "", "", "", ""]}


def test_a_named_contig_places_itself():
    assert tm.place(MYXO, "", "", "p", {}) == ("Myxococcota", "contig")


def test_an_unnamed_contig_is_placed_by_the_consensus_at_the_same_rank():
    assert tm.place("", "Myxococcota", "p", "p", {}) == ("Myxococcota", "consensus")


def test_a_consensus_deeper_than_the_rank_is_climbed_through_the_taxonomy():
    """resolve agreed at class; asked for phylum, so its parent has to be looked up."""
    assert tm.place("", "Polyangia", "c", "p", ANC) == ("Myxococcota", "consensus")


def test_a_consensus_deeper_than_the_rank_cannot_be_climbed_without_the_table():
    assert tm.place("", "Polyangia", "c", "p", {}) == (tm.UNPLACED, "unplaced")


def test_a_consensus_shallower_than_the_rank_cannot_answer_it():
    """Agreement only at phylum says nothing about which class received it."""
    assert tm.place("", "Myxococcota", "p", "c", ANC) == (tm.UNPLACED, "unplaced")


def test_the_contigs_own_lineage_wins_over_the_consensus():
    assert tm.place(MYXO, "Pseudomonadota", "p", "p", {})[1] == "contig"


def events(*rows):
    cols = ["event_id", "timepoint", "tier", "direction", "recipient_lineage", "donor_lineage",
            "recipient_host_taxon", "recipient_host_rank", "recipient_contig", "donor_contig",
            "recipient_reads"]
    return pd.DataFrame([dict(zip(cols, r)) for r in rows], columns=cols)


class Args:
    rank = "p"
    taxonomy = ""


def test_an_edge_counts_events_pairs_and_how_they_were_placed():
    ev = events(
        ("E1", "2020-04-10", "A", "directed", "", PSEUDO, "Polyangia", "c", "c1", "d1", "12"),
        ("E2", "2020-04-10", "B", "directed", "", PSEUDO, "Polyangia", "c", "c2", "d1", "8"),
        ("E3", "2020-04-03", "B", "directed", MYXO, PSEUDO, "", "", "c3", "d2", "20"),
    )
    t = tm.build(ev, type("A", (Args,), {"taxonomy": ""})())
    # without a taxonomy table the two consensus-at-class events cannot reach phylum
    assert list(t["recipient_source"]) == ["unplaced", "unplaced", "contig"]

    t.loc[t["recipient_taxon"] == tm.UNPLACED, ["recipient_taxon", "recipient_source"]] = \
        ["Myxococcota", "consensus"]
    d = tm.edges(t).set_index(["donor_taxon", "recipient_taxon"])
    row = d.loc[("Pseudomonadota", "Myxococcota")]
    assert row["events"] == 3
    assert row["contig_pairs"] == 3 and row["recipient_contigs"] == 3
    assert row["by_consensus"] == 2 and row["by_contig_lineage"] == 1
    assert row["tier_A"] == 1 and bool(row["crosses_taxon"]) is True


def test_an_edge_inside_one_taxon_does_not_count_as_crossing():
    ev = events(("E1", "t1", "B", "directed", MYXO, MYXO, "", "", "c1", "d1", "5"))
    d = tm.edges(tm.build(ev, Args()))
    assert bool(d.iloc[0]["crosses_taxon"]) is False


def test_an_unplaced_end_never_counts_as_crossing():
    ev = events(("E1", "t1", "B", "directed", "", PSEUDO, "", "", "c1", "d1", "5"))
    d = tm.edges(tm.build(ev, Args()))
    assert bool(d.iloc[0]["crosses_taxon"]) is False
