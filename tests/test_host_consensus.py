"""tools/host_consensus.py: the deepest rank a shared junction's candidate hosts agree on."""
import importlib.util
import os
import sys

import pandas as pd

_p = os.path.join(os.path.dirname(__file__), "..", "tools", "host_consensus.py")
_s = importlib.util.spec_from_file_location("host_consensus", _p)
hc = importlib.util.module_from_spec(_s)
sys.modules["host_consensus"] = hc
_s.loader.exec_module(hc)

BACT = "d__Bacteria;p__Myxococcota;c__Polyangia;o__Polyangiales;f__Polyangiaceae;g__Sorangium;s__"
OTHER = "d__Bacteria;p__Myxococcota;c__Polyangia;o__Haliangiales;f__Haliangiaceae;g__Haliangium;s__"
FAR = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Xanthomonadales;f__;g__;s__"


def test_parse_lineage_drops_empty_ranks():
    lin = hc.parse_lineage(BACT)
    assert lin["phylum"] == "Myxococcota" and lin["genus"] == "Sorangium"
    assert "species" not in lin                      # s__ with nothing after it is not an answer


def test_parse_lineage_tolerates_rubbish():
    assert hc.parse_lineage(None) == {} and hc.parse_lineage("") == {}
    assert hc.parse_lineage("unclassified") == {}


def test_consensus_takes_the_deepest_shared_rank():
    rank, name, _ = hc.consensus([hc.parse_lineage(BACT), hc.parse_lineage(OTHER)])
    assert (rank, name) == ("class", "Polyangia")    # they split at order


def test_consensus_of_one_goes_as_deep_as_it_can():
    rank, name, _ = hc.consensus([hc.parse_lineage(BACT)])
    assert (rank, name) == ("genus", "Sorangium")


def test_consensus_stops_where_a_lineage_stops():
    """A lineage that does not name a rank cannot support it, even without contradicting it."""
    short = hc.parse_lineage("d__Bacteria;p__Myxococcota")
    rank, name, _ = hc.consensus([short, hc.parse_lineage(BACT)])
    assert (rank, name) == ("phylum", "Myxococcota")


def test_consensus_fails_at_the_top_when_domains_differ():
    rank, name, _ = hc.consensus([hc.parse_lineage("d__Archaea;p__X"), hc.parse_lineage(BACT)])
    assert rank is None and name == ""


def test_disagreement_at_phylum_still_agrees_on_domain():
    rank, name, _ = hc.consensus([hc.parse_lineage(FAR), hc.parse_lineage(BACT)])
    assert (rank, name) == ("domain", "Bacteria")


def _write(tmp_path, loci_rows, tax_rows):
    loci = tmp_path / "loci.tsv"
    pd.DataFrame(loci_rows).to_csv(loci, sep="\t", index=False)
    tax = tmp_path / "tax.tsv"
    pd.DataFrame(tax_rows, columns=["contig", "classification"]).to_csv(tax, sep="\t", index=False)
    return loci, tax


def test_end_to_end_resolves_and_counts_unassigned(tmp_path):
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="a", pos=1, strand="+"),
         dict(junction_class="J1", contig="b", pos=9, strand="+"),
         dict(junction_class="J1", contig="ghost", pos=4, strand="-"),
         dict(junction_class="J2", contig="a", pos=2, strand="+"),
         dict(junction_class="J2", contig="far", pos=7, strand="+")],
        [("a", BACT), ("b", OTHER), ("far", FAR)])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out)])
    df = pd.read_csv(out, sep="\t").set_index("junction_class")
    assert df.loc["J1", "consensus_rank"] == "class"
    assert df.loc["J1", "consensus_taxon"] == "Polyangia"
    assert df.loc["J1", "n_contigs"] == 3 and df.loc["J1", "n_unassigned"] == 1
    assert df.loc["J2", "consensus_rank"] == "domain"      # Myxococcota vs Pseudomonadota


def test_min_assigned_refuses_a_class_nobody_classified(tmp_path):
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="a", pos=1, strand="+"),
         dict(junction_class="J1", contig="ghost", pos=2, strand="+")],
        [("a", BACT)])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out), "--min-assigned", "2"])
    df = pd.read_csv(out, sep="\t")
    assert pd.isna(df.loc[0, "consensus_rank"]) and df.loc[0, "n_assigned"] == 1


def test_classes_file_is_carried_through(tmp_path):
    loci, tax = _write(tmp_path, [dict(junction_class="J1", contig="a", pos=1, strand="+")],
                       [("a", BACT)])
    cl = tmp_path / "cl.tsv"
    pd.DataFrame([dict(bp_id="B1", junction_class="J1", status="shared", n_loci=4, n_bps=1)]
                 ).to_csv(cl, sep="\t", index=False)
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--classes", str(cl), "--out", str(out)])
    df = pd.read_csv(out, sep="\t")
    assert df.loc[0, "status"] == "shared" and df.loc[0, "n_loci"] == 4


def test_gtdbtk_column_names_are_accepted(tmp_path):
    loci = tmp_path / "loci.tsv"
    pd.DataFrame([dict(junction_class="J1", contig="a", pos=1, strand="+")]).to_csv(
        loci, sep="\t", index=False)
    tax = tmp_path / "tax.tsv"
    pd.DataFrame([("a", BACT)], columns=["user_genome", "classification"]).to_csv(
        tax, sep="\t", index=False)
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out)])
    assert pd.read_csv(out, sep="\t").loc[0, "consensus_taxon"] == "Sorangium"
