"""tools/host_consensus.py: the deepest rank a shared junction's candidate hosts agree on."""
import importlib.util
import os
import sys

import pandas as pd
import pytest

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


MMSEQS = [
    ["1628491_coassembly", "2496", "species", "Prevotella copri", "3", "2", "1", "0.960",
     "d_Bacteria;p_Bacteroidota;c_Bacteroidia;o_Bacteroidales;f_Bacteroidaceae;"
     "g_Prevotella;s_Prevotella copri"],
    ["47078_SNUEY9437E_HS", "3", "phylum", "Pseudomonadota", "9", "9", "9", "1.000",
     "d_Bacteria;p_Pseudomonadota"],
    ["57423_SNUEY9437E_HS", "257", "order", "Oscillospirales", "9", "9", "2", "0.590",
     "d_Bacteria;p_Bacillota;c_Clostridia;o_Oscillospirales"],
]


def test_single_underscore_prefixes_are_accepted():
    """mmseqs writes d_Bacteria, GTDB writes d__Bacteria."""
    lin = hc.parse_lineage("d_Bacteria;p_Bacteroidota;c_Bacteroidia")
    assert lin == {"domain": "Bacteria", "phylum": "Bacteroidota", "class": "Bacteroidia"}


def test_species_names_with_spaces_survive():
    lin = hc.parse_lineage("d_Bacteria;s_Prevotella copri")
    assert lin["species"] == "Prevotella copri"


def test_load_taxonomy_reads_headerless_mmseqs_assignres(tmp_path):
    """The rank word in column 3 must not be mistaken for the lineage."""
    tax = tmp_path / "assignRes2.tsv"
    tax.write_text("".join("\t".join(r) + "\n" for r in MMSEQS))
    got = hc.load_taxonomy(str(tax))
    assert len(got) == 3                                  # no row eaten as a header
    assert got["47078_SNUEY9437E_HS"] == {"domain": "Bacteria", "phylum": "Pseudomonadota"}
    assert got["1628491_coassembly"]["species"] == "Prevotella copri"


def test_load_taxonomy_still_reads_a_headed_table(tmp_path):
    tax = tmp_path / "t.tsv"
    tax.write_text("user_genome\tclassification\na\t" + BACT + "\n")
    assert hc.load_taxonomy(str(tax))["a"]["phylum"] == "Myxococcota"


def test_load_taxonomy_refuses_a_file_with_no_lineage(tmp_path):
    tax = tmp_path / "t.tsv"
    tax.write_text("a\t2496\tspecies\tPrevotella copri\n")
    with pytest.raises(SystemExit):
        hc.load_taxonomy(str(tax))


def test_unclassified_rows_do_not_fake_agreement(tmp_path):
    """An empty lineage field is unassigned, not a lineage that agrees with everything."""
    tax = tmp_path / "t.tsv"
    tax.write_text("a\t0\tno rank\tunclassified\t0\t0\t0\t0.0\t\n"
                   + "\t".join(MMSEQS[1]) + "\n")
    got = hc.load_taxonomy(str(tax))
    assert got["a"] == {}


def test_end_to_end_on_mmseqs_layout(tmp_path):
    loci = tmp_path / "loci.tsv"
    pd.DataFrame([dict(junction_class="J1", contig="47078_SNUEY9437E_HS", pos=1, strand="+"),
                  dict(junction_class="J1", contig="57423_SNUEY9437E_HS", pos=5, strand="+")]
                 ).to_csv(loci, sep="\t", index=False)
    tax = tmp_path / "assignRes2.tsv"
    tax.write_text("".join("\t".join(r) + "\n" for r in MMSEQS))
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out)])
    df = pd.read_csv(out, sep="\t")
    assert df.loc[0, "consensus_rank"] == "domain"        # Pseudomonadota vs Bacillota
    assert df.loc[0, "n_assigned"] == 2


def test_depth_counts_named_ranks():
    assert hc.depth(hc.parse_lineage("d_Bacteria")) == 1
    assert hc.depth(hc.parse_lineage(BACT)) == 6                 # species is empty in BACT


def test_a_shallow_candidate_no_longer_caps_the_informative_consensus(tmp_path):
    """One domain-only phage contig should not drag twenty agreeing hosts back to domain."""
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="a", pos=1, strand="+"),
         dict(junction_class="J1", contig="b", pos=2, strand="+"),
         dict(junction_class="J1", contig="phage", pos=3, strand="+")],
        [("a", BACT), ("b", OTHER), ("phage", "d_Bacteria")])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out)])
    r = pd.read_csv(out, sep="\t").iloc[0]
    assert r.consensus_rank == "domain"                          # the strict rule, unchanged
    assert r.consensus_rank_informative == "class"               # a and b agree on Polyangia
    assert r.n_informative == 2 and r.n_shallow == 1


def test_informative_consensus_still_reports_real_disagreement(tmp_path):
    """Setting shallow candidates aside must not manufacture agreement between deep ones."""
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="a", pos=1, strand="+"),
         dict(junction_class="J1", contig="far", pos=2, strand="+"),
         dict(junction_class="J1", contig="phage", pos=3, strand="+")],
        [("a", BACT), ("far", FAR), ("phage", "d_Bacteria")])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out)])
    r = pd.read_csv(out, sep="\t").iloc[0]
    assert r.consensus_rank_informative == "domain"              # Myxococcota vs Pseudomonadota
    assert r.n_informative == 2


def test_informative_rank_is_adjustable(tmp_path):
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="a", pos=1, strand="+"),
         dict(junction_class="J1", contig="b", pos=2, strand="+"),
         dict(junction_class="J1", contig="shallow", pos=3, strand="+")],
        [("a", BACT), ("b", OTHER), ("shallow", "d_Bacteria;p_Myxococcota;c_Polyangia")])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out),
             "--informative-rank", "order"])
    r = pd.read_csv(out, sep="\t").iloc[0]
    assert r.n_shallow == 1 and r.n_informative == 2
    assert r.consensus_rank_informative == "class"


def test_class_with_no_informative_candidate_reports_none(tmp_path):
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="phage", pos=1, strand="+")],
        [("phage", "d_Bacteria")])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out)])
    r = pd.read_csv(out, sep="\t").iloc[0]
    assert r.consensus_rank == "domain" and pd.isna(r.consensus_rank_informative)
    assert r.n_informative == 0 and r.n_shallow == 1


def test_merge_suffix_strips_gtdb_splits_only():
    assert hc.merge_suffix("Myxococcota A") == "Myxococcota"
    assert hc.merge_suffix("Burkholderiaceae C") == "Burkholderiaceae"
    assert hc.merge_suffix("Escherichia coli_A") == "Escherichia coli"
    # placeholder names end in digits and must survive untouched
    for n in ("UBA10939", "CAZWVI01 sp964637165", "NIC37A-2", "GCA-016699535 sp016699535"):
        assert hc.merge_suffix(n) == n


def test_split_phyla_disagree_until_merged(tmp_path):
    """Two candidates that an older GTDB called one phylum."""
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="a", pos=1, strand="+"),
         dict(junction_class="J1", contig="split", pos=2, strand="+")],
        [("a", BACT), ("split", "d_Bacteria;p_Myxococcota A;c_Polyangia;o_Polyangiales;"
                                "f_Polyangiaceae;g_Sorangium;s_")])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out)])
    assert pd.read_csv(out, sep="\t").loc[0, "consensus_rank"] == "domain"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out),
             "--merge-gtdb-suffixes"])
    r = pd.read_csv(out, sep="\t").iloc[0]
    assert r.consensus_rank == "genus" and r.consensus_taxon == "Sorangium"


def test_merging_does_not_join_genuinely_different_taxa(tmp_path):
    loci, tax = _write(
        tmp_path,
        [dict(junction_class="J1", contig="a", pos=1, strand="+"),
         dict(junction_class="J1", contig="far", pos=2, strand="+")],
        [("a", BACT), ("far", FAR)])
    out = tmp_path / "out.tsv"
    hc.main(["--loci", str(loci), "--taxonomy", str(tax), "--out", str(out),
             "--merge-gtdb-suffixes"])
    assert pd.read_csv(out, sep="\t").loc[0, "consensus_rank"] == "domain"
