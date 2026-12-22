"""scripts/get_hgt-v2.py: lineage parsing, rank classification, grouping, and one end-to-end run.

This stage had no tests and never ran in .tests/run_sim.py or .tests/run_spikein.py, because
both skip taxonomy (gtdb_db empty). Two defects lived there undetected:

  * a pair diverging at phylum was counted again at every deeper rank whose name happened to
    match, because each rank was compared only against the rank immediately above it;
  * the lineage regex r"[a-z]_" -> "" ate a letter out of every GTDB suffix, so
    Myxococcota_A was reported as "MyxococcotA" and Pseudomonas_E as "PseudomonaE".

test_discordance_rank_matches_insitu is the guard that keeps this file's rule and the in situ
lineage filter from drifting apart again.
"""

import importlib.util
import os
import subprocess
import sys

import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPT = os.path.join(REPO, "scripts", "get_hgt-v2.py")
RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


gh = _load(SCRIPT, "get_hgt_v2")
insitu = _load(os.path.join(REPO, "scripts", "insitu.py"), "insitu_for_get_hgt_test")


def lineage(**ranks):
    """d_Bacteria;p_... from keyword ranks, in the mmseqs --tax-lineage form."""
    return ";".join(f"{r}_{ranks[r]}" for r in RANKS if r in ranks)


def pair_frame(a, b):
    """One row with the two lineages as <rank>_x / <rank>_y columns."""
    pa, pb = gh.parse_lineage(a), gh.parse_lineage(b)
    row = {f"{r}_x": pa[i] for i, r in enumerate(RANKS)}
    row.update({f"{r}_y": pb[i] for i, r in enumerate(RANKS)})
    return pd.DataFrame([row])


# ── lineage parsing ──────────────────────────────────────────────────────────

def test_parse_lineage_keeps_gtdb_suffixes():
    """Myxococcota_A is a different phylum from Myxococcota: the suffix must survive."""
    parsed = gh.parse_lineage("d_Bacteria;p_Myxococcota_A;c_Polyangia;g_Pseudomonas_E;s_Escherichia coli_D")
    assert parsed[RANKS.index("p")] == "Myxococcota_A"
    assert parsed[RANKS.index("g")] == "Pseudomonas_E"
    assert parsed[RANKS.index("s")] == "Escherichia coli_D"


def test_parse_lineage_ignores_root_and_no_rank_entries():
    """mmseqs can prefix the lineage with root / no-rank entries; a positional split would
    shift every name one rank too deep (root -> domain, Bacteria -> phylum ...)."""
    parsed = gh.parse_lineage("-_root;d_Bacteria;p_Bacillota;c_Bacilli")
    assert parsed[RANKS.index("d")] == "Bacteria"
    assert parsed[RANKS.index("p")] == "Bacillota"
    assert parsed[RANKS.index("c")] == "Bacilli"


def test_parse_lineage_handles_missing_and_empty():
    assert gh.parse_lineage(float("nan")) == [""] * 7
    assert gh.parse_lineage("d_Bacteria")[RANKS.index("s")] == ""


def test_parse_lineage_reads_raw_gtdb_double_underscore():
    assert gh.parse_lineage("d__Bacteria;p__Myxococcota_A")[RANKS.index("p")] == "Myxococcota_A"


# ── rank classification ──────────────────────────────────────────────────────

def test_a_pair_is_placed_at_exactly_one_rank():
    """Regression: these two diverge at phylum but share the class name Bacilli. The old rule
    compared each rank only with the one above it, so this pair was counted at phylum AND at
    order."""
    a = lineage(d="Bacteria", p="Bacillota", c="Bacilli", o="Lactobacillales", f="F1", g="G1", s="S1")
    b = lineage(d="Bacteria", p="Pseudomonadota", c="Bacilli", o="Bacillales", f="F2", g="G2", s="S2")
    levels = gh.hgt_levels(pair_frame(a, b), "x", "y")
    assert [k for k, v in levels.items() if len(v)] == ["pHGT"]


def test_discordance_rank_is_the_most_inclusive_rank():
    a = lineage(d="Bacteria", p="P1", c="C1", o="O1", f="F1", g="G1", s="S1")
    b = lineage(d="Bacteria", p="P1", c="C2", o="O1", f="F1", g="G1", s="S1")
    assert gh.discordance_rank(pair_frame(a, b), "x", "y").iloc[0] == "c"


def test_an_unnamed_rank_stops_the_walk():
    """Below a rank one side does not name, the pair might still agree, so nothing deeper
    counts as discordant."""
    a = lineage(d="Bacteria", p="P1", c="C1")
    b = lineage(d="Bacteria")
    assert gh.discordance_rank(pair_frame(a, b), "x", "y").iloc[0] == ""
    assert all(len(v) == 0 for v in gh.hgt_levels(pair_frame(a, b), "x", "y").values())


def test_identical_lineages_are_never_hgt():
    a = lineage(d="Bacteria", p="P1", c="C1", o="O1", f="F1", g="G1", s="S1")
    assert gh.discordance_rank(pair_frame(a, a), "x", "y").iloc[0] == ""


def test_gtdb_suffix_split_is_a_real_discordance():
    """Myxococcota vs Myxococcota_A are two phyla post-r214 and must differ at p."""
    a = lineage(d="Bacteria", p="Myxococcota", c="Polyangia")
    b = lineage(d="Bacteria", p="Myxococcota_A", c="Polyangia")
    assert gh.discordance_rank(pair_frame(a, b), "x", "y").iloc[0] == "p"


def test_placeholder_names_do_not_count_as_assigned():
    a = lineage(d="Bacteria", p="None", c="C1")
    b = lineage(d="Bacteria", p="P2", c="C2")
    assert gh.discordance_rank(pair_frame(a, b), "x", "y").iloc[0] == ""


def test_levels_carry_the_discordant_rank():
    a = lineage(d="Bacteria", p="P1")
    b = lineage(d="Bacteria", p="P2")
    assert gh.hgt_levels(pair_frame(a, b), "x", "y")["pHGT"]["discordant_rank"].tolist() == ["p"]


# ── the two lineage rules in this repo must agree ────────────────────────────

CASES = [
    ("d_Bacteria;p_P1;c_C1;o_O1;f_F1;g_G1;s_S1", "d_Bacteria;p_P2;c_C1;o_O2;f_F2;g_G2;s_S2"),
    ("d_Bacteria;p_P1;c_C1;o_O1;f_F1;g_G1;s_S1", "d_Bacteria;p_P1;c_C1;o_O1;f_F1;g_G1;s_S1"),
    ("d_Bacteria;p_P1;c_C1", "d_Bacteria;p_P1;c_C1;o_O1;f_F1;g_G1;s_S1"),
    ("d_Bacteria;p_Myxococcota;c_Polyangia", "d_Bacteria;p_Myxococcota_A;c_Polyangia"),
    ("d_Bacteria", "d_Archaea"),
    ("d_Bacteria;p_P1;c_C1;o_O1;f_F1;g_G1;s_S1", "d_Bacteria;p_P1;c_C1;o_O1;f_F1;g_G1;s_S2"),
    ("", "d_Bacteria;p_P1"),
]


@pytest.mark.parametrize("a,b", CASES)
def test_discordance_rank_matches_insitu(a, b, tmp_path):
    """get_hgt-v2.py and insitu.py must place a pair at the same rank.

    They are separate implementations on purpose (the scripts are standalone), so this pins
    them together: detect's report and the in situ lineage filter cannot silently disagree
    about where two contigs diverge."""
    tax = tmp_path / "tax.tsv"
    tax.write_text(f"ctg_a\t{a}\nctg_b\t{b}\n")
    lin = insitu.read_lineages(str(tax))
    _, insitu_rank, _ = insitu.lineage_relation(lin["ctg_a"], lin["ctg_b"])
    assert gh.discordance_rank(pair_frame(a, b), "x", "y").iloc[0] == insitu_rank


# ── union-find grouping ──────────────────────────────────────────────────────

def test_union_find_joins_regions_through_a_shared_partner():
    pairs = pd.DataFrame({"region_idx_contig1": ["r1", "r2"], "region_idx_contig2": ["r2", "r3"],
                          "contig1": ["c1", "c2"], "contig2": ["c2", "c3"]})
    groups = gh.make_hgt_groups(pairs, pd.DataFrame())
    assert groups["hgt_group_id"].nunique() == 1
    assert set(groups["region_idx"]) == {"r1", "r2", "r3"}
    assert groups["hgt_group_size"].max() == 3


def test_union_find_keeps_unconnected_pairs_apart():
    pairs = pd.DataFrame({"region_idx_contig1": ["r1", "r3"], "region_idx_contig2": ["r2", "r4"],
                          "contig1": ["c1", "c3"], "contig2": ["c2", "c4"]})
    assert gh.make_hgt_groups(pairs, pd.DataFrame())["hgt_group_id"].nunique() == 2


# ── end to end ───────────────────────────────────────────────────────────────

CONTIGS = {
    "ctgA": lineage(d="Bacteria", p="Bacillota", c="Bacilli", o="Lactobacillales", f="F1", g="G1", s="S1"),
    "ctgB": lineage(d="Bacteria", p="Pseudomonadota", c="Bacilli", o="Bacillales", f="F2", g="G2", s="S2"),
    "ctgC": lineage(d="Bacteria", p="Bacillota", c="Bacilli", o="Lactobacillales", f="F1", g="G1", s="S1"),
    "ctgD": lineage(d="Bacteria"),
    "ctgE": lineage(d="Bacteria", p="Myxococcota", c="Polyangia", o="O5", f="F5", g="G5", s="S5"),
    "ctgF": lineage(d="Bacteria", p="Myxococcota_A", c="Polyangia", o="O6", f="F6", g="G6", s="S6"),
}
PAIRS = [("ctgA", "ctgB"), ("ctgA", "ctgC"), ("ctgA", "ctgD"), ("ctgE", "ctgF")]


def _tax_rows(ids, lineages):
    return "".join(f"{i}\t2\tspecies\tx\t10\t10\t9\t0.9\t{lineages[i]}\n" for i in ids)


@pytest.fixture
def run_dir(tmp_path):
    """A minimal detect output tree, as regions-v2.py and mmseqs taxonomy would leave it."""
    sp = "cat"
    meta = []
    for c in CONTIGS:
        meta.append({"contig": c, "start": 2000, "stop": 4000, "orf_cts": 2,
                     "orfs_encompassed": f"{c}_1,{c}_2", "region_idx": f"{c}_region_1",
                     "region_len": 2000, "region_type": "_internal_",
                     "region_title": f"{c}_region_1_internal_length=2000"})
    meta = pd.DataFrame(meta)
    meta.to_csv(tmp_path / f"{sp}.kairos_region_metadata.tsv", sep="\t", index=False)

    overlaps = pd.DataFrame([
        {"contig1": a, "contig2": b, "region_idx_contig1": f"{a}_region_1",
         "region_idx_contig2": f"{b}_region_1", "orf_region1": f"{a}_1", "orf_region2": f"{b}_1"}
        for a, b in PAIRS])
    overlaps.to_csv(tmp_path / f"{sp}.kairos_region_overlaps.tsv", sep="\t", index=False)

    (tmp_path / f"{sp}.assignRes2.tsv").write_text(_tax_rows(CONTIGS, CONTIGS))
    # ctgA's region looks like Pseudomonadota while ctgA itself is Bacillota: criterion 1
    region_lin = {f"{c}_region_1_internal_length=2000": CONTIGS[c] for c in CONTIGS}
    region_lin["ctgA_region_1_internal_length=2000"] = CONTIGS["ctgB"]
    (tmp_path / f"{sp}.potential_hgt_regions.taxonomy.tsv").write_text(
        _tax_rows(region_lin, region_lin))
    return tmp_path, sp


def test_end_to_end_runs_and_writes_its_tables(run_dir):
    path, sp = run_dir
    out = path / "hgt"
    r = subprocess.run([sys.executable, SCRIPT, "--path", str(path), "--sample", sp,
                        "--out-dir", str(out)], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    for stem in ("allHGT1", "allHGT2", "pHGT2", "hgt_groups", "hgt_report", "allDR"):
        assert (out / f"{sp}.{stem}.tsv").exists(), f"{stem} not written"


def test_end_to_end_criterion_2_places_each_pair_once(run_dir):
    path, sp = run_dir
    out = path / "hgt"
    subprocess.run([sys.executable, SCRIPT, "--path", str(path), "--sample", sp,
                    "--out-dir", str(out)], check=True, capture_output=True, text=True)

    def pairs_in(stem):
        f = out / f"{sp}.{stem}.tsv"
        d = pd.read_csv(f, sep="\t")
        if d.empty:
            return set()
        return set(zip(d["contig1"], d["contig2"]))

    # A/B diverge at phylum; the old rule counted them at order as well (shared class "Bacilli")
    assert pairs_in("pHGT2") == {("ctgA", "ctgB"), ("ctgE", "ctgF")}
    assert pairs_in("oHGT2") == set()
    # A/C are the same lineage, A/D run out at domain: neither is HGT
    for stem in ("dHGT2", "cHGT2", "fHGT2", "gHGT2", "sHGT2"):
        assert not (pairs_in(stem) & {("ctgA", "ctgC"), ("ctgA", "ctgD")}), stem


def test_end_to_end_reports_gtdb_names_intact(run_dir):
    path, sp = run_dir
    out = path / "hgt"
    subprocess.run([sys.executable, SCRIPT, "--path", str(path), "--sample", sp,
                    "--out-dir", str(out)], check=True, capture_output=True, text=True)
    text = (out / f"{sp}.pHGT2.tsv").read_text()
    assert "Myxococcota_A" in text, "GTDB suffix was mangled on the way into the report"
    assert "MyxococcotA" not in text


def test_end_to_end_criterion_1_finds_the_discordant_region(run_dir):
    """ctgA's region is Pseudomonadota while ctgA is Bacillota."""
    path, sp = run_dir
    out = path / "hgt"
    subprocess.run([sys.executable, SCRIPT, "--path", str(path), "--sample", sp,
                    "--out-dir", str(out)], check=True, capture_output=True, text=True)
    d = pd.read_csv(out / f"{sp}.pHGT1.tsv", sep="\t")
    assert "ctgA" in set(d["contig"])
