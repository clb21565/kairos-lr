"""tools/subset_taxonomy.py: reusing a contig-taxonomy table from an earlier run."""
import importlib.util
import os
import sys

import pytest

_p = os.path.join(os.path.dirname(__file__), "..", "tools", "subset_taxonomy.py")
_s = importlib.util.spec_from_file_location("subset_taxonomy", _p)
st = importlib.util.module_from_spec(_s)
sys.modules["subset_taxonomy"] = st
_s.loader.exec_module(st)

LIN = "d_Bacteria;p_Pseudomonadota;c_Gammaproteobacteria"
ASSIGN = "{}\t1\tclass\tGammaproteobacteria\t9\t9\t9\t1.0\t" + LIN + "\n"


def fasta(tmp_path, contigs):
    p = tmp_path / "cat.fa"
    p.write_text("".join(f">{c} len=100 cov=5\nACGT\n" for c in contigs))
    return str(p)


def run(tmp_path, table_text, contigs):
    t = tmp_path / "tax.tsv"
    t.write_text(table_text)
    out = tmp_path / "out.tsv"
    st.main([str(t), fasta(tmp_path, contigs), str(out)])
    return [l.rstrip("\n").split("\t") for l in open(out)]


# ── mmseqs assignRes: pass through ──────────────────────────────────────────────────────────

def test_assignres_is_filtered_and_passed_through(tmp_path, capsys):
    rows = run(tmp_path, "".join(ASSIGN.format(c) for c in ["AAI9_u1ctg", "OTHER_u9ctg"]),
               ["AAI9_u1ctg"])
    assert len(rows) == 1 and rows[0][0] == "AAI9_u1ctg" and rows[0][-1] == LIN
    assert "passed through" in capsys.readouterr().err


# ── another layout: convert ─────────────────────────────────────────────────────────────────

def test_a_table_with_a_header_and_other_columns_is_converted(tmp_path, capsys):
    text = ("contig\tlength\tcoverage\tbin\tclassification\n"
            "AAI9_u1ctg\t12000\t5.1\tbin.1\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria\n"
            "AAI9_u2ctg\t3000\t1.2\t\td__Bacteria;p__Bacteroidota\n"
            "OTHER_u9ctg\t500\t0.1\t\td__Bacteria\n")
    rows = run(tmp_path, text, ["AAI9_u1ctg", "AAI9_u2ctg"])
    assert len(rows) == 2
    assert [r[0] for r in rows] == ["AAI9_u1ctg", "AAI9_u2ctg"]
    assert rows[0][-1] == LIN                       # double underscores written single
    assert rows[0][2] == "class" and rows[0][3] == "Gammaproteobacteria"
    assert len(rows[0]) == 9                        # the layout the pipeline reads
    assert "converted" in capsys.readouterr().err


def test_the_header_row_is_dropped_by_the_contig_match(tmp_path):
    text = ("contig\tclassification\n"
            "AAI9_u1ctg\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria\n")
    assert len(run(tmp_path, text, ["AAI9_u1ctg"])) == 1


def test_contig_column_is_found_wherever_it_is(tmp_path, capsys):
    text = ("bin\tclassification\tcontig\n"
            "bin.1\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria\tAAI9_u1ctg\n")
    rows = run(tmp_path, text, ["AAI9_u1ctg"])
    assert rows[0][0] == "AAI9_u1ctg" and rows[0][-1] == LIN
    assert "contig in column 3" in capsys.readouterr().err


def test_a_contig_with_no_lineage_is_written_unclassified(tmp_path):
    text = ("contig\tclassification\n"
            "AAI9_u1ctg\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria\n"
            "AAI9_u2ctg\t\n")
    rows = run(tmp_path, text, ["AAI9_u1ctg", "AAI9_u2ctg"])
    assert rows[1][3] == "unclassified" and rows[1][-1] == ""


# ── refusals ────────────────────────────────────────────────────────────────────────────────

def test_a_table_from_the_wrong_catalogue_is_refused(tmp_path):
    with pytest.raises(SystemExit):
        run(tmp_path, "".join(ASSIGN.format(c) for c in ["OTHER_u1ctg"]), ["AAI9_u1ctg"])


def test_a_table_with_no_lineage_column_is_refused(tmp_path):
    with pytest.raises(SystemExit):
        run(tmp_path, "contig\tlength\nAAI9_u1ctg\t12000\n", ["AAI9_u1ctg"])


def test_wrong_argument_count_exits():
    with pytest.raises(SystemExit):
        st.main(["only-one"])


# ── units ───────────────────────────────────────────────────────────────────────────────────

def test_looks_like_lineage_needs_rank_prefixes_not_just_semicolons():
    assert st.looks_like_lineage("d__Bacteria;p__Pseudomonadota")
    assert st.looks_like_lineage("d_Bacteria;p_Pseudomonadota")
    assert not st.looks_like_lineage("a;b;c")
    assert not st.looks_like_lineage("d__Bacteria")      # one rank is not a lineage
    assert not st.looks_like_lineage("")


def test_normalise_keeps_only_known_ranks():
    assert st.normalise("r__root;d__Bacteria;p__X") == "d_Bacteria;p_X"


def test_deepest_takes_the_last_named_rank():
    assert st.deepest("d_Bacteria;p_X;c_") == ("p", "X")
    assert st.deepest("") == ("", "")


def test_fasta_description_after_the_name_is_ignored(tmp_path):
    """mmseqs keys on the first word; so must this, or nothing ever matches."""
    assert st.contig_names(fasta(tmp_path, ["AAI9_u1ctg"])) == {"AAI9_u1ctg"}
