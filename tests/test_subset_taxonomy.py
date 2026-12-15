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

ROW = "{}\t1\tspecies\tx\t1\t1\t1\t1.0\td_Bacteria;p_Pseudomonadota\n"


def build(tmp_path, contigs, rows):
    fa = tmp_path / "cat.fa"
    fa.write_text("".join(f">{c} some description\nACGT\n" for c in contigs))
    tab = tmp_path / "tax.tsv"
    tab.write_text("".join(ROW.format(r) for r in rows))
    return str(tab), str(fa), str(tmp_path / "out.tsv")


def test_keeps_only_this_catalogue_s_contigs(tmp_path, capsys):
    args = build(tmp_path, ["c1", "c2"], ["c1", "gone", "c2", "also_gone"])
    st.main(list(args))
    assert [l.split("\t")[0] for l in open(args[2])] == ["c1", "c2"]
    err = capsys.readouterr().err
    assert "4 rows, 2 for contigs of this catalogue" in err and "100.0%" in err


def test_a_contig_missing_from_the_table_is_simply_absent(tmp_path, capsys):
    args = build(tmp_path, ["c1", "c2", "c3"], ["c1"])
    st.main(list(args))
    assert len(open(args[2]).readlines()) == 1
    assert "33.3% of its 3 contigs classified" in capsys.readouterr().err


def test_a_table_from_the_wrong_catalogue_is_refused(tmp_path):
    args = build(tmp_path, ["c1"], ["other1", "other2"])
    with pytest.raises(SystemExit):
        st.main(list(args))


def test_fasta_description_after_the_name_is_ignored(tmp_path):
    """mmseqs keys on the first word; so must this, or nothing ever matches."""
    args = build(tmp_path, ["c1"], ["c1"])
    st.main(list(args))
    assert len(open(args[2]).readlines()) == 1


def test_wrong_argument_count_exits(tmp_path):
    with pytest.raises(SystemExit):
        st.main(["only-one"])
