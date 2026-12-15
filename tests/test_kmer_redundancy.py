"""tools/kmer_redundancy.py: canonical k-mers, N handling, containment and unique anchors."""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, sub="tools"):
    path = os.path.join(HERE, "..", sub, f"{name}.py")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


kr = load("kmer_redundancy")


def test_kmers_are_canonical():
    # a sequence and its reverse complement give the same multiset of k-mers
    assert sorted(kr.kmers(b"ACGTTGCAAGGT", 5)) == sorted(kr.kmers(b"ACCTTGCAACGT", 5))


def test_windows_with_n_are_dropped():
    assert len(kr.kmers(b"ACGTACGTAC", 4)) == 7
    assert len(kr.kmers(b"ACGNACGTAC", 4)) == 3      # the four windows touching N are gone
    assert len(kr.kmers(b"AC", 4)) == 0


def test_kmers_match_a_plain_python_count():
    seq = b"ACGTTGCAAGGTACCTTGCAACGTAAGGCCTT"
    k = 7

    def canon(s):
        rc = s[::-1].translate(bytes.maketrans(b"ACGT", b"TGCA"))
        return min(s, rc)

    want = {canon(seq[i:i + k]) for i in range(len(seq) - k + 1)}
    assert len(np.unique(kr.kmers(seq, k))) == len(want)


def write_fa(path, records):
    with open(path, "w") as fh:
        for n, s in records.items():
            fh.write(f">{n}\n{s}\n")


def test_duplicate_contig_has_no_unique_anchor(tmp_path):
    a = "ACGTTGCAAGGTACCTTGCAACGTAAGGCCTTATGCATGGCATTACGGACTTGACACGTTTACCGG"
    uniq = "TTTTAAAACCCCGGGGTTTTAAAACCCCGGGGATATATCGCGCGTATATCGCGCGATATCGCGTAG"
    fa, names = tmp_path / "cat.fa", tmp_path / "names.txt"
    write_fa(fa, {"A": a, "A_copy": a, "U": uniq})
    names.write_text("A\nU\n")
    out, mat = tmp_path / "r.tsv", tmp_path / "m.tsv"
    kr.main(["--catalogue", str(fa), "--contigs", str(names), "-k", "11", "--read-len", "30",
             "--out-contigs", str(out), "--out-matrix", str(mat), "--progress", "0"])
    t = pd.read_csv(out, sep="\t").set_index("contig")
    # A has an identical copy in the catalogue: every k-mer shared, no window can be attributed
    assert t.at["A", "frac_shared"] == 1.0 and t.at["A", "frac_windows_no_unique_anchor"] == 1.0
    assert t.at["A", "max_contigs_on_a_kmer"] == 2
    # U is unique: a read from anywhere on it has an anchor
    assert t.at["U", "frac_shared"] == 0.0 and t.at["U", "frac_windows_no_unique_anchor"] == 0.0
    m = pd.read_csv(mat, sep="\t", index_col=0)
    assert m.at["A", "U"] == 0.0 and m.at["A", "A"] == 1.0


def test_containment_is_directional(tmp_path):
    whole = "ACGTTGCAAGGTACCTTGCAACGTAAGGCCTTATGCATGGCATTACGGACTTGACACGTTTACCGG"
    part = whole[:33]
    fa, names = tmp_path / "cat.fa", tmp_path / "names.txt"
    write_fa(fa, {"W": whole, "P": part})
    names.write_text("W\nP\n")
    out, mat = tmp_path / "r.tsv", tmp_path / "m.tsv"
    kr.main(["--catalogue", str(fa), "--contigs", str(names), "-k", "11",
             "--out-contigs", str(out), "--out-matrix", str(mat), "--progress", "0"])
    m = pd.read_csv(mat, sep="\t", index_col=0)
    assert m.at["P", "W"] == 1.0          # all of P's k-mers are in W
    assert m.at["W", "P"] < 0.5           # but W is longer than P


rf = load("redundancy_figure")


def test_figure_draws_a_bar_per_contig_and_marks_the_highlight(tmp_path):
    t = pd.DataFrame([dict(contig=f"c{i}", length=1000, n_kmers=970, frac_shared=i / 10,
                           max_contigs_on_a_kmer=i, median_contigs_on_a_kmer=1,
                           frac_windows_no_unique_anchor=i / 10) for i in range(1, 6)])
    red = tmp_path / "red.tsv"
    t.to_csv(red, sep="\t", index=False)
    out = tmp_path / "f.svg"
    rf.main(["--redundancy", str(red), "--highlight", "c1", "--out", str(out)])
    svg = out.read_text()
    assert svg.count(rf.ACCENT) >= 1 and svg.count(rf.MUTED) >= 4      # 1 highlighted, 4 muted
    assert svg.count("<path") == 5                                     # one bar per contig
    # labels are selective: the highlight and the two ends, not one per bar
    assert sum(svg.count(f">{p}%<") for p in (10, 20, 30, 40, 50)) <= 3
    assert "c1" in svg and "</svg>" in svg


def test_figure_adds_the_depth_panel_only_with_matching_rows(tmp_path):
    t = pd.DataFrame([dict(contig=c, length=1000, n_kmers=970, frac_shared=0.5,
                           max_contigs_on_a_kmer=2, median_contigs_on_a_kmer=1,
                           frac_windows_no_unique_anchor=0.5) for c in ("c1", "c2")])
    red = tmp_path / "red.tsv"
    t.to_csv(red, sep="\t", index=False)
    dep = tmp_path / "d.tsv"
    pd.DataFrame([dict(sample="s", contig="c1", meandepth_q0=80.0, meandepth_q20=79.0),
                  dict(sample="s", contig="c2", meandepth_q0=70.0, meandepth_q20=0.2)]).to_csv(
        dep, sep="\t", index=False)
    wide = tmp_path / "wide.svg"
    rf.main(["--redundancy", str(red), "--depth", str(dep), "--out", str(wide)])
    narrow = tmp_path / "narrow.svg"
    rf.main(["--redundancy", str(red), "--out", str(narrow)])
    key = "What the pipeline is allowed to count"
    assert key in wide.read_text() and key not in narrow.read_text()
    assert len(wide.read_text()) > len(narrow.read_text())
