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
