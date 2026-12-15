"""tools/kmer_redundancy.py: canonical k-mers, N handling, containment and unique anchors."""
import collections
import importlib.util
import os
import random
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


def test_reservoir_is_reproducible_and_uniform(tmp_path):
    """Same seed, same contigs; over many seeds every contig turns up about equally often."""
    fa = tmp_path / "cat.fasta"
    fa.write_text("".join(f">c{i}\n{'ACGT' * 10}\n" for i in range(20)))
    a, seen = kr.reservoir(str(fa), 5, seed=3)
    b, _ = kr.reservoir(str(fa), 5, seed=3)
    assert [n for n, _ in a] == [n for n, _ in b]
    assert seen == 20 and len(a) == 5
    counts = collections.Counter()
    for s in range(400):
        counts.update(n for n, _ in kr.reservoir(str(fa), 5, seed=s)[0])
    assert len(counts) == 20                      # nothing is unreachable
    assert min(counts.values()) > 0.5 * max(counts.values())


def test_reservoir_respects_min_length(tmp_path):
    fa = tmp_path / "cat.fasta"
    fa.write_text(">short\nACGT\n>long\n" + "ACGT" * 50 + "\n")
    picked, seen = kr.reservoir(str(fa), 5, seed=0, min_length=100)
    assert seen == 1 and [n for n, _ in picked] == ["long"]


def test_reservoir_takes_everything_when_sample_exceeds_catalogue(tmp_path):
    fa = tmp_path / "cat.fasta"
    fa.write_text(">a\nACGTACGTAC\n>b\nTTTTGGGGCC\n")
    picked, seen = kr.reservoir(str(fa), 50, seed=1)
    assert seen == 2 and sorted(n for n, _ in picked) == ["a", "b"]


def test_summary_counts_blind_contigs_and_weights_by_length():
    df = pd.DataFrame([
        dict(contig="x", length=1000, frac_shared=1.0, median_contigs_on_a_kmer=9,
             frac_windows_no_unique_anchor=1.0),
        dict(contig="y", length=9000, frac_shared=0.0, median_contigs_on_a_kmer=1,
             frac_windows_no_unique_anchor=0.0),
    ])
    s = kr.summarise(df, 150)
    assert s["contigs_fully_blind"] == 1
    assert s["frac_contigs_fully_blind"] == 0.5          # half the contigs
    assert s["frac_of_bases_shared"] == 0.1              # but only a tenth of the sequence
    assert s["frac_bases_blind"] == 0.1


def test_sample_mode_runs_end_to_end(tmp_path):
    """A catalogue of one repeated contig and many distinct ones profiles as mostly unique."""
    rng = random.Random(0)
    recs = [(f"u{i}", "".join(rng.choice("ACGT") for _ in range(400))) for i in range(30)]
    dup = recs[0][1]
    recs += [(f"copy{i}", dup) for i in range(3)]
    fa = tmp_path / "cat.fasta"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
    out, summ = tmp_path / "p.tsv", tmp_path / "s.tsv"
    kr.main(["--catalogue", str(fa), "--sample", "33", "--out-contigs", str(out),
             "--out-summary", str(summ), "--progress", "0"])
    prof = pd.read_csv(out, sep="\t").set_index("contig")
    assert prof.loc["u0", "frac_shared"] == 1.0 and prof.loc["copy0", "frac_shared"] == 1.0
    assert prof.loc["u1", "frac_shared"] == 0.0
    s = pd.read_csv(summ, sep="\t").iloc[0]
    assert s.contigs_sampled == 33 and s.contigs_fully_blind == 4
