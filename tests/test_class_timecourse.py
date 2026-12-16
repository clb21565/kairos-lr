"""Tests for tools/class_timecourse.py: does a junction class arrive during a series?"""

import importlib.util
import os
import random

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "class_timecourse", os.path.join(HERE, "..", "tools", "class_timecourse.py"))
ct = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ct)

K, MIN_SIDE = 31, 12
RNG = random.Random(7)


def seq(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


def build(tmp_path):
    """Two contigs carrying the SAME junction (one class) and one carrying another."""
    element = seq(600)
    hostA, hostB, hostC = seq(800), seq(800), seq(800)
    # A and B share the junction: element starts at 800 in both, with different hosts before it
    cA, cB, cC = hostA + element, hostB + element, hostC + seq(600)
    fa = tmp_path / "cat.fa"
    fa.write_text(f">cA\n{cA}\n>cB\n{cB}\n>cC\n{cC}\n")

    # the shared junction is at 800 on cA and cB, so their junction k-mers differ (different
    # host side) -- a real class is near-identical loci, so give both to one class
    classes = pd.DataFrame([
        {"bp_id": "BP1", "junction_class": "JC1", "status": "shared", "n_loci": 2},
        {"bp_id": "BP2", "junction_class": "JC1", "status": "shared", "n_loci": 2},
        {"bp_id": "BP3", "junction_class": "JC2", "status": "unique", "n_loci": 1},
    ])
    classes.to_csv(tmp_path / "classes.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"bp_id": "BP1", "contig": "cA", "pos": 800, "side": "L"},
        {"bp_id": "BP2", "contig": "cB", "pos": 800, "side": "L"},
        {"bp_id": "BP3", "contig": "cC", "pos": 800, "side": "L"},
    ]).to_csv(tmp_path / "bps.tsv", sep="\t", index=False)
    pd.DataFrame([{"junction_class": "JC1", "n_assigned": 4, "consensus_rank": "phylum",
                   "consensus_taxon": "Myxococcota"},
                  {"junction_class": "JC2", "n_assigned": 4, "consensus_rank": "phylum",
                   "consensus_taxon": "Pseudomonadota"}]).to_csv(
        tmp_path / "hosts.tsv", sep="\t", index=False)
    return fa, cA, cB, cC


def make(tmp_path, **kw):
    fa, cA, cB, cC = build(tmp_path)
    argv = ["make", "--classes", str(tmp_path / "classes.tsv"),
            "--breakpoints", str(tmp_path / "bps.tsv"), "--fasta", str(fa),
            "--class-hosts", str(tmp_path / "hosts.tsv"), "--rank", "phylum",
            "--out", str(tmp_path / "ct")]
    for k, v in kw.items():
        argv += [k, v] if v is not None else [k]
    ct.main(argv)
    pat = pd.read_csv(tmp_path / "ct" / "patterns.tsv", sep="\t")
    return pat, cA, cB, cC


def test_both_loci_of_a_class_contribute_junction_kmers(tmp_path):
    """The point of the class unit: a k-mer shared within a class is kept, not dropped."""
    pat, _, _, _ = make(tmp_path, **{"--taxon": "Myxococcota"})
    j = pat[(pat["junction_class"] == "JC1") & (pat["kind"] == "junction")]
    assert set(j["contig"]) == {"cA", "cB"}
    assert len(j) > 0


def test_taxon_selection_picks_only_the_wanted_class(tmp_path):
    pat, _, _, _ = make(tmp_path, **{"--taxon": "Myxococcota"})
    assert set(pat["junction_class"]) == {"JC1"}


def test_a_class_agreeing_with_itself_is_skipped(tmp_path):
    build(tmp_path)
    pd.DataFrame([{"junction_class": "JC1", "n_assigned": 1, "consensus_rank": "phylum",
                   "consensus_taxon": "Myxococcota"}]).to_csv(
        tmp_path / "hosts.tsv", sep="\t", index=False)
    try:
        ct.main(["make", "--classes", str(tmp_path / "classes.tsv"),
                 "--breakpoints", str(tmp_path / "bps.tsv"),
                 "--fasta", str(tmp_path / "cat.fa"),
                 "--class-hosts", str(tmp_path / "hosts.tsv"), "--taxon", "Myxococcota",
                 "--out", str(tmp_path / "ct2")])
    except SystemExit as e:
        assert "no classes selected" in str(e)
    else:
        raise AssertionError("a single-candidate class should not be selected")


def reads_from(s, centre, n, length=150):
    """n reads centred on a position, as the sequencer would give them."""
    return [s[max(0, centre - length // 2):max(0, centre - length // 2) + length]
            for _ in range(n)]


def count_sample(tmp_path, name, reads):
    src = tmp_path / f"{name}.txt"
    src.write_text("\n".join(reads) + "\n")
    out = tmp_path / "ct" / f"{name}.tsv"
    ct.main(["count", "--patterns", str(tmp_path / "ct" / "patterns.tsv"),
             "--input", str(src), "--out", str(out)])
    return out


def test_a_class_that_arrives_is_called_and_one_present_throughout_is_not(tmp_path, capsys):
    pat, cA, cB, cC = make(tmp_path, **{"--taxon": "Myxococcota"})
    # four timepoints: the host flank is there all along, the junction only from t3
    host_only = reads_from(cA, 500, 4)          # 300 bp before the junction = the flank control
    junction = reads_from(cA, 800, 3)           # spans the junction
    counts = []
    for name, rs in (("S1", host_only), ("S2", host_only),
                     ("S3", host_only + junction), ("S4", host_only + junction)):
        counts.append(str(count_sample(tmp_path, name, rs)))
    pd.DataFrame([{"sample": f"S{i}", "timepoint": f"t{i}", "compartment": "ML"}
                  for i in range(1, 5)]).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    ct.main(["report", "--counts", *counts, "--samples", str(tmp_path / "samples.tsv"),
             "--early", "2", "--min-reads", "2", "--min-flank", "2",
             "--out", str(tmp_path / "tc")])
    out = capsys.readouterr().out
    assert "Appear after timepoint 2 with the host already present: **1**" in out
    d = pd.read_csv(str(tmp_path / "tc.tsv"), sep="\t")
    assert int(d.loc[d["sample"] == "S1", "junction"].sum()) == 0
    assert int(d.loc[d["sample"] == "S3", "junction"].sum()) >= 2
    assert int(d.loc[d["sample"] == "S1", "flank"].sum()) >= 2


def test_a_host_arriving_with_its_element_is_not_counted_as_a_transfer(tmp_path, capsys):
    """Junction and flank both absent early: the organism arrived carrying it."""
    pat, cA, cB, cC = make(tmp_path, **{"--taxon": "Myxococcota"})
    both = reads_from(cA, 500, 4) + reads_from(cA, 800, 3)
    counts = []
    for name, rs in (("S1", []), ("S2", []), ("S3", both), ("S4", both)):
        counts.append(str(count_sample(tmp_path, name, rs or ["ACGT"])))
    pd.DataFrame([{"sample": f"S{i}", "timepoint": f"t{i}", "compartment": "ML"}
                  for i in range(1, 5)]).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    ct.main(["report", "--counts", *counts, "--samples", str(tmp_path / "samples.tsv"),
             "--early", "2", "--out", str(tmp_path / "tc")])
    out = capsys.readouterr().out
    assert "with the host already present: **0**" in out
    assert "host does not appear until then either: 1" in out


def test_rank_may_be_given_as_a_letter_or_a_name(tmp_path):
    """insitu.py writes 'p', host_consensus.py writes 'phylum'. Both must select."""
    for rank in ("phylum", "p"):
        build(tmp_path)
        ct.main(["make", "--classes", str(tmp_path / "classes.tsv"),
                 "--breakpoints", str(tmp_path / "bps.tsv"),
                 "--fasta", str(tmp_path / "cat.fa"),
                 "--class-hosts", str(tmp_path / "hosts.tsv"), "--rank", rank,
                 "--taxon", "Myxococcota", "--out", str(tmp_path / f"ct_{rank}")])
        pat = pd.read_csv(tmp_path / f"ct_{rank}" / "patterns.tsv", sep="\t")
        assert set(pat["junction_class"]) == {"JC1"}, rank


def test_the_informative_column_is_preferred_and_a_gtdb_split_still_selects(tmp_path):
    """'Myxococcota' must also take 'Myxococcota A': the split is post-r214, same group."""
    build(tmp_path)
    pd.DataFrame([
        {"junction_class": "JC1", "n_assigned": 4, "consensus_rank": "domain",
         "consensus_taxon": "Bacteria", "consensus_rank_informative": "phylum",
         "consensus_taxon_informative": "Myxococcota A"},
        {"junction_class": "JC2", "n_assigned": 4, "consensus_rank": "phylum",
         "consensus_taxon": "Myxococcota", "consensus_rank_informative": "phylum",
         "consensus_taxon_informative": "Pseudomonadota"},
    ]).to_csv(tmp_path / "hosts.tsv", sep="\t", index=False)
    args = ["make", "--classes", str(tmp_path / "classes.tsv"),
            "--breakpoints", str(tmp_path / "bps.tsv"), "--fasta", str(tmp_path / "cat.fa"),
            "--class-hosts", str(tmp_path / "hosts.tsv"), "--taxon", "Myxococcota"]
    ct.main(args + ["--out", str(tmp_path / "ct_inf")])
    pat = pd.read_csv(tmp_path / "ct_inf" / "patterns.tsv", sep="\t")
    assert set(pat["junction_class"]) == {"JC1"}      # informative column, split name matched
    # --exact keeps the GTDB split a distinction, so nothing is selected and it says so
    try:
        ct.main(args + ["--exact", "--out", str(tmp_path / "ct_exact")])
    except SystemExit as e:
        assert "no classes selected" in str(e)
    else:
        raise AssertionError("--exact should not have matched 'Myxococcota A'")


def test_every_class_lands_in_exactly_one_bucket(tmp_path, capsys):
    """The buckets must partition: a reader checking the arithmetic should find it adds up."""
    _, cA, _, _ = make(tmp_path, **{"--taxon": "Myxococcota"})
    flank = reads_from(cA, 500, 4)
    junc = reads_from(cA, 800, 3)
    counts = []
    # junction reads ONLY in the early window: "seen early but not later"
    for name, rs in (("S1", flank + junc), ("S2", flank + junc),
                     ("S3", flank), ("S4", flank)):
        counts.append(str(count_sample(tmp_path, name, rs)))
    pd.DataFrame([{"sample": f"S{i}", "timepoint": f"t{i}", "compartment": "ML"}
                  for i in range(1, 5)]).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    ct.main(["report", "--counts", *counts, "--samples", str(tmp_path / "samples.tsv"),
             "--early", "2", "--out", str(tmp_path / "tc")])
    out = capsys.readouterr().out
    assert "Seen early but not later: 1" in out
    assert "(1 of 1 classes accounted for)" in out


def test_no_late_window_is_called_out_rather_than_answered(tmp_path, capsys):
    """--early covering the whole series cannot find an arrival; say so, do not report 0."""
    _, cA, _, _ = make(tmp_path, **{"--taxon": "Myxococcota"})
    counts = [str(count_sample(tmp_path, n, reads_from(cA, 500, 4))) for n in ("S1", "S2")]
    pd.DataFrame([{"sample": f"S{i}", "timepoint": f"t{i}", "compartment": "ML"}
                  for i in range(1, 3)]).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    ct.main(["report", "--counts", *counts, "--samples", str(tmp_path / "samples.tsv"),
             "--early", "2", "--out", str(tmp_path / "tc")])
    assert "WARNING: --early 2 leaves no timepoints after the early window" in capsys.readouterr().out


def test_a_class_with_no_read_anywhere_is_still_counted(tmp_path, capsys):
    """Never seen in the whole series is an answer, so it must not drop out of the report."""
    pat, cA, _, _ = make(tmp_path, **{"--taxon": "Myxococcota,Pseudomonadota"})
    assert len(set(pat["junction_class"])) == 2       # JC1 and JC2 are both followed
    counts = [str(count_sample(tmp_path, n, reads_from(cA, 800, 3))) for n in ("S1", "S2")]
    pd.DataFrame([{"sample": f"S{i}", "timepoint": f"t{i}", "compartment": "ML"}
                  for i in range(1, 3)]).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    ct.main(["report", "--counts", *counts, "--samples", str(tmp_path / "samples.tsv"),
             "--patterns", str(tmp_path / "ct" / "patterns.tsv"),
             "--early", "1", "--out", str(tmp_path / "tc")])
    out = capsys.readouterr().out
    assert "2 junction classes" in out                # not 1: JC2 had no read at all
    assert "Never seen at all: 1 of 2" in out
