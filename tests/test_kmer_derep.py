"""tools/kmer_derep.py: grouping contigs by shared k-mer content."""
import importlib.util
import os
import random
import sys

import numpy as np
import pytest
import pandas as pd

_p = os.path.join(os.path.dirname(__file__), "..", "tools", "kmer_derep.py")
_s = importlib.util.spec_from_file_location("kmer_derep", _p)
kd = importlib.util.module_from_spec(_s)
sys.modules["kmer_derep"] = kd
_s.loader.exec_module(kd)


def seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_mix_spreads_consecutive_kmers():
    """Raw k-mers of overlapping windows are highly correlated; thresholding needs a hash."""
    raw = np.arange(1000, dtype=np.uint64)
    h = kd.mix(raw)
    assert len(np.unique(h)) == 1000
    # roughly a tenth should fall in the lowest tenth of the range
    low = int((h < np.uint64((1 << 64) // 10)).sum())
    assert 50 < low < 160


def test_sketch_is_a_fraction_of_the_kmers_and_is_deterministic():
    rng = random.Random(0)
    s = seq(20000, rng).encode()
    a = kd.sketch(s, 31, 50)
    assert np.array_equal(a, kd.sketch(s, 31, 50))
    assert 200 < len(a) < 600                      # ~20000/50, with sampling slack
    assert len(kd.sketch(s, 31, 200)) < len(a)     # a coarser scale keeps fewer


def test_sketch_of_a_too_short_sequence_is_empty_or_tiny():
    assert len(kd.sketch(b"ACGT", 31, 50)) == 0


def test_identical_contigs_group_together():
    rng = random.Random(1)
    s = seq(5000, rng).encode()
    sk = [kd.sketch(s, 31, 50), kd.sketch(s, 31, 50), kd.sketch(seq(5000, rng).encode(), 31, 50)]
    groups, edges = kd.group(sk, [0, 1, 2], 0.8, 200, 0)
    assert len(groups) == 2 and edges == 1
    assert sorted(len(v) for v in groups.values()) == [1, 2]


def test_mutually_overlapping_fragments_group_although_neither_contains_the_other():
    """The case containment-based dereplication cannot reach."""
    rng = random.Random(2)
    genome = seq(30000, rng)
    a = genome[:20000].encode()                    # overlap 10000-20000, each extends past
    b = genome[10000:30000].encode()
    sa, sb = kd.sketch(a, 31, 50), kd.sketch(b, 31, 50)
    shared = len(np.intersect1d(sa, sb)) / min(len(sa), len(sb))
    assert 0.4 < shared < 0.6                      # half of each, by construction
    assert len(kd.group([sa, sb], [0, 1], 0.4, 200, 0)[0]) == 1    # joined at 0.4
    assert len(kd.group([sa, sb], [0, 1], 0.8, 200, 0)[0]) == 2    # not at 0.8


def test_a_shared_element_alone_does_not_join_two_contigs():
    """Two different organisms carrying one mobile element must stay apart."""
    rng = random.Random(3)
    element = seq(2200, rng)
    a = (seq(20000, rng) + element).encode()
    b = (seq(20000, rng) + element).encode()
    sk = [kd.sketch(a, 31, 50), kd.sketch(b, 31, 50)]
    assert len(kd.group(sk, [0, 1], 0.8, 200, 0)[0]) == 2


def test_max_group_breaks_up_a_chain():
    """Single linkage chains; the cap leaves a runaway group ungrouped rather than guessing."""
    rng = random.Random(4)
    g = seq(60000, rng)
    sk = [kd.sketch(g[i * 5000:i * 5000 + 12000].encode(), 31, 50) for i in range(6)]
    chained, _ = kd.group(sk, list(range(6)), 0.5, 200, 0)
    assert max(len(v) for v in chained.values()) > 2       # it does chain
    capped, _ = kd.group(sk, list(range(6)), 0.5, 200, max_group=2)
    assert all(len(v) == 1 for v in capped.values())       # and the cap dissolves it


def test_max_postings_ignores_a_hash_everybody_has():
    rng = random.Random(5)
    s = kd.sketch(seq(5000, rng).encode(), 31, 50)
    many = [s.copy() for _ in range(10)]
    assert len(kd.group(many, list(range(10)), 0.8, 200, 0)[0]) == 1
    assert len(kd.group(many, list(range(10)), 0.8, 5, 0)[0]) == 10   # every hash skipped


def _catalogue(tmp_path, recs):
    fa = tmp_path / "cat.fasta"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
    names = tmp_path / "names.txt"
    names.write_text("".join(n + "\n" for n, _ in recs))
    return fa, names


def test_end_to_end_picks_the_longest_as_representative(tmp_path):
    rng = random.Random(6)
    g = seq(30000, rng)
    recs = [("short", g[:12000]), ("long", g[:25000]), ("other", seq(12000, rng))]
    fa, names = _catalogue(tmp_path, recs)
    out = tmp_path / "groups.tsv"
    kd.main(["--catalogue", str(fa), "--contigs", str(names), "--out-groups", str(out),
             "--containment", "0.8"])
    df = pd.read_csv(out, sep="\t").set_index("contig")
    assert df.loc["short", "group"] == df.loc["long", "group"]
    assert df.loc["short", "representative"] == "long"      # longest wins
    assert df.loc["other", "group_size"] == 1


def test_junction_loss_is_reported(tmp_path, capsys):
    """A junction carried only by a non-representative would vanish from the catalogue."""
    rng = random.Random(7)
    g = seq(30000, rng)
    recs = [("short", g[:12000]), ("long", g[:25000])]
    fa, names = _catalogue(tmp_path, recs)
    jl = tmp_path / "jl.tsv"
    pd.DataFrame([dict(junction_class="J1", contig="long", pos=1, strand="+"),
                  dict(junction_class="J2", contig="short", pos=2, strand="+")]
                 ).to_csv(jl, sep="\t", index=False)
    out = tmp_path / "groups.tsv"
    kd.main(["--catalogue", str(fa), "--contigs", str(names), "--out-groups", str(out),
             "--junction-loci", str(jl), "--method", "linkage"])
    err = capsys.readouterr().err
    assert "2 classes on these contigs" in err and "leaves 1" in err


def test_sweep_reports_a_row_per_threshold(tmp_path, capsys):
    """One pass over the catalogue, several thresholds: the trade-off curve in one run."""
    rng = random.Random(8)
    g = seq(40000, rng)
    recs = [("a", g[:20000]), ("b", g[10000:30000]), ("c", seq(15000, rng))]
    fa, names = _catalogue(tmp_path, recs)
    out = tmp_path / "groups.tsv"
    kd.main(["--catalogue", str(fa), "--contigs", str(names), "--out-groups", str(out),
             "--containment", "0.4,0.8", "--method", "linkage"])
    err = capsys.readouterr().err
    assert "containment" in err and "0.40" in err and "0.80" in err
    # loose joins the overlapping pair, strict does not
    assert "2" in err and "3" in err


def test_write_at_chooses_which_threshold_is_written(tmp_path):
    rng = random.Random(9)
    g = seq(40000, rng)
    recs = [("a", g[:20000]), ("b", g[10000:30000])]
    fa, names = _catalogue(tmp_path, recs)
    out = tmp_path / "groups.tsv"
    kd.main(["--catalogue", str(fa), "--contigs", str(names), "--out-groups", str(out),
             "--containment", "0.4,0.9", "--write-at", "0.9", "--method", "linkage"])
    assert pd.read_csv(out, sep="\t")["group"].nunique() == 2      # strict: kept apart
    kd.main(["--catalogue", str(fa), "--contigs", str(names), "--out-groups", str(out),
             "--containment", "0.4,0.9", "--write-at", "0.4", "--method", "linkage"])
    assert pd.read_csv(out, sep="\t")["group"].nunique() == 1      # loose: merged


# ── greedy coverage ──────────────────────────────────────────────────────────

def test_greedy_folds_in_a_contained_contig_and_keeps_a_novel_one():
    rng = random.Random(10)
    g = seq(40000, rng)
    full = kd.sketch(g[:25000].encode(), 31, 50)
    inside = kd.sketch(g[:12000].encode(), 31, 50)
    elsewhere = kd.sketch(seq(15000, rng).encode(), 31, 50)
    kept, owner = kd.greedy_cover([full, inside, elsewhere], [0, 1, 2], 0.2)
    assert owner[1] == 0                 # contained: folded into the long one
    assert owner[2] == 2                 # unrelated: kept
    assert sorted(kept) == [0, 2]


def test_greedy_does_not_chain():
    """A~B and B~C must not put A with C: the failure that gave a group of 12,039."""
    rng = random.Random(11)
    g = seq(90000, rng)
    a = kd.sketch(g[0:30000].encode(), 31, 50)
    b = kd.sketch(g[20000:50000].encode(), 31, 50)
    c = kd.sketch(g[40000:70000].encode(), 31, 50)
    kept, owner = kd.greedy_cover([a, b, c], [0, 1, 2], 0.2)
    # each adds two thirds of itself, so all three survive; none is swallowed by a chain
    assert len(kept) == 3
    assert owner[0] == 0 and owner[1] == 1 and owner[2] == 2


def test_greedy_keeps_everything_when_novelty_is_zero():
    rng = random.Random(12)
    g = seq(30000, rng)
    sk = [kd.sketch(g[:20000].encode(), 31, 50), kd.sketch(g[:10000].encode(), 31, 50)]
    kept, _ = kd.greedy_cover(sk, [0, 1], 0.0)
    assert len(kept) == 2


def test_junction_topup_restores_a_dropped_carrier(tmp_path):
    """A contig whose only novelty is a junction falls under the bar; losing it deletes
    a detected event from the catalogue, so it is added back exactly."""
    names = ["long", "folded"]
    lens = [25000, 12000]
    owner = {0: 0, 1: 0}
    jl = pd.DataFrame([dict(junction_class="J1", contig="long"),
                       dict(junction_class="J2", contig="folded")])
    added = kd.junction_topup(jl, names, owner, lens, {"long": 0, "folded": 1})
    assert added == 1 and owner[1] == 1


def test_junction_topup_adds_nothing_when_a_carrier_is_already_kept(tmp_path):
    names = ["long", "folded"]
    owner = {0: 0, 1: 0}
    jl = pd.DataFrame([dict(junction_class="J1", contig="long"),
                       dict(junction_class="J1", contig="folded")])
    assert kd.junction_topup(jl, names, owner, [25000, 12000], {"long": 0, "folded": 1}) == 0


def test_greedy_end_to_end_reports_full_junction_retention(tmp_path, capsys):
    rng = random.Random(13)
    g = seq(40000, rng)
    recs = [("long", g[:25000]), ("inside", g[:12000]), ("other", seq(15000, rng))]
    fa, names = _catalogue(tmp_path, recs)
    jl = tmp_path / "jl.tsv"
    pd.DataFrame([dict(junction_class="J1", contig="long"),
                  dict(junction_class="J2", contig="inside")]).to_csv(jl, sep="\t", index=False)
    out = tmp_path / "groups.tsv"
    kd.main(["--catalogue", str(fa), "--contigs", str(names), "--out-groups", str(out),
             "--junction-loci", str(jl), "--novelty", "0.2,0.5"])
    err = capsys.readouterr().err
    assert "novelty" in err
    df = pd.read_csv(out, sep="\t")
    assert set(df.columns) >= {"contig", "representative", "kept", "group_size"}


def test_all_takes_every_contig(tmp_path):
    rng = random.Random(14)
    recs = [(f"c{i}", seq(4000, rng)) for i in range(5)]
    fa, _ = _catalogue(tmp_path, recs)
    out = tmp_path / "groups.tsv"
    kd.main(["--catalogue", str(fa), "--all", "--out-groups", str(out), "--progress", "0"])
    assert len(pd.read_csv(out, sep="\t")) == 5


def test_contigs_and_all_are_exclusive(tmp_path):
    rng = random.Random(15)
    fa, names = _catalogue(tmp_path, [("a", seq(4000, rng))])
    with pytest.raises(SystemExit):
        kd.main(["--catalogue", str(fa), "--all", "--contigs", str(names),
                 "--out-groups", str(tmp_path / "g.tsv")])


def test_greedy_keeps_a_contig_too_short_to_judge():
    """Folding on one or two hashes is a coin toss, and a wrong fold deletes a contig."""
    rng = random.Random(16)
    g = seq(40000, rng)
    full = kd.sketch(g.encode(), 31, 50)
    tiny = kd.sketch(g[:200].encode(), 31, 50)       # a handful of hashes, all inside full
    assert len(tiny) < 5
    kept, owner = kd.greedy_cover([full, tiny], [0, 1], 0.2, min_sketch=5)
    assert owner[1] == 1 and sorted(kept) == [0, 1]
    kept, owner = kd.greedy_cover([full, tiny], [0, 1], 0.2, min_sketch=1)
    assert owner[1] == 0                             # judged, and folded, when allowed


def test_writes_a_dereplicated_catalogue_and_a_clusters_table(tmp_path):
    """Drop-in for the mmseqs step: same two outputs, same layout."""
    rng = random.Random(17)
    g = seq(40000, rng)
    recs = [("long", g[:25000]), ("inside", g[:12000]), ("other", seq(15000, rng))]
    fa, names = _catalogue(tmp_path, recs)
    out_fa, out_cl = tmp_path / "rep_seq.fasta", tmp_path / "clusters.tsv"
    kd.main(["--catalogue", str(fa), "--all", "--out-fasta", str(out_fa),
             "--out-clusters", str(out_cl), "--novelty", "0.2"])
    kept = [l[1:].strip() for l in open(out_fa) if l.startswith(">")]
    assert sorted(kept) == ["long", "other"]            # the contained one is folded
    cl = pd.read_csv(out_cl, sep="\t", header=None, names=["rep", "member"])
    assert len(cl) == 3                                  # every contig appears exactly once
    assert cl[cl.member == "inside"].rep.iloc[0] == "long"
    assert set(cl[cl.rep == cl.member].rep) == {"long", "other"}


def test_a_contig_only_70_percent_contained_is_kept(tmp_path):
    """mmseqs -c 0.6 removes it and its remaining 30% leaves the catalogue; greedy keeps it."""
    rng = random.Random(18)
    g = seq(40000, rng)
    # the member is 15 kb, 10.5 kb of it inside the longer rep and 4.5 kb past its end:
    # 70% coverage, so mmseqs -c 0.6 drops it and that 4.5 kb leaves the catalogue
    recs = [("rep", g[:21000]), ("member", g[10500:25500])]
    fa, _ = _catalogue(tmp_path, recs)
    out_fa = tmp_path / "rep_seq.fasta"
    kd.main(["--catalogue", str(fa), "--all", "--out-fasta", str(out_fa), "--novelty", "0.2"])
    assert sorted(l[1:].strip() for l in open(out_fa) if l.startswith(">")) == ["member", "rep"]


def test_at_least_one_output_is_required(tmp_path):
    rng = random.Random(19)
    fa, _ = _catalogue(tmp_path, [("a", seq(4000, rng))])
    with pytest.raises(SystemExit):
        kd.main(["--catalogue", str(fa), "--all"])
