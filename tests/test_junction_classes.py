"""Junction classes: junction_classes.py, count_features class counts, detect_state and insitu use."""

import importlib.util
import os
import random

import pandas as pd
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", "scripts", f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


jc = load("junction_classes")
cf = load("count_features")
ds = load("detect_state")
ins = load("insitu")

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def rand(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def catalogue(tmp_path):
    """Q carries host|element at 2000; O the same junction reversed at 1500 (with a breakpoint);
    Z the same junction forward at 1200 (no breakpoint); U is unrelated."""
    host, elem = rand(2000, 1), rand(1500, 2)
    q = host + elem + rand(1000, 3)
    o = rand(1000, 4) + rc(host[-500:] + elem) + rand(800, 5)      # junction at 1000 + 1500
    z = rand(700, 6) + host[-500:] + elem[:600] + rand(900, 7)     # junction at 1200
    u = rand(3000, 8)
    fa = tmp_path / "cat.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in (("Q", q), ("O", o), ("Z", z), ("U", u))))
    pysam.faidx(str(fa))
    bps = pd.DataFrame([dict(bp_id="B1", contig="Q", pos=2000, side="L"),
                        dict(bp_id="B2", contig="O", pos=2500, side="R"),
                        dict(bp_id="B3", contig="U", pos=1500, side="L")])
    bps.to_csv(tmp_path / "bps.tsv", sep="\t", index=False)
    return fa


def test_classes_join_copies_and_keep_unique_apart(tmp_path):
    fa = catalogue(tmp_path)
    jc.main(["--catalogue", str(fa), "--breakpoints", str(tmp_path / "bps.tsv"), "--threads", "2",
             "--out-classes", str(tmp_path / "c.tsv"), "--out-loci", str(tmp_path / "l.tsv")])
    c = pd.read_csv(tmp_path / "c.tsv", sep="\t").set_index("bp_id")
    assert c.at["B1", "junction_class"] == c.at["B2", "junction_class"]
    assert c.at["B1", "status"] == "shared" and c.at["B1", "n_loci"] == 3 and c.at["B1", "n_bps"] == 2
    assert c.at["B3", "status"] == "unique" and c.at["B3", "n_loci"] == 1
    loci = pd.read_csv(tmp_path / "l.tsv", sep="\t", keep_default_na=False).set_index("contig")
    assert set(loci.index) == {"Q", "O", "Z"}
    assert abs(loci.at["O", "pos"] - 2500) <= 2 and loci.at["O", "strand"] == "-"
    assert abs(loci.at["Z", "pos"] - 1200) <= 2 and loci.at["Z", "bp_ids"] == ""


def test_classify_flags_missing_self_hit_as_repeat():
    bps = pd.DataFrame([dict(bp_id="B1", contig="Q", pos=100)])
    classes, loci = jc.classify(bps, {"B1": [("O", 50, "+")]}, {"B1": False}, 10)
    assert classes.iloc[0]["status"] == "repeat" and len(loci) == 2


def bam_with_reads(tmp_path, reads):
    """reads: (contig, start, mapq); 150 bp reads, 150M."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": 5000} for n in ("Q", "O", "Z", "U")]}
    ids = {n: i for i, n in enumerate(("Q", "O", "Z", "U"))}
    path = str(tmp_path / "r.unsorted.bam")
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (c, s, q) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag = f"r{i}", "A" * 150, 0
            a.reference_id, a.reference_start, a.mapping_quality = ids[c], s, q
            a.cigarstring, a.query_qualities = "150M", pysam.qualitystring_to_array("I" * 150)
            out.write(a)
    pysam.sort("-o", str(tmp_path / "r.bam"), path)
    pysam.index(str(tmp_path / "r.bam"))
    return str(tmp_path / "r.bam")


def test_class_span_counts_every_locus_with_ties(tmp_path):
    bam = bam_with_reads(tmp_path, [("Q", 1925, 0), ("O", 2425, 30), ("Z", 1130, 0),
                                    ("Z", 1190, 40),     # only 10 bp left of the junction: not spanning
                                    ("U", 1425, 60)])
    args = type("A", (), dict(overhang=25, max_gap=10, read_type="short_se", junctions="",
                              junction_min_mapq=1))
    counter = cf.Counter(pysam.AlignmentFile(bam), args)
    assert counter.class_span([("Q", 2000), ("O", 2500), ("Z", 1200)]) == (3, 3)
    # the per-breakpoint count at Q excludes the tie
    assert counter.breakpoint("Q", 2000, "L") == (0, 0)


def test_detect_state_uses_class_count(tmp_path):
    d = tmp_path / "counts" / "s1"
    d.mkdir(parents=True)
    pd.DataFrame([dict(sample="s1", read_type="short_se", bp_id=b, span=n, bridge=0, window_reads=n,
                       window_reads_tied=0, flank_depth=20, flank_bp=1000, mean_read_len=150, overhang=25)
                  for b, n in (("B1", 0), ("B2", 1), ("B3", 0), ("B4", 3))]).to_csv(
        d / "s1.breakpoint_counts.tsv", sep="\t", index=False)
    pd.DataFrame(columns=["sample", "read_type", "es_id", "empty_split", "empty_pairs", "empty_remap",
                          "empty"]).to_csv(d / "s1.empty_site_counts.tsv", sep="\t", index=False)
    pd.DataFrame([dict(sample="s1", read_type="short_se", contig=c, own_bp=5000, reads=500, depth=20,
                       breadth=1.0) for c in ("C1", "C2")]).to_csv(d / "s1.contig_counts.tsv", sep="\t", index=False)
    pd.DataFrame([dict(sample="s1", junction_class="JC1", span=9, loci_with_reads=3)]).to_csv(
        d / "s1.junction_class_counts.tsv", sep="\t", index=False)
    classes = pd.DataFrame([dict(bp_id="B1", junction_class="JC1", status="shared", n_loci=3),
                            dict(bp_id="B2", junction_class="JC2", status="unique", n_loci=1),
                            dict(bp_id="B3", junction_class="JC3", status="unique", n_loci=1),
                            dict(bp_id="B4", junction_class="JC4", status="unique", n_loci=1)])
    samples = pd.DataFrame([dict(sample="s1", group="G", timepoint="1", compartment="X")])
    seg = pd.DataFrame([dict(segment_id="S1", contig="C1", bp_left="B1", bp_right="B2", empty_site=""),
                        dict(segment_id="S2", contig="C2", bp_left="B3", bp_right="B4", empty_site="")])

    def states(mode):
        bp, es, ct = ds.load_counts(samples, str(tmp_path / "counts"), None, classes, mode)
        args = type("A", (), dict(min_reads=2, alpha=0.05, absent_fraction=1.0, min_boundaries=2,
                                  window_min_prop=0.9, contig_min_breadth=0.5, contig_breadth_ratio=0.5,
                                  shared_junction=mode))
        return ds.call_states(seg, bp, es, ct, args).set_index("segment_id")

    # pool: the shared left breakpoint takes the class's 9 reads; the unique right one keeps its 1
    st = states("pool")
    assert st.loc["S1", "n_left"] == 9 and st.loc["S1", "n_right"] == 1
    assert st.loc["S1", "n_span_own"] == 1 and st.loc["S1", "junction_loci"] == 3
    assert st.loc["S1", "state"] == "partial" and pd.isna(st.loc["S1", "carrier_frac_depth"])
    assert st.loc["S2", "junction_loci"] == 1 and st.loc["S2", "n_span_own"] == st.loc["S2", "n_span"] == 3

    # block_absent: the class count is reported but does not make S1 partial; it does keep the
    # segment out of absent, which its own 1 read (against lam 20) would otherwise earn
    st = states("block_absent")
    assert st.loc["S1", "n_left"] == 0 and st.loc["S1", "n_span"] == st.loc["S1", "n_span_own"] == 1
    assert st.loc["S1", "n_span_class"] == 10 and st.loc["S1", "junction_loci"] == 3
    assert st.loc["S1", "state"] == "undetermined"

    # ignore: same counts as block_absent, but nothing stops the absent call
    st = states("ignore")
    assert st.loc["S1", "n_span"] == 1 and st.loc["S1", "n_span_class"] == 10
    assert st.loc["S1", "state"] == "absent"


def run_insitu(tmp_path, lineages, mode="exclude"):
    st = []
    for t, seg, state in ((1, "SR", "absent"), (1, "SD", "present"), (2, "SR", "present"), (2, "SD", "present")):
        st.append({"group": "G", "timepoint": str(t), "compartment": "X", "segment_id": seg, "state": state,
                   "n": 5 if state == "present" else 0, "n_span": 0, "lam": 10, "p_miss": 0,
                   "empty": float("nan"), "flank_depth": 10, "carrier_frac_depth": 0.5,
                   "carrier_frac_empty": "", "n_breakpoints": 2})
    pd.DataFrame(st).to_csv(tmp_path / "states.tsv", sep="\t", index=False)
    pd.DataFrame([dict(segment_id="SR", contig="R", bp_left="B1", bp_right="B2"),
                  dict(segment_id="SD", contig="D", bp_left="B3", bp_right="B4")]).to_csv(
        tmp_path / "segments.tsv", sep="\t", index=False)
    pd.DataFrame([dict(event_id="EV1", segment_1="SR", segment_2="SD")]).to_csv(
        tmp_path / "ev.tsv", sep="\t", index=False)
    pd.DataFrame([dict(bp_id=b, junction_class=c, status=s, n_loci=n, n_contigs=n, n_bps=1)
                  for b, c, s, n in (("B1", "JC1", "shared", 2), ("B2", "JC2", "unique", 1),
                                     ("B3", "JC3", "unique", 1), ("B4", "JC4", "unique", 1))]).to_csv(
        tmp_path / "jc.tsv", sep="\t", index=False)
    pd.DataFrame([dict(junction_class="JC1", contig=c, pos=p, strand="+", bp_ids=b)
                  for c, p, b in (("R", 100, "B1"), ("X", 900, ""))]).to_csv(tmp_path / "jl.tsv", sep="\t", index=False)
    (tmp_path / "tax.tsv").write_text("".join(f"{c}\t1\tspecies\tx\t{lin}\n" for c, lin in lineages.items()))
    ins.main(["--states", str(tmp_path / "states.tsv"), "--segments", str(tmp_path / "segments.tsv"),
              "--event-segments", str(tmp_path / "ev.tsv"), "--contig-taxonomy", str(tmp_path / "tax.tsv"),
              "--lineage-filter", "discordant", "--junction-classes", str(tmp_path / "jc.tsv"),
              "--junction-loci", str(tmp_path / "jl.tsv"), "--ambiguous-host", mode,
              "--out", str(tmp_path / "out.tsv"), "--excluded", str(tmp_path / "ex.tsv")])
    return (pd.read_csv(tmp_path / "out.tsv", sep="\t", keep_default_na=False),
            pd.read_csv(tmp_path / "ex.tsv", sep="\t", keep_default_na=False))


R = "d__Bacteria;p__A;c__A;o__A;f__A;g__A;s__A r"
D = "d__Bacteria;p__B;c__B;o__B;f__B;g__B;s__B d"


def test_junction_shared_within_lineage_is_kept(tmp_path):
    out, ex = run_insitu(tmp_path, {"R": R, "D": D, "X": R})
    assert len(out) == 1 and out.iloc[0]["recipient_junction_contigs"] == 1
    assert out.iloc[0]["recipient_junction_discordant"] == 0


def test_junction_shared_with_other_lineage_is_ambiguous(tmp_path):
    other = "d__Bacteria;p__C;c__C;o__C;f__C;g__C;s__C x"
    out, ex = run_insitu(tmp_path, {"R": R, "D": D, "X": other})
    assert out.empty and list(ex["reason"]) == ["ambiguous_host"]
    out, _ = run_insitu(tmp_path, {"R": R, "D": D, "X": other}, mode="keep")
    assert len(out) == 1 and out.iloc[0]["recipient_junction_discordant"] == 1


def test_long_read_window_separates_copies_a_long_read_would_tell_apart(tmp_path):
    """At +-75 bp, Q, O (500 bp of the host flank) and D (1200 bp, identical over +-1 kb) are one
    class. At the long-read scale (+-1000, asm5) only D stays with Q: a long read crossing O's
    junction reaches past the 500 shared bp and is placed on O by itself."""
    host, elem = rand(2000, 1), rand(1500, 2)
    seqs = {"Q": host + elem + rand(1000, 3),
            "O": rand(1000, 4) + rc(host[-500:] + elem) + rand(800, 5),     # junction at 2500
            "D": rand(900, 9) + host[-1200:] + elem[:1200] + rand(700, 10)}  # junction at 2100
    fa = tmp_path / "cat.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    pysam.faidx(str(fa))
    pd.DataFrame([dict(bp_id="B1", contig="Q", pos=2000, side="L"),
                  dict(bp_id="B2", contig="O", pos=2500, side="R")]).to_csv(
        tmp_path / "bps.tsv", sep="\t", index=False)

    def run(half):
        jc.main(["--catalogue", str(fa), "--breakpoints", str(tmp_path / "bps.tsv"), "--half", str(half),
                 "--out-classes", str(tmp_path / f"c{half}.tsv"), "--out-loci", str(tmp_path / f"l{half}.tsv")])
        return (pd.read_csv(tmp_path / f"c{half}.tsv", sep="\t").set_index("bp_id"),
                pd.read_csv(tmp_path / f"l{half}.tsv", sep="\t"))

    c, l = run(75)
    assert c.at["B1", "junction_class"] == c.at["B2", "junction_class"]
    assert c.at["B1", "n_loci"] == 3 and set(l["contig"]) == {"Q", "O", "D"}

    c, l = run(1000)
    assert c.at["B1", "junction_class"] != c.at["B2", "junction_class"]
    assert c.at["B1", "status"] == "shared" and c.at["B1", "n_loci"] == 2 and c.at["B1", "n_bps"] == 1
    assert set(l["contig"]) == {"Q", "D"}
    d = l.set_index("contig").loc["D"]
    assert abs(d["pos"] - 2100) <= 10 and d["strand"] == "+"
    assert c.at["B2", "status"] == "unique"
