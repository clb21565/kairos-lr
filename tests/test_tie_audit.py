"""tools/tie_audit.py: tie partners, classes at larger W, and the copy comparison through a read."""

import os
import random
import sys

import mappy
import pandas as pd
import pysam

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools"))
import tie_audit as ta  # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def rand(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def mutate(s, every, seed):
    r = random.Random(seed)
    s = list(s)
    for i in range(every // 2, len(s), every):
        s[i] = r.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def write_bam(tmp_path, fa, reads):
    """Map reads with mappy (secondaries kept) and write primaries and secondaries as minimap2 would."""
    al = mappy.Aligner(str(fa), preset="map-hifi", best_n=5)
    names = al.seq_names
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "SQ": [{"SN": n, "LN": len(al.seq(n))} for n in names]}
    ids = {n: i for i, n in enumerate(names)}
    raw = str(tmp_path / "r.unsorted.bam")
    with pysam.AlignmentFile(raw, "wb", header=header) as out:
        for qn, seq in reads:
            hits = list(al.map(seq))
            prim = [h for h in hits if h.is_primary]
            best = max((h.mlen for h in hits), default=0)
            n_eq = sum(h.mlen >= best for h in hits)
            for h in hits:
                if not h.is_primary and h.mlen < 0.9 * best:
                    continue
                s = seq if h.strand == 1 else rc(seq)
                lc, rc_ = (h.q_st, len(seq) - h.q_en) if h.strand == 1 else (len(seq) - h.q_en, h.q_st)
                cig = ([(4, lc)] if lc else []) + [(op, n) for n, op in h.cigar] + ([(4, rc_)] if rc_ else [])
                a = pysam.AlignedSegment()
                a.query_name = qn
                a.flag = (16 if h.strand == -1 else 0) | (0 if h.is_primary else 256)
                a.reference_id, a.reference_start = ids[h.ctg], h.r_st
                a.mapping_quality = (0 if n_eq > 1 else 60) if h.is_primary else 0
                a.cigartuples = cig
                a.query_sequence = s if h.is_primary else None
                a.set_tag("AS", h.mlen)
                out.write(a)
            assert prim, qn
    pysam.sort("-o", str(tmp_path / "r.bam"), raw)
    pysam.index(str(tmp_path / "r.bam"))
    return str(tmp_path / "r.bam")


def setup(tmp_path):
    """Q: host|element at 5000. D: the same junction, identical over +-1500 bp, then unrelated.
    V: the same junction region over +-3000 bp but with a difference every 200 bp (copies a
    long read can tell apart only if its errors allow). U unrelated."""
    host, elem = rand(5000, 1), rand(5000, 2)
    q = host + elem
    d = rand(2000, 3) + host[-1500:] + elem[:1500] + rand(2000, 4)          # junction at 3500
    v = rand(1000, 5) + mutate(host[-3000:] + elem[:3000], 200, 6) + rand(1000, 7)  # junction at 4000
    u = rand(6000, 8)
    fa = tmp_path / "cat.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in (("Q", q), ("D", d), ("V", v), ("U", u))))
    pysam.faidx(str(fa))
    feats = tmp_path / "feat"
    feats.mkdir()
    pd.DataFrame([dict(bp_id="B1", contig="Q", pos=5000, side="L"),
                  dict(bp_id="B2", contig="U", pos=3000, side="L")]).to_csv(feats / "breakpoints.tsv", sep="\t", index=False)
    pd.DataFrame([dict(bp_id="B1", junction_class="JC1", status="shared", n_loci=3, n_contigs=3, n_bps=1),
                  dict(bp_id="B2", junction_class="JC2", status="unique", n_loci=1, n_contigs=1, n_bps=1)]
                 ).to_csv(feats / "junction_classes.tsv", sep="\t", index=False)
    pd.DataFrame([dict(junction_class="JC1", contig="Q", pos=5000, strand="+", bp_ids="B1"),
                  dict(junction_class="JC1", contig="D", pos=3500, strand="+", bp_ids=""),
                  dict(junction_class="JC1", contig="V", pos=4000, strand="+", bp_ids="")]
                 ).to_csv(feats / "junction_loci.tsv", sep="\t", index=False)
    # reads from Q across the junction: short overhang (inside D's identical stretch, ties with D),
    # long overhang (reaches past D's 1500 bp, unique); one reverse-strand short read
    reads = [(f"short{i}", q[4400 + 10 * i:5600 + 10 * i]) for i in range(3)]
    reads += [("rev0", rc(q[4500:5500]))]
    reads += [(f"long{i}", q[3000 + i:7000 + i]) for i in range(2)]
    return fa, feats, reads


def test_view_and_compare_through_a_read(tmp_path):
    fa, feats, reads = setup(tmp_path)
    bam = pysam.AlignmentFile(write_bam(tmp_path, fa, reads))
    fasta = pysam.FastaFile(str(fa))
    alns = [a for a in bam.fetch("Q", 4999, 5001) if a.query_name == "rev0"]
    assert alns and alns[0].is_reverse
    a = alns[0]
    rlen = ta.read_length(a)
    assert abs(ta.junction_q(a, 5000, rlen) - 500) <= 1
    view, lo, hi = ta.read_view(a, fasta, rlen)
    seq = rc(fasta.fetch("Q", 4500, 5500))
    assert all(view[i][0] == seq[i] for i in range(lo, hi) if view.get(i) and view[i][0])
    # Q against itself: no differences, censored both sides
    n, nd, dl, lc, dr, rcen = ta.compare((view, lo, hi), (view, lo, hi), 500)
    assert nd == 0 and lc and rcen and n == hi - lo


def test_window_matcher_splits_classes_at_larger_w(tmp_path):
    fa, feats, reads = setup(tmp_path)
    args = ta.parse_args(["--reuse", "--out-prefix", str(tmp_path / "x")])
    m = ta.WindowMatcher(pysam.FastaFile(str(fa)), args)
    own, d, v = ("Q", 5000), ("D", 3500), ("V", 4000)
    assert m.same(own, d, 75) and m.same(own, d, 1000)
    assert not m.same(own, d, 2000)                 # D's copy ends 1500 bp out
    # a difference every 200 bp is 99.5% identity, above the 99% bar: V stays in at every W it covers
    assert m.same(own, v, 75) and m.same(own, v, 1000)
    assert not m.same(own, ("U", 3000), 75)


def test_audit_end_to_end(tmp_path):
    fa, feats, reads = setup(tmp_path)
    bam = write_bam(tmp_path, fa, reads)
    pre = str(tmp_path / "out" / "AAI9")
    ta.main(["--bam", bam, "--catalogue", str(fa), "--features", str(feats), "--windows", "75,1000,2000",
             "--n-bps", "0", "--min-reads", "2", "--out-prefix", pre])
    bp = pd.read_csv(pre + ".breakpoints.tsv", sep="\t").set_index("W")
    reads_t = pd.read_csv(pre + ".reads.tsv", sep="\t")
    s = pd.read_csv(pre + ".summary.tsv", sep="\t")
    # the four short reads tie Q with D (identical over their whole span); minimap2 puts each
    # primary on one copy at random, so only those whose primary is on Q have rows here
    tied = reads_t[reads_t["partner"].str.startswith("D")]
    assert len(tied) >= 1 and (tied["kind"] == "identical").all() and (tied["n_compared"] >= 900).all()
    assert tied["same_class_W1000"].all() and not tied["same_class_W2000"].any()
    # partners V differ every 200 bp, seen through the read
    v = reads_t[reads_t["partner"].str.startswith("V")]
    assert len(v) and (v["kind"] == "differing").all() and (v[["d_left", "d_right"]].min(axis=1) < 200).all()
    # long reads are placed on Q alone; their 99.5% V secondaries are not ties
    assert bp.at[75, "own"] == 2 and bp.at[75, "carried"] == 6
    # at W 2000 D leaves the class: short reads whose primary landed on D are split off
    n_on_d = 4 - len(tied)
    assert bp.at[2000, "n_loci"] == 2 and bp.at[2000, "split"] == n_on_d and bp.at[1000, "split"] == 0
    assert set(s["metric"]) >= {"tied_reads", "risk_new", "gained", "tie_pairs_identical_over_span"}


def test_risk_when_split_ties_leave_the_own_locus_open(tmp_path):
    """No confident reads at Q, four tied short reads: at +-75 the class blocks absent; at a W
    that drops D, the reads on D leave Q open while they carry its junction (risk_new)."""
    fa, feats, reads = setup(tmp_path)
    bam = write_bam(tmp_path, fa, [r for r in reads if not r[0].startswith("long")])
    pre = str(tmp_path / "o" / "x")
    ta.main(["--bam", bam, "--catalogue", str(fa), "--features", str(feats), "--windows", "75,2000",
             "--n-bps", "0", "--min-reads", "2", "--out-prefix", pre])
    bp = pd.read_csv(pre + ".breakpoints.tsv", sep="\t").set_index("W")
    assert bp.at[75, "blocked"] and not bp.at[75, "open"]
    # mappy is deterministic: one of the four primaries lands on Q, three on D
    assert bp.at[2000, "class_primary"] == 1 and bp.at[2000, "split"] == 3 and bp.at[2000, "carried"] == 4
    assert bp.at[2000, "open"] and bp.at[2000, "risk_new"] and not bp.at[2000, "gained"]
    sludge = tmp_path / "as.tsv"
    pd.DataFrame([dict(bp_id="B1", span=5)]).to_csv(sludge, sep="\t", index=False)
    ta.main(["--reuse", "--sludge-counts", str(sludge), "--out-prefix", pre])
    s = pd.read_csv(pre + ".summary.tsv", sep="\t")
    share = s[(s["W"] == "2000") & (s["metric"] == "risk_new_share_of_sludge_present")]["value"].iloc[0]
    assert float(share) == float(bp.at[2000, "risk_new"])
