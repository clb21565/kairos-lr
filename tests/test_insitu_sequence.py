"""scripts/insitu.py --catalogue: does an event's pair share an element, or a genome?

The lineage filter separates the two only when both contigs are classified. These cover the
sequence gate that answers it when taxonomy cannot.
"""
import importlib.util
import os
import random
import sys

import pandas as pd
import pytest

_p = os.path.join(os.path.dirname(__file__), "..", "scripts", "insitu.py")
_s = importlib.util.spec_from_file_location("insitu", _p)
ins = importlib.util.module_from_spec(_s)
sys.modules["insitu"] = ins
_s.loader.exec_module(ins)

# Full lineages: two that agree only as far as they go count as "unresolved", not "same".
ECOLI = ("d_Bacteria;p_Pseudomonadota;c_Gammaproteobacteria;o_Enterobacterales;"
         "f_Enterobacteriaceae;g_Escherichia;s_Escherichia coli")
MYX = ("d_Bacteria;p_Myxococcota;c_Polyangia;o_Polyangiales;f_Polyangiaceae;"
       "g_Sorangium;s_Sorangium cellulosum")


def seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


# R receives, D gives: R is absent at t1 and present at t2, D present throughout.
DIRECTED = [(1, "SD", "present"), (1, "SR", "absent"),
            (2, "SD", "present"), (2, "SR", "present")]


def states():
    out = []
    for t, segid, state in DIRECTED:
        out.append({"group": "G", "timepoint": str(t), "compartment": "X", "segment_id": segid,
                    "state": state, "n": 5 if state == "present" else 0, "n_span": 0, "lam": 10,
                    "p_miss": 0, "empty": float("nan"), "flank_depth": 10,
                    "carrier_frac_depth": 0.5, "carrier_frac_empty": "", "n_breakpoints": 2})
    return pd.DataFrame(out)


def run(tmp_path, contigs, regions, lineages=None, extra=()):
    """One event R<-D; `regions` gives (start, end) per segment."""
    states().to_csv(tmp_path / "states.tsv", sep="\t", index=False)
    pd.DataFrame([dict(segment_id="SR", contig="R", bp_left="B1", bp_right="",
                       shared_start=regions["SR"][0], shared_end=regions["SR"][1]),
                  dict(segment_id="SD", contig="D", bp_left="B2", bp_right="",
                       shared_start=regions["SD"][0], shared_end=regions["SD"][1])]
                 ).to_csv(tmp_path / "segments.tsv", sep="\t", index=False)
    pd.DataFrame({"event_id": ["EV1"], "segment_1": ["SR"], "segment_2": ["SD"]}
                 ).to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    (tmp_path / "cat.fa").write_text("".join(f">{n}\n{s}\n" for n, s in contigs.items()))
    argv = ["--states", str(tmp_path / "states.tsv"),
            "--segments", str(tmp_path / "segments.tsv"),
            "--event-segments", str(tmp_path / "ev.tsv"),
            "--catalogue", str(tmp_path / "cat.fa"),
            "--out", str(tmp_path / "out.tsv"), "--excluded", str(tmp_path / "ex.tsv")]
    if lineages is None:
        argv += ["--lineage-filter", "none"]
    else:
        (tmp_path / "tax.tsv").write_text("".join(
            f"{c}\t1\tspecies\tx\t{l}\n" for c, l in lineages.items()))
        argv += ["--contig-taxonomy", str(tmp_path / "tax.tsv")]
    ins.main(argv + list(extra))
    return (pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str, keep_default_na=False),
            pd.read_csv(tmp_path / "ex.tsv", sep="\t", dtype=str, keep_default_na=False))


def transfer(rng):
    """Two unrelated contigs sharing one 2 kb element."""
    el = seq(2000, rng)
    return {"R": seq(9000, rng) + el, "D": seq(4000, rng) + el}, \
           {"SR": (9000, 11000), "SD": (4000, 6000)}


def twice_assembled(rng):
    g = seq(20000, rng)
    return {"R": g[:16000], "D": g[3000:]}, {"SR": (0, 2000), "SD": (0, 2000)}


# ── the gate ────────────────────────────────────────────────────────────────────────────────

def test_a_transfer_is_kept_and_carries_its_ratio(tmp_path):
    out, ex = run(tmp_path, *transfer(random.Random(0)))
    assert len(out) == 1 and len(ex) == 0
    assert 0.9 <= float(out.excess_ratio[0]) <= 1.2
    assert out.pair_events[0] == "1"


def test_one_organism_assembled_twice_is_excluded(tmp_path):
    out, ex = run(tmp_path, *twice_assembled(random.Random(1)))
    assert len(out) == 0 and len(ex) == 1
    assert ex.reason[0] == "shares_genome"
    assert float(ex.excess_ratio[0]) > 5


def test_the_threshold_is_what_decides(tmp_path):
    c, r = twice_assembled(random.Random(2))
    out, _ = run(tmp_path, c, r, extra=["--max-excess", "100"])
    assert len(out) == 1


def test_the_gate_runs_without_taxonomy(tmp_path):
    """The point of it: sequence answers what a missing assignment cannot."""
    out, ex = run(tmp_path, *twice_assembled(random.Random(3)))
    assert ex.reason[0] == "shares_genome"


def test_sequence_keeps_an_unresolved_pair_that_shares_only_its_region(tmp_path):
    """--lineage-filter discordant drops this for want of a classification; sequence keeps it."""
    c, r = transfer(random.Random(4))
    out, ex = run(tmp_path, c, r, lineages={"D": ECOLI}, extra=["--lineage-filter", "sequence"])
    assert len(out) == 1 and len(ex) == 0
    assert out.lineage_relation[0] == "unresolved"


def test_discordant_still_drops_that_pair(tmp_path):
    c, r = transfer(random.Random(5))
    out, ex = run(tmp_path, c, r, lineages={"D": ECOLI}, extra=["--lineage-filter", "discordant"])
    assert len(out) == 0 and ex.reason[0] == "lineage_unresolved"


def test_sequence_does_not_keep_an_unresolved_pair_sharing_a_genome(tmp_path):
    """What separates sequence from not_same: not_same would keep this one."""
    c, r = twice_assembled(random.Random(6))
    out, ex = run(tmp_path, c, r, lineages={"D": ECOLI}, extra=["--lineage-filter", "sequence"])
    assert len(out) == 0 and ex.reason[0] == "shares_genome"
    out2, ex2 = run(tmp_path, c, r, lineages={"D": ECOLI},
                    extra=["--lineage-filter", "not_same", "--max-excess", "100"])
    assert len(out2) == 1


def test_a_same_lineage_pair_is_still_dropped_by_lineage(tmp_path):
    c, r = transfer(random.Random(7))
    out, ex = run(tmp_path, c, r, lineages={"R": ECOLI, "D": ECOLI},
                  extra=["--lineage-filter", "sequence"])
    assert len(out) == 0 and ex.reason[0] == "lineage_same"


# ── refusals and edges ──────────────────────────────────────────────────────────────────────

def test_sequence_without_a_catalogue_is_refused(tmp_path):
    states().to_csv(tmp_path / "states.tsv", sep="\t", index=False)
    pd.DataFrame([dict(segment_id="SR", contig="R", bp_left="B1", bp_right="",
                       shared_start=0, shared_end=10)]).to_csv(
        tmp_path / "segments.tsv", sep="\t", index=False)
    pd.DataFrame({"event_id": ["EV1"], "segment_1": ["SR"], "segment_2": ["SR"]}
                 ).to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    with pytest.raises(SystemExit):
        ins.main(["--states", str(tmp_path / "states.tsv"),
                  "--segments", str(tmp_path / "segments.tsv"),
                  "--event-segments", str(tmp_path / "ev.tsv"),
                  "--lineage-filter", "sequence",
                  "--out", str(tmp_path / "o.tsv"), "--excluded", str(tmp_path / "e.tsv")])


def test_a_contig_missing_from_the_catalogue_is_not_judged(tmp_path, capsys):
    """No ratio, so no exclusion: absence of evidence is not evidence of a shared genome."""
    rng = random.Random(8)
    c, r = transfer(rng)
    del c["D"]
    out, ex = run(tmp_path, c, r)
    assert len(out) == 1 and out.excess_ratio[0] == ""
    assert "not in --catalogue" in capsys.readouterr().err


def test_segments_without_region_columns_are_refused(tmp_path):
    rng = random.Random(9)
    c, _ = transfer(rng)
    states().to_csv(tmp_path / "states.tsv", sep="\t", index=False)
    pd.DataFrame([dict(segment_id="SR", contig="R", bp_left="B1", bp_right=""),
                  dict(segment_id="SD", contig="D", bp_left="B2", bp_right="")]
                 ).to_csv(tmp_path / "segments.tsv", sep="\t", index=False)
    pd.DataFrame({"event_id": ["EV1"], "segment_1": ["SR"], "segment_2": ["SD"]}
                 ).to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    (tmp_path / "cat.fa").write_text("".join(f">{n}\n{s}\n" for n, s in c.items()))
    with pytest.raises(SystemExit):
        ins.main(["--states", str(tmp_path / "states.tsv"),
                  "--segments", str(tmp_path / "segments.tsv"),
                  "--event-segments", str(tmp_path / "ev.tsv"),
                  "--catalogue", str(tmp_path / "cat.fa"), "--lineage-filter", "none",
                  "--out", str(tmp_path / "o.tsv"), "--excluded", str(tmp_path / "e.tsv")])
