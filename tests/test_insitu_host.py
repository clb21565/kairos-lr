"""scripts/insitu.py --ambiguous-host resolve: naming the taxon when the contig cannot be named."""
import importlib.util
import os
import sys

import pandas as pd

_p = os.path.join(os.path.dirname(__file__), "..", "scripts", "insitu.py")
_s = importlib.util.spec_from_file_location("insitu", _p)
ins = importlib.util.module_from_spec(_s)
sys.modules["insitu"] = ins
_s.loader.exec_module(ins)

MYX_A = ("d_Bacteria;p_Myxococcota;c_Polyangia;o_Polyangiales;f_Polyangiaceae;"
         "g_Sorangium;s_Sorangium cellulosum")
MYX_B = ("d_Bacteria;p_Myxococcota;c_Myxococcia;o_Myxococcales;f_Myxococcaceae;"
         "g_Myxococcus;s_Myxococcus xanthus")
MYX_C = ("d_Bacteria;p_Myxococcota;c_Polyangia;o_Polyangiales;f_Polyangiaceae;"
         "g_Chondromyces;s_Chondromyces crocatus")
ECOLI = ("d_Bacteria;p_Pseudomonadota;c_Gammaproteobacteria;o_Enterobacterales;"
         "f_Enterobacteriaceae;g_Escherichia;s_Escherichia coli")

# R receives, D gives; R's junction is also carried by the contigs in CLASS_CONTIGS
DIRECTED = [(1, "X", "SD", "present"), (1, "X", "SR", "absent"),
            (2, "X", "SD", "present"), (2, "X", "SR", "present")]


def states(rows):
    out = []
    for t, f, seg, state in rows:
        out.append({"group": "G", "timepoint": str(t), "compartment": f, "segment_id": seg,
                    "state": state, "n": 5 if state == "present" else 0, "n_span": 0, "lam": 10,
                    "p_miss": 0, "empty": float("nan"), "flank_depth": 10,
                    "carrier_frac_depth": 0.5, "carrier_frac_empty": "", "n_breakpoints": 2})
    return pd.DataFrame(out)


def run(tmp_path, lineages, class_contigs, mode="resolve", min_rank="p", status="shared"):
    """One event R<-D, with R's junction shared by class_contigs."""
    states(DIRECTED).to_csv(tmp_path / "states.tsv", sep="\t", index=False)
    pd.DataFrame({"segment_id": ["SR", "SD"], "contig": ["R", "D"],
                  "bp_left": ["B1", "B2"], "bp_right": ["", ""]}
                 ).to_csv(tmp_path / "segments.tsv", sep="\t", index=False)
    pd.DataFrame({"event_id": ["EV1"], "segment_1": ["SR"], "segment_2": ["SD"]}
                 ).to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    (tmp_path / "tax.tsv").write_text("".join(
        f"{c}\t1\tspecies\tx\t{lin}\n" for c, lin in lineages.items()))
    pd.DataFrame([dict(bp_id="B1", junction_class="J1", status=status, n_loci=len(class_contigs),
                       n_contigs=len(class_contigs), n_bps=1),
                  dict(bp_id="B2", junction_class="J2", status="unique", n_loci=1,
                       n_contigs=1, n_bps=1)]).to_csv(tmp_path / "jc.tsv", sep="\t", index=False)
    pd.DataFrame([dict(junction_class="J1", contig=c, pos=10, strand="+", bp_ids="B1")
                  for c in class_contigs]).to_csv(tmp_path / "jl.tsv", sep="\t", index=False)
    ins.main(["--states", str(tmp_path / "states.tsv"), "--segments", str(tmp_path / "segments.tsv"),
              "--event-segments", str(tmp_path / "ev.tsv"), "--lineage-filter", "none",
              "--contig-taxonomy", str(tmp_path / "tax.tsv"),
              "--junction-classes", str(tmp_path / "jc.tsv"),
              "--junction-loci", str(tmp_path / "jl.tsv"),
              "--ambiguous-host", mode, "--host-min-rank", min_rank,
              "--out", str(tmp_path / "out.tsv"), "--excluded", str(tmp_path / "ex.tsv")])
    return (pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str, keep_default_na=False),
            pd.read_csv(tmp_path / "ex.tsv", sep="\t", dtype=str, keep_default_na=False))


def test_consensus_lineage_takes_the_agreed_prefix():
    p = [["Bacteria", "Myxococcota", "Polyangia", "", "", "", ""],
         ["Bacteria", "Myxococcota", "Myxococcia", "", "", "", ""]]
    assert ins.consensus_lineage(p) == ["Bacteria", "Myxococcota", "", "", "", "", ""]


def test_consensus_lineage_stops_where_one_lineage_stops():
    p = [["Bacteria", "Myxococcota", "Polyangia", "", "", "", ""],
         ["Bacteria", "Myxococcota", "", "", "", "", ""]]
    assert ins.consensus_lineage(p)[2] == ""


def test_lineage_depth_counts_only_the_unbroken_run():
    assert ins.lineage_depth(["Bacteria", "Myxococcota", "", "Polyangiales", "", "", ""]) == 2
    assert ins.lineage_depth([""] * 7) == 0


def test_ambiguous_recipient_is_kept_and_named_at_phylum(tmp_path):
    """Three candidate hosts, no way to choose between them, all Myxococcota."""
    out, ex = run(tmp_path, {"R": MYX_A, "R2": MYX_B, "D": ECOLI}, ["R", "R2"])
    assert len(out) == 1 and len(ex) == 0
    e = out.iloc[0]
    assert e.recipient_host_rank == "p" and e.recipient_host_taxon == "Myxococcota"
    assert e.recipient_host_candidates == "2" and e.recipient_host_assigned == "2"
    assert e.recipient_host_relation == "discordant"      # vs the donor's Pseudomonadota


def test_candidates_spanning_two_phyla_are_still_excluded(tmp_path):
    """Agreeing only that the host is a bacterium is not placing the transfer."""
    out, ex = run(tmp_path, {"R": MYX_A, "R2": ECOLI, "D": ECOLI}, ["R", "R2"])
    assert len(out) == 0
    assert list(ex["reason"]) == ["ambiguous_host"]


def test_deeper_agreement_is_reported(tmp_path):
    """Same family, different genus: resolvable further than phylum."""
    out, _ = run(tmp_path, {"R": MYX_A, "R2": MYX_C, "D": ECOLI}, ["R", "R2"])
    assert out.iloc[0].recipient_host_rank == "f"
    assert out.iloc[0].recipient_host_taxon == "Polyangiaceae"


def test_host_min_rank_tightens_the_bar(tmp_path):
    """The same event, kept at phylum, dropped when a genus is demanded."""
    assert len(run(tmp_path, {"R": MYX_A, "R2": MYX_B, "D": ECOLI}, ["R", "R2"],
                   min_rank="p")[0]) == 1
    out, ex = run(tmp_path, {"R": MYX_A, "R2": MYX_B, "D": ECOLI}, ["R", "R2"], min_rank="g")
    assert len(out) == 0 and list(ex["reason"]) == ["ambiguous_host"]


def test_exclude_mode_still_drops_everything_ambiguous(tmp_path):
    out, ex = run(tmp_path, {"R": MYX_A, "R2": MYX_B, "D": ECOLI}, ["R", "R2"], mode="exclude")
    assert len(out) == 0 and list(ex["reason"]) == ["ambiguous_host"]


def test_unshared_junction_is_untouched_and_named_from_its_own_contig(tmp_path):
    """Nothing ambiguous here: the event was never at risk, and the host is the contig."""
    out, ex = run(tmp_path, {"R": MYX_A, "D": ECOLI}, ["R"])
    assert len(out) == 1 and len(ex) == 0
    assert out.iloc[0].recipient_host_rank == "s"
    assert out.iloc[0].recipient_host_candidates == "1"


def test_repeat_junction_needs_consensus_too(tmp_path):
    """A repeat is ambiguous even when every named candidate agrees: it is incompletely known."""
    out, _ = run(tmp_path, {"R": MYX_A, "R2": MYX_B, "D": ECOLI}, ["R", "R2"], status="repeat")
    assert len(out) == 1 and out.iloc[0].recipient_host_taxon == "Myxococcota"
    out, ex = run(tmp_path, {"R": MYX_A, "R2": ECOLI, "D": ECOLI}, ["R", "R2"], status="repeat")
    assert len(out) == 0 and list(ex["reason"]) == ["ambiguous_host"]


def test_unclassified_candidates_do_not_fake_agreement(tmp_path):
    """An unclassified candidate is counted, not assumed to agree."""
    out, _ = run(tmp_path, {"R": MYX_A, "R2": MYX_B, "D": ECOLI}, ["R", "R2", "ghost"])
    e = out.iloc[0]
    assert e.recipient_host_candidates == "3" and e.recipient_host_assigned == "2"
