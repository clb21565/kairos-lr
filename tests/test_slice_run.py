"""tools/slice_run.py: the closed breakpoint set, the cut, and counts identical to the full run's."""

import json
import os
import subprocess
import sys

import pandas as pd
import pysam
import pytest

HERE = os.path.dirname(__file__)
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "tools"))
sys.path.insert(0, HERE)
import slice_run as sr  # noqa: E402
from test_tie_audit import rand, write_bam  # noqa: E402

EV_COLS = ["event_id", "contig_1", "bp_left_1", "bp_right_1", "empty_site_1",
           "contig_2", "bp_left_2", "bp_right_2", "empty_site_2"]


def test_close_takes_whole_events_and_all_class_loci():
    events = pd.DataFrame([["EV1", "Q", "BP1", "", "", "D", "BP2", "", ""],
                           ["EV2", "U", "BP3", "BP4", "ES1", "W", "BP5", "", ""]], columns=EV_COLS)
    classes = pd.DataFrame({"bp_id": ["BP1", "BP2", "BP3", "BP4", "BP5"],
                            "junction_class": ["JC1", "JC1", "JC2", "JC3", "JC4"],
                            "status": ["shared", "shared", "unique", "shared", "unique"]})
    loci = pd.DataFrame({"junction_class": ["JC1", "JC1", "JC3", "JC3", "JC3"],
                         "contig": ["Q", "D", "U", "X", "Y"], "pos": [1, 2, 3, 4, 5]})
    ev, bps, es, cls, lo = sr.close({"BP3"}, events, classes, loci)
    assert list(ev["event_id"]) == ["EV2"]
    assert bps == {"BP3", "BP4", "BP5"} and es == {"ES1"}
    assert cls == {"JC2", "JC3", "JC4"}
    assert sorted(lo["contig"]) == ["U", "X", "Y"]       # every locus of BP4's class, off-event too


def test_choose_adds_random_by_status():
    classes = pd.DataFrame({"bp_id": [f"BP{i}" for i in range(10)],
                            "status": ["unique"] * 5 + ["shared"] * 3 + ["repeat"] * 2})
    got = sr.choose(classes, {"BP0"}, 2, 3, seed=1)
    st = classes.set_index("bp_id")["status"]
    assert "BP0" in got and len(got) == 6
    assert sum(st[b] == "unique" for b in got - {"BP0"}) == 2


def count(run, sample, feat, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    subprocess.run([sys.executable, os.path.join(REPO, "scripts", "count_features.py"),
                    "--bam", os.path.join(run, "results", "assess", sample, f"{sample}.bam"),
                    "--sample", sample, "--read-type", "ont",
                    "--breakpoints", os.path.join(feat, "breakpoints.tsv"), "--flanks", os.path.join(feat, "flanks.bed"),
                    "--empty-sites", os.path.join(feat, "empty_sites.tsv"), "--contigs", os.path.join(feat, "contigs.bed"),
                    "--overhang", "100", "--min-mapq", "20", "--junction-min-mapq", "1", "--max-insert", "1000",
                    "--empty-tolerance", "50", "--window-half", "75", "--window-min-aligned", "100",
                    "--junction-loci", os.path.join(feat, "junction_loci.tsv"),
                    "--out-classes", os.path.join(out_dir, f"{sample}.junction_class_counts.tsv"),
                    "--out-breakpoints", os.path.join(out_dir, f"{sample}.breakpoint_counts.tsv"),
                    "--out-empty-sites", os.path.join(out_dir, f"{sample}.empty_site_counts.tsv"),
                    "--out-contigs", os.path.join(out_dir, f"{sample}.contig_counts.tsv")], check=True)


@pytest.fixture
def run(tmp_path):
    """A finished toy run. Q and D carry one junction (class JC1, identical over +-1500 bp);
    U is a second event of its own. Reads come from all three."""
    host, elem = rand(5000, 1), rand(5000, 2)
    q = host + elem                                               # junction at 5000
    d = rand(2000, 3) + host[-1500:] + elem[:1500] + rand(2000, 4)  # the same junction at 3500
    u = rand(8000, 5)
    det = tmp_path / "results" / "detect"
    feat = det / "cat.features"
    feat.mkdir(parents=True)
    fa = det / "cat.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in (("Q", q), ("D", d), ("U", u))))
    pysam.faidx(str(fa))
    pd.DataFrame([["BP1", "Q", 5000, "L", 4925, 5075, 1000], ["BP2", "D", 3500, "L", 3425, 3575, 1000],
                  ["BP3", "U", 3000, "L", 2925, 3075, 1000], ["BP4", "U", 5000, "R", 4925, 5075, 1000]],
                 columns=["bp_id", "contig", "pos", "side", "window_start", "window_end", "flank_bp"]
                 ).to_csv(feat / "breakpoints.tsv", sep="\t", index=False)
    (feat / "flanks.bed").write_text("Q\t4000\t5000\tBP1\nD\t2500\t3500\tBP2\nU\t2000\t3000\tBP3\nU\t5000\t6000\tBP4\n")
    (feat / "contigs.bed").write_text("Q\t0\t5000\nD\t0\t3500\nU\t0\t3000\nU\t5000\t8000\n")
    pd.DataFrame(columns=["es_id", "contig", "shared_start", "shared_end", "left_start", "right_end",
                          "junction_pos"]).to_csv(feat / "empty_sites.tsv", sep="\t", index=False)
    pd.DataFrame([["EV1", "Q", "BP1", "", "", "D", "BP2", "", ""],
                  ["EV2", "U", "BP3", "BP4", "", "U", "BP3", "BP4", ""]], columns=EV_COLS
                 ).to_csv(feat / "events.tsv", sep="\t", index=False)
    pd.DataFrame([["BP1", "JC1", "shared", 2, 2, 2], ["BP2", "JC1", "shared", 2, 2, 2],
                  ["BP3", "JC2", "unique", 1, 1, 1], ["BP4", "JC3", "unique", 1, 1, 1]],
                 columns=["bp_id", "junction_class", "status", "n_loci", "n_contigs", "n_bps"]
                 ).to_csv(feat / "junction_classes.tsv", sep="\t", index=False)
    pd.DataFrame([["JC1", "Q", 5000, "+", "BP1"], ["JC1", "D", 3500, "+", "BP2"]],
                 columns=["junction_class", "contig", "pos", "strand", "bp_ids"]
                 ).to_csv(feat / "junction_loci.tsv", sep="\t", index=False)

    reads = []
    for i, st in enumerate(range(3000, 6000, 150)):               # across Q's junction, some tie with D
        reads.append((f"q{i}", q[st:st + 1200 + (i % 5) * 300]))
    for i, st in enumerate(range(0, 6500, 250)):
        reads.append((f"u{i}", u[st:st + 1500]))
    for i, st in enumerate(range(0, 4500, 300)):
        reads.append((f"d{i}", d[st:st + 1500]))
    bam = write_bam(tmp_path, fa, reads)
    sdir = tmp_path / "results" / "assess" / "S1"
    sdir.mkdir(parents=True)
    os.rename(bam, sdir / "S1.bam")
    os.rename(bam + ".bai", sdir / "S1.bam.bai")
    (tmp_path / "samples.tsv").write_text("sample\treads\tread_type\ttimepoint\tgroup\tcompartment\n"
                                          "S1\tx.fq.gz\tont\t1\tG\tINF\n")
    count(str(tmp_path), "S1", str(feat), str(sdir))
    return tmp_path


def test_slice_reproduces_the_full_counts(run, tmp_path_factory, capsys):
    out = tmp_path_factory.mktemp("slice")
    sr.main(["make", "--run-dir", str(run), "--catalogue-name", "cat", "--samples", str(run / "samples.tsv"),
             "--bps", str(write_ids(out, ["BP1"])), "--pad", "500", "--out", str(out)])
    m = json.load(open(out / "slice.json"))
    assert m["events"] == 1 and m["breakpoints"] == 2 and m["loci"] == 2
    feat = out / "results" / "detect" / "cat.features"
    assert set(pd.read_csv(feat / "breakpoints.tsv", sep="\t")["bp_id"]) == {"BP1", "BP2"}
    assert set(pd.read_csv(out / "regions.bed", sep="\t", header=None)[0]) == {"Q", "D"}
    assert pysam.FastaFile(str(out / "results" / "detect" / "cat.fa")).references == ["Q", "D"]
    n_full = sum(1 for _ in pysam.AlignmentFile(str(run / "results" / "assess" / "S1" / "S1.bam")))
    n_slice = sum(1 for _ in pysam.AlignmentFile(str(out / "results" / "assess" / "S1" / "S1.bam")))
    assert 0 < n_slice < n_full                                    # U's reads are gone

    sr.main(["count", "--slice", str(out)])
    capsys.readouterr()
    sr.main(["verify", "--slice", str(out)])
    got = capsys.readouterr().out
    assert "breakpoint: 2 rows compared, 0 not in the full run, 0 differ: identical" in got
    assert "junction_class: 1 rows compared" in got and "DIFFERS" not in got

    # a slice that disagrees with the full run is refused
    p = out / "results" / "assess" / "S1" / "S1.breakpoint_counts.tsv"
    b = pd.read_csv(p, sep="\t")
    b.loc[0, "span"] += 1
    b.to_csv(p, sep="\t", index=False)
    with pytest.raises(SystemExit):
        sr.main(["verify", "--slice", str(out)])


def write_ids(d, ids):
    p = d / "seeds.txt"
    p.write_text("\n".join(ids) + "\n")
    return p


def test_events_seed_their_breakpoints(run, tmp_path_factory):
    out = tmp_path_factory.mktemp("slice_ev")
    ev = out / "insitu_events.tsv"
    ev.write_text("group\ttimepoint\tevent_id\nG\t2\tEV1\n")
    sr.main(["make", "--run-dir", str(run), "--catalogue-name", "cat", "--samples", str(run / "samples.tsv"),
             "--events", str(ev), "--pad", "500", "--out", str(out)])
    m = json.load(open(out / "slice.json"))
    assert m["seed_events"] == 1 and m["events"] == 1 and m["breakpoints"] == 2


def write_calls(d, seg_ids, state_b="absent", window=("1.0", "0.5")):
    """A full run's or a slice's call tables: two segments under the given IDs."""
    d.mkdir(parents=True, exist_ok=True)
    s1, s2 = seg_ids
    (d / "segments.tsv").write_text(
        "segment_id\tcontig\tbp_left\tbp_right\tempty_site\tshared_start\tshared_end\tevents\n"
        f"{s1}\tQ\tBP1\t\t\t1\t100\tEV1\n{s2}\tD\tBP2\t\tES1\t1\t100\tEV1\n")
    (d / "states.tsv").write_text(
        "group\ttimepoint\tcompartment\tsamples\tsegment_id\tstate\tn\tcontig_window_prop\tcontig_window_pass\n"
        f"G\t1\tX\tS1\t{s1}\tpresent\t9\t{window[0]}\tTrue\n"
        f"G\t1\tX\tS1\t{s2}\t{state_b}\t0\t{window[1]}\tFalse\n")
    (d / "event_segments.tsv").write_text(f"event_id\tsegment_1\tsegment_2\trefined\nEV1\t{s1}\t{s2}\tTrue\n")
    (d / "insitu_events.tsv").write_text(
        f"group\ttimepoint\tevent_id\trecipient_segment\tdonor_segment\nG\t2\tEV1\t{s2}\t{s1}\n")
    (d / "insitu_excluded.tsv").write_text("group\ttimepoint\tevent_id\trecipient_segment\tdonor_segment\n")


def test_verify_calls_matches_renumbered_segments(tmp_path, capsys):
    full, sl = tmp_path / "full", tmp_path / "slice"
    write_calls(full / "results" / "call", ("SG0000007", "SG0000003"))
    # the slice numbers its segments afresh, and its contig_window_prop sees fewer breakpoints
    write_calls(sl / "results" / "call", ("SG0000001", "SG0000002"), window=("1.0", "1.0"))
    (sl / "slice.json").write_text(json.dumps({"run_dir": str(full)}))
    sr.main(["verify-calls", "--slice", str(sl)])
    got = capsys.readouterr().out
    assert "DIFFERS" not in got and "insitu_events: 1 rows in the slice" in got
    assert "1 rows differ there only, expected" in got

    write_calls(sl / "results" / "call", ("SG0000001", "SG0000002"), state_b="undetermined")
    with pytest.raises(SystemExit):
        sr.main(["verify-calls", "--slice", str(sl)])
    assert "states:" in capsys.readouterr().out


def test_verify_calls_refuses_slice_dependent_config(tmp_path):
    full, sl = tmp_path / "full", tmp_path / "slice"
    write_calls(full / "results" / "call", ("SG1", "SG2"))
    write_calls(sl / "results" / "call", ("SG1", "SG2"))
    (sl / "slice.json").write_text(json.dumps({"run_dir": str(full)}))
    cfg = tmp_path / "c.yaml"
    cfg.write_text("call:\n  seen: window\n")
    with pytest.raises(SystemExit, match="cannot be verified"):
        sr.main(["verify-calls", "--slice", str(sl), "--configfile", str(cfg)])
