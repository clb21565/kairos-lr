"""tools/insitu_summary.py: runs on a taxonomy run's columns and on the bare ones."""

import os
import sys

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "tools"))
import insitu_summary as isum  # noqa: E402


def test_summary_with_lineages_and_states(tmp_path, capsys):
    d = tmp_path / "call"
    d.mkdir()
    (d / "insitu_events.tsv").write_text(
        "group\ttimepoint\tevent_id\tdirection\ttier\trecipient_contig\tdonor_contig\trecipient_segment\t"
        "recipient_lineage\tdonor_lineage\tlineage_relation\tdiscordant_rank\trecipient_junction_contigs\t"
        "recipient_host_rank\trecipient_host_taxon\n"
        "AW\tAS\tEV1\tdirected\tA\tc1\tc2\tSG1\td__B;p__Myxo;c__x\td__B;p__Pseudo\tdiscordant\tp\t0\tp\tp__Myxo\n"
        "AW\tAS\tEV2\tdirected\tB\tc3\tc4\tSG2\t\td__B;p__Pseudo\tunresolved\t\t2\t\t\n")
    (d / "insitu_excluded.tsv").write_text("event_id\ttier\treason\nEV9\tA\tambiguous_host\n")
    (d / "segments.tsv").write_text("segment_id\tcontig\tbp_left\tbp_right\tempty_site\n"
                                    "SG1\tc1\tBP1\t\t\nSG2\tc3\tBP2\tBP3\t\n")
    (d / "states.tsv").write_text("group\ttimepoint\tcompartment\tsamples\tsegment_id\tstate\n"
                                  "AW\tINF\tINF\tAAI9\tSG1\tabsent\nAW\tINF\tINF\tAAI9\tSG2\tundetermined\n"
                                  "AW\tAS\tAS\tAAAS11\tSG1\tpresent\nAW\tAS\tAS\tAAAS11\tSG2\tpresent\n")
    jc = tmp_path / "jc.tsv"
    jc.write_text("bp_id\tjunction_class\tstatus\nBP1\tJ1\tunique\nBP2\tJ2\tunique\nBP3\tJ3\tshared\n")
    isum.main(["--call-dir", str(d), "--states", "--junction-classes", str(jc), "--chunk", "1"])
    out = capsys.readouterr().out
    assert "2 rows, 2 distinct events" in out
    assert "p__Myxo  p__Pseudo" in out and "unclassified  p__Pseudo" in out
    assert "shared (other contigs carry it)  B" in out
    assert "ambiguous_host" in out
    assert "unique" in out and "shared" in out        # states split by junction status
