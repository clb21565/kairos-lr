"""tools/region_genes.py: PROKKA's genes read against the segment, in both coordinate systems."""

import csv
import os
import sys

import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "tools"))
sys.path.insert(0, HERE)
import region_genes as rg  # noqa: E402
import event_regions as er  # noqa: E402
from test_event_regions import write_run  # noqa: E402

# the fixture's event EV1: segment cR:6000-9000 and cD:6000-9000, flank 5000 -> region starts 1000
GFF = """##gff-version 3
EV1.recipient\tProdigal\tCDS\t4200\t4900\t.\t+\t0\tID=X_1;locus_tag=X_00001;product=hypothetical protein
EV1.recipient\tProdigal\tCDS\t4800\t5600\t.\t-\t0\tID=X_2;locus_tag=X_00002;gene=tnpA;product=IS6 family transposase
EV1.recipient\tProdigal\tCDS\t6200\t7000\t.\t+\t0\tID=X_3;locus_tag=X_00003;gene=mphA;product=macrolide 2'-phosphotransferase
EV1.recipient\tProdigal\tCDS\t7900\t8400\t.\t+\t0\tID=X_4;locus_tag=X_00004;gene=parA;product=plasmid partition protein ParA
EV1.recipient\tProdigal\tCDS\t9600\t9900\t.\t-\t0\tID=X_5;locus_tag=X_00005;product=sensor histidine kinase
EV1.donor\tProdigal\tCDS\t6200\t7000\t.\t+\t0\tID=X_6;locus_tag=X_00006;gene=mphA;product=macrolide 2'-phosphotransferase
cR\tProdigal\tCDS\t10\t99\t.\t+\t0\tID=X_7;locus_tag=X_00007;product=hypothetical protein
##FASTA
>EV1.recipient
ACGTCDSnotafeature
"""


def build(tmp_path, gff_text=GFF):
    d, _seqs, _fa = write_run(tmp_path)
    out = tmp_path / "regions"
    er.main(["--call-dir", str(d / "results" / "call"),
             "--features", str(d / "results" / "detect" / "cat.features"),
             "--events", "EV1", "--out", str(out)])
    gff = tmp_path / "prokka.gff"
    gff.write_text(gff_text)
    return out, gff


def run(out, gff, *extra):
    rg.main(["--regions", str(out), "--gff", str(gff), *extra])
    with open(out / "genes.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return rows, (out / "genes.html").read_text()


def test_genes_land_in_both_coordinate_systems(tmp_path):
    rows, _ = run(*build(tmp_path))
    g = {r["locus_tag"]: r for r in rows}
    # the region starts at 6000 - 5000 = 1000 on cR; GFF 1-based 6200 -> local 6199 -> contig 7199
    assert g["X_00003"]["region"] == "EV1.recipient"
    assert (int(g["X_00003"]["start_local"]), int(g["X_00003"]["end_local"])) == (6199, 7000)
    assert (int(g["X_00003"]["start_contig"]), int(g["X_00003"]["end_contig"])) == (7199, 8000)
    assert g["X_00003"]["contig"] == "cR"


def test_place_is_read_against_the_segment(tmp_path):
    rows, _ = run(*build(tmp_path))
    place = {r["locus_tag"]: r["place"] for r in rows}
    # segment is local 5000-8000 (contig 6000-9000)
    assert place["X_00001"] == "flank_left"     # local 4199-4900, ends before the left breakpoint
    assert place["X_00002"] == "crossing"      # local 4799-5600, straddles the left breakpoint
    assert place["X_00003"] == "segment"
    assert place["X_00004"] == "crossing"       # local 7899-8400, runs past the right breakpoint
    assert place["X_00005"] == "flank_right"


def test_classes_come_from_the_product_words(tmp_path):
    rows, _ = run(*build(tmp_path))
    kind = {r["locus_tag"]: r["class"] for r in rows}
    assert kind["X_00001"] == "hypothetical"
    assert kind["X_00002"] == "mobility"
    assert kind["X_00003"] == "resistance"
    assert kind["X_00004"] == "mobility"
    assert kind["X_00005"] == "other"


def test_sequences_that_are_not_regions_are_skipped_not_drawn(tmp_path):
    rows, page = run(*build(tmp_path))
    assert "X_00007" not in {r["locus_tag"] for r in rows}   # the cR row is catalogue, not a region
    assert "notafeature" not in page                          # the ##FASTA block is not parsed


def test_both_roles_are_drawn_for_the_event(tmp_path):
    rows, page = run(*build(tmp_path))
    assert {r["role"] for r in rows} == {"recipient", "donor"}
    assert "EV1" in page and "recipient" in page and "donor" in page


def test_a_catalogue_annotation_is_refused(tmp_path):
    out, _ = build(tmp_path)
    bad = out / "bad.gff"
    bad.write_text("##gff-version 3\ncR\tProdigal\tCDS\t10\t99\t.\t+\t0\tID=Y_1;locus_tag=Y_1\n")
    with pytest.raises(SystemExit) as e:
        rg.main(["--regions", str(out), "--gff", str(bad)])
    assert "regions.fa" in str(e.value)


def test_events_and_max_select(tmp_path):
    out, gff = build(tmp_path)
    rows, page = run(out, gff, "--events", "EV1")
    assert rows
    with pytest.raises(SystemExit):
        rg.main(["--regions", str(out), "--gff", str(gff), "--events", "EV404"])
