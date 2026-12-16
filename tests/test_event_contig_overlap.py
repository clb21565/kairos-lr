"""tools/event_contig_overlap.py: does an event's pair share an element, or a genome?"""
import importlib.util
import os
import random
import sys

import pandas as pd
import pytest

_p = os.path.join(os.path.dirname(__file__), "..", "tools", "event_contig_overlap.py")
_s = importlib.util.spec_from_file_location("event_contig_overlap", _p)
eo = importlib.util.module_from_spec(_s)
sys.modules["event_contig_overlap"] = eo
_s.loader.exec_module(eo)


def seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def write(tmp_path, contigs, events):
    fa = tmp_path / "cat.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in contigs.items()))
    ev = tmp_path / "ev.tsv"
    pd.DataFrame(events).to_csv(ev, sep="\t", index=False)
    return str(fa), str(ev)


def run(tmp_path, contigs, events, extra=()):
    fa, ev = write(tmp_path, contigs, events)
    out = tmp_path / "out.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--out", str(out), *extra])
    return pd.read_csv(out, sep="\t")


def test_a_transfer_shares_the_element_and_little_else(tmp_path):
    """Two unrelated genomes, one shared 2 kb element: the fraction is the element's share."""
    rng = random.Random(0)
    element = seq(2000, rng)
    contigs = {"recipient": seq(9000, rng) + element + seq(9000, rng),
               "donor": seq(4000, rng) + element + seq(4000, rng)}
    d = run(tmp_path, contigs, [{"event_id": "EV1", "recipient_contig": "recipient",
                                 "donor_contig": "donor"}])
    assert len(d) == 1
    assert 0.15 < d.shared_frac_smaller[0] < 0.30     # 2000 of ~10000 on the smaller contig
    assert not d.share_genome[0]


def test_one_organism_assembled_twice_shares_a_genome(tmp_path):
    """The case the lineage filter catches only when both contigs are classified."""
    rng = random.Random(1)
    g = seq(20000, rng)
    contigs = {"recipient": g[:16000], "donor": g[3000:]}
    d = run(tmp_path, contigs, [{"event_id": "EV1", "recipient_contig": "recipient",
                                 "donor_contig": "donor"}])
    assert d.shared_frac_smaller[0] > 0.75
    assert d.share_genome[0]


def test_the_threshold_is_what_separates_them(tmp_path):
    rng = random.Random(2)
    element = seq(6000, rng)
    contigs = {"recipient": seq(4000, rng) + element, "donor": seq(4000, rng) + element}
    low = run(tmp_path, contigs, [{"recipient_contig": "recipient", "donor_contig": "donor"}],
              extra=["--threshold", "0.9"])
    high = run(tmp_path, contigs, [{"recipient_contig": "recipient", "donor_contig": "donor"}],
               extra=["--threshold", "0.3"])
    assert not low.share_genome[0] and high.share_genome[0]


def test_both_directions_are_reported_because_the_contigs_differ_in_length(tmp_path):
    rng = random.Random(3)
    element = seq(3000, rng)
    contigs = {"recipient": seq(27000, rng) + element, "donor": seq(1000, rng) + element}
    d = run(tmp_path, contigs, [{"recipient_contig": "recipient", "donor_contig": "donor"}])
    assert d.shared_frac_donor[0] > d.shared_frac_recipient[0]
    assert d.shared_frac_smaller[0] == d.shared_frac_donor[0]


def test_rows_are_ordered_worst_first(tmp_path):
    rng = random.Random(4)
    g, element = seq(20000, rng), seq(2000, rng)
    contigs = {"a": g[:16000], "b": g[3000:],
               "c": seq(9000, rng) + element, "d": seq(9000, rng) + element}
    d = run(tmp_path, contigs, [{"recipient_contig": "c", "donor_contig": "d"},
                                {"recipient_contig": "a", "donor_contig": "b"}])
    assert list(d.recipient_contig) == ["a", "c"]


def test_a_contig_missing_from_the_catalogue_drops_its_event_with_a_warning(tmp_path, capsys):
    rng = random.Random(5)
    element = seq(2000, rng)
    contigs = {"recipient": seq(9000, rng) + element, "donor": seq(9000, rng) + element}
    fa, ev = write(tmp_path, contigs,
                   [{"recipient_contig": "recipient", "donor_contig": "donor"},
                    {"recipient_contig": "recipient", "donor_contig": "gone"}])
    out = tmp_path / "out.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--out", str(out)])
    assert len(pd.read_csv(out, sep="\t")) == 1
    assert "not in the catalogue" in capsys.readouterr().err


def test_the_wrong_catalogue_is_refused(tmp_path):
    rng = random.Random(6)
    fa, ev = write(tmp_path, {"other": seq(5000, rng)},
                   [{"recipient_contig": "recipient", "donor_contig": "donor"}])
    with pytest.raises(SystemExit):
        eo.main(["--events", ev, "--catalogue", fa])


def test_a_file_without_the_contig_columns_is_refused(tmp_path):
    rng = random.Random(7)
    fa, ev = write(tmp_path, {"a": seq(5000, rng)}, [{"foo": "1"}])
    with pytest.raises(SystemExit):
        eo.main(["--events", ev, "--catalogue", fa])


def test_an_empty_event_list_is_refused(tmp_path):
    rng = random.Random(8)
    fa, ev = write(tmp_path, {"a": seq(5000, rng)},
                   [{"recipient_contig": None, "donor_contig": None}])
    with pytest.raises(SystemExit):
        eo.main(["--events", ev, "--catalogue", fa])


def test_column_names_can_be_given(tmp_path):
    rng = random.Random(9)
    element = seq(2000, rng)
    contigs = {"x": seq(9000, rng) + element, "y": seq(9000, rng) + element}
    fa, ev = write(tmp_path, contigs, [{"contig1": "x", "contig2": "y"}])
    out = tmp_path / "out.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--out", str(out),
             "--recipient-col", "contig1", "--donor-col", "contig2"])
    assert len(pd.read_csv(out, sep="\t")) == 1


# ── against the event's own region, not the whole contig ────────────────────────────────────

def segments(tmp_path, rows):
    p = tmp_path / "seg.tsv"
    pd.DataFrame(rows).to_csv(p, sep="\t", index=False)
    return str(p)


def test_a_short_contig_pair_is_not_condemned_by_its_length(tmp_path, capsys):
    """2 kb shared on a 6 kb contig is a third of it -- and exactly the region, so it is fine."""
    rng = random.Random(10)
    element = seq(2000, rng)
    contigs = {"recipient": seq(4000, rng) + element, "donor": seq(4000, rng) + element}
    fa, ev = write(tmp_path, contigs, [{"event_id": "EV1", "recipient_contig": "recipient",
                                        "donor_contig": "donor", "recipient_segment": "SG1",
                                        "donor_segment": "SG2"}])
    seg = segments(tmp_path, [{"segment_id": "SG1", "shared_start": 4000, "shared_end": 6000},
                              {"segment_id": "SG2", "shared_start": 4000, "shared_end": 6000}])
    out = tmp_path / "o.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--segments", seg, "--out", str(out)])
    d = pd.read_csv(out, sep="\t")
    assert d.shared_frac_smaller[0] > 0.3          # a third of the contig: the old rule worries
    assert 0.9 < d.excess_ratio[0] < 1.2           # but it is exactly the region
    assert not d.share_genome[0]
    assert "over the pair's own regions" in capsys.readouterr().err


def test_sharing_far_more_than_the_region_is_caught(tmp_path):
    rng = random.Random(11)
    g = seq(20000, rng)
    contigs = {"recipient": g[:16000], "donor": g[3000:]}
    fa, ev = write(tmp_path, contigs, [{"recipient_contig": "recipient", "donor_contig": "donor",
                                        "recipient_segment": "SG1", "donor_segment": "SG2"}])
    seg = segments(tmp_path, [{"segment_id": "SG1", "shared_start": 0, "shared_end": 2000},
                              {"segment_id": "SG2", "shared_start": 0, "shared_end": 2000}])
    out = tmp_path / "o.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--segments", seg, "--out", str(out)])
    d = pd.read_csv(out, sep="\t")
    assert d.excess_ratio[0] > 5                   # 13 kb shared where the region is 2 kb
    assert d.share_genome[0]


def test_the_region_joins_to_the_right_event(tmp_path):
    """Events are dropped when a contig is missing, so output rows are not event rows."""
    rng = random.Random(12)
    el = seq(2000, rng)
    contigs = {"a": seq(9000, rng) + el, "b": seq(9000, rng) + el}
    fa, ev = write(tmp_path, contigs,
                   [{"recipient_contig": "a", "donor_contig": "gone",
                     "recipient_segment": "SG9", "donor_segment": "SG9"},
                    {"recipient_contig": "a", "donor_contig": "b",
                     "recipient_segment": "SG1", "donor_segment": "SG1"}])
    seg = segments(tmp_path, [{"segment_id": "SG9", "shared_start": 0, "shared_end": 50},
                              {"segment_id": "SG1", "shared_start": 9000, "shared_end": 11000}])
    out = tmp_path / "o.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--segments", seg, "--out", str(out)])
    d = pd.read_csv(out, sep="\t")
    assert len(d) == 1 and d.region_bp[0] == 2000   # SG1's, not the dropped event's SG9
    assert 0.9 < d.excess_ratio[0] < 1.2


def test_a_segments_file_without_the_columns_is_refused(tmp_path):
    rng = random.Random(13)
    el = seq(2000, rng)
    contigs = {"a": seq(9000, rng) + el, "b": seq(9000, rng) + el}
    fa, ev = write(tmp_path, contigs, [{"recipient_contig": "a", "donor_contig": "b",
                                        "recipient_segment": "SG1", "donor_segment": "SG1"}])
    seg = segments(tmp_path, [{"segment_id": "SG1", "foo": 1}])
    with pytest.raises(SystemExit):
        eo.main(["--events", ev, "--catalogue", fa, "--segments", seg])


def test_events_without_a_segment_column_are_refused_when_sizing(tmp_path):
    rng = random.Random(14)
    el = seq(2000, rng)
    contigs = {"a": seq(9000, rng) + el, "b": seq(9000, rng) + el}
    fa, ev = write(tmp_path, contigs, [{"recipient_contig": "a", "donor_contig": "b"}])
    seg = segments(tmp_path, [{"segment_id": "SG1", "shared_start": 0, "shared_end": 10}])
    with pytest.raises(SystemExit):
        eo.main(["--events", ev, "--catalogue", fa, "--segments", seg])


def test_two_events_on_one_contig_pair_share_the_budget(tmp_path, capsys):
    """Charging all the shared sequence to each region in turn condemns both. Sum them."""
    rng = random.Random(15)
    e1, e2 = seq(2000, rng), seq(2000, rng)
    contigs = {"a": seq(5000, rng) + e1 + seq(500, rng) + e2,
               "b": seq(5000, rng) + e1 + seq(500, rng) + e2}
    fa, ev = write(tmp_path, contigs,
                   [{"event_id": "EV1", "recipient_contig": "a", "donor_contig": "b",
                     "recipient_segment": "SG1", "donor_segment": "SG1"},
                    {"event_id": "EV2", "recipient_contig": "b", "donor_contig": "a",
                     "recipient_segment": "SG2", "donor_segment": "SG2"}])
    seg = segments(tmp_path, [{"segment_id": "SG1", "shared_start": 5000, "shared_end": 7000},
                              {"segment_id": "SG2", "shared_start": 7500, "shared_end": 9500}])
    out = tmp_path / "o.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--segments", seg, "--out", str(out)])
    d = pd.read_csv(out, sep="\t")
    assert set(d.pair_region_bp) == {4000}          # both regions, not one
    assert set(d.pair_events) == {2}
    assert all(d.excess_ratio < 1.2) and not d.share_genome.any()
    assert "share a contig pair with another" in capsys.readouterr().err


def test_the_pair_is_unordered_because_donor_and_recipient_swap(tmp_path):
    rng = random.Random(16)
    el = seq(2000, rng)
    contigs = {"a": seq(9000, rng) + el, "b": seq(9000, rng) + el}
    fa, ev = write(tmp_path, contigs,
                   [{"recipient_contig": "a", "donor_contig": "b",
                     "recipient_segment": "SG1", "donor_segment": "SG1"},
                    {"recipient_contig": "b", "donor_contig": "a",
                     "recipient_segment": "SG1", "donor_segment": "SG1"}])
    seg = segments(tmp_path, [{"segment_id": "SG1", "shared_start": 9000, "shared_end": 11000}])
    out = tmp_path / "o.tsv"
    eo.main(["--events", ev, "--catalogue", fa, "--segments", seg, "--out", str(out)])
    assert set(pd.read_csv(out, sep="\t").pair_events) == {2}
