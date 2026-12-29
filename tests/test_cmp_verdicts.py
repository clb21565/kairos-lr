"""tools/cmp_verdicts.py: both calls' verdicts for a bundle, and the filters over them."""
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools"))
import cmp_verdicts as cv  # noqa: E402


def _bundle(compare=True):
    seg = lambda sid, ev, a, b, differs: {                                       # noqa: E731
        "segment_id": sid, "event_id": ev,
        "verdict": {"verdict": "blocked", "reason": a, "detail": f"{a} because"},
        "verdict_cmp": {"verdict": "candidate", "reason": b, "detail": f"{b} because"},
        "cmp_differs": differs}
    return {"meta": {"call_dir": "call_pool",
                     "compare_call_dir": "call_strict" if compare else ""},
            "contigs": [{"contig": "c1", "segments": [
                seg("SG1", "EV1", "present at the first timepoint, on tied reads",
                    "recipient gates pass", True),
                seg("SG2", "EV2", "never present", "never present", False),
                {"segment_id": "", "event_id": "EV3"}]}]}


def _write(tmp_path, **kw):
    p = tmp_path / "b.json"
    p.write_text(json.dumps(_bundle(**kw)))
    return str(p)


def test_a_one_call_bundle_says_to_rebuild_it(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        cv.main([_write(tmp_path, compare=False)])
    assert "--compare-call-dir" in str(e.value)


def test_both_verdicts_their_details_and_the_two_tallies_are_printed(tmp_path, capsys):
    cv.main([_write(tmp_path), "--labels", "pool,strict"])
    out = capsys.readouterr().out
    assert "  pool = call_pool" in out and "strict = call_strict" in out
    assert "on tied reads" in out and "recipient gates pass because" in out
    assert out.count("never present") >= 3, "the row, and a line in each tally"
    assert "1 of 2 rows differ" in out
    assert "EV3" not in out, "a row with no segment has no verdict to compare"


def test_differs_only_and_reason_narrow_the_rows_but_not_the_tallies(tmp_path, capsys):
    cv.main([_write(tmp_path), "--differs-only", "--brief"])
    out = capsys.readouterr().out
    assert "EV1" in out and "EV2" not in out.split("\n\n")[1]
    assert "because" not in out, "--brief drops the detail lines"
    assert "1 of 2 rows differ between the two calls (1 printed)" in out
    cv.main([_write(tmp_path), "--reason", "gates pass"])
    assert "EV1" in capsys.readouterr().out
