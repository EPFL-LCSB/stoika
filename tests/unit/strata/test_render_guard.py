"""A panel must never be drawn from zero usable records.

A whole set of thermodynamic records once failed with `DeadlinePassed` -- the
phase clock expired at the moment they were launched -- and the figure rendered
without them. It looked finished. Nothing in the output said the arm was empty,
and the failure was found only when someone asked why a panel was missing an
organism.

So the renderer now distinguishes three states that are easy to conflate:

  * declared absent -- the source genuinely cannot support the cell (the yeast
    case has no thermodynamic package at all). Legitimate.
  * no valid runs   -- records were launched and every one failed. Refuses.
  * short           -- fewer than expected. Rendered, but reported.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "strata"))
sys.path.insert(0, str(ROOT / "src"))

pytest.importorskip("matplotlib")
R = pytest.importorskip("strata_render_figures")


@pytest.fixture(autouse=True)
def _clean_audit():
    R.RECORD_AUDIT.clear()
    yield
    R.RECORD_AUDIT.clear()


def test_zero_valid_runs_refuses_rather_than_drawing():
    with pytest.raises(R.NoValidRuns, match="no usable records"):
        R.require_runs([], "panel x · CASE · ARM", expected=5)


def test_the_refusal_names_the_cell():
    """A refusal that does not say WHICH cell cannot be acted on."""
    with pytest.raises(R.NoValidRuns, match=r"panel e · PUB_HS · pyTFA"):
        R.require_runs([], "panel e · PUB_HS · pyTFA", expected=5)


def test_declared_absent_is_not_a_failure():
    """The yeast thermodynamic arm is genuinely unavailable, not broken."""
    assert R.require_runs([], "panel e · SUB_SC", declared_absent=True) is False
    entry = R.RECORD_AUDIT[-1]
    assert entry["status"] == "absent (declared)"
    assert entry["declared_absent"] is True


def test_a_short_cell_is_drawn_but_recorded():
    assert R.require_runs([1, 2, 3], "panel d · CASE", expected=5) is True
    assert R.RECORD_AUDIT[-1]["status"] == "SHORT: 3/5"


def test_a_complete_cell_is_clean():
    assert R.require_runs([1] * 5, "panel d · CASE", expected=5) is True
    assert R.RECORD_AUDIT[-1]["status"] == "ok"


def test_rejected_records_are_reported_not_dropped(tmp_path, monkeypatch):
    """`load` must say how many records it threw away and why."""
    import json
    monkeypatch.setattr(R, "RES", tmp_path)
    (tmp_path / "raw").mkdir()
    (tmp_path / "raw" / "good.json").write_text(json.dumps({"error": None, "x": 1}))
    (tmp_path / "raw" / "bad.json").write_text(
        json.dumps({"error": "DeadlinePassed: hard deadline reached"}))

    runs = R.load("raw/*.json")
    assert len(runs) == 1
    audit = [e for e in R.RECORD_AUDIT if "pattern" in e]
    assert audit, "a rejected record was dropped without a word"
    assert audit[0]["rejected"] == 1
    assert "DeadlinePassed" in audit[0]["examples"][0][1]


def test_report_audit_flags_a_short_cell():
    R.require_runs([1] * 5, "fine", expected=5)
    R.require_runs([1, 2], "short", expected=5)
    assert R.report_audit() >= 1, "report_audit must return non-zero on a short cell"


def test_report_audit_is_clean_when_everything_is_complete():
    R.require_runs([1] * 5, "fine", expected=5)
    R.require_runs([], "absent", declared_absent=True)
    assert R.report_audit() == 0
