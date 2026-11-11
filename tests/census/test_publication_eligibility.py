"""The legacy status-trust flag must not be able to produce an accepted result.

``STOIKA_TRUST_PRUNED_STATUS=1`` restores the pre-2026-09-14 reading, in
which a ``CUTOFF`` or ``INF_OR_UNBD`` status alone was taken as proof that a
component cannot be active.  It is kept so the defect stays reproducible as a
labelled diagnostic.  These tests hold the two properties that make it safe:

* every uncertified acceptance is ANNOUNCED, so a run made under the flag can be
  told apart from a sound one afterwards -- on 2026-09-14 it could not be, and
  the eight-seed sweep logged nothing at all while producing false exclusions;
* an arm that was merely PERMITTED to take one is refused by the harness,
  whether or not it exercised the permission.

No solver, no model.
"""
from __future__ import annotations

import logging
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_engine_adapter import (  # noqa: E402
    TRUST_PRUNED_STATUS_ENV,
    EntryResult,
    _stamp_legacy_status_trust,
)
from run_method_pilot import _publication_gate  # noqa: E402

import stoika.analysis.persistent_scan_worker as psw  # noqa: E402


def _entry(**native) -> EntryResult:
    return EntryResult(method_id="superset.per_reaction_scan",
                       case_id="c", state="ran", native_stats=dict(native))


# ---------------------------------------------------------------------------
# the engine announces every uncertified acceptance
# ---------------------------------------------------------------------------
class _Catcher(logging.Handler):
    """Reads the module logger directly.

    The module attaches its own stdout handler at import and turns propagation
    OFF, so neither ``caplog`` nor ``capfd`` sees the record; a worker's copy of
    this line reaches the arm log through the harness's own stdout capture.
    """

    def __init__(self):
        super().__init__(level=logging.WARNING)
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.append(record.getMessage())


def _announcements(fn, *args):
    h = _Catcher()
    psw.logger.addHandler(h)
    try:
        out = fn(*args)
    finally:
        psw.logger.removeHandler(h)
    return out, h.lines


def test_a_legacy_acceptance_is_announced_and_counted(monkeypatch):
    monkeypatch.setenv(TRUST_PRUNED_STATUS_ENV, "1")
    psw._LEGACY_ACCEPTANCES.clear()
    ok1, l1 = _announcements(psw.absence_status_certifies, "cutoff")
    ok2, l2 = _announcements(psw.absence_status_certifies,
                             "infeasible_or_unbounded")
    assert ok1 is True and ok2 is True
    assert psw.legacy_acceptance_count() == 2
    text = "\n".join(l1 + l2)
    assert text.count("[PRUNED-STATUS-LEGACY]") == 2
    assert "NOT publication-eligible" in text
    psw._LEGACY_ACCEPTANCES.clear()


def test_a_genuine_infeasibility_is_not_announced_and_not_counted(monkeypatch):
    monkeypatch.setenv(TRUST_PRUNED_STATUS_ENV, "1")
    psw._LEGACY_ACCEPTANCES.clear()
    ok, lines = _announcements(psw.absence_status_certifies, "infeasible")
    assert ok is True
    assert psw.legacy_acceptance_count() == 0
    assert lines == []


def test_without_the_flag_a_pruned_status_certifies_nothing(monkeypatch):
    monkeypatch.delenv(TRUST_PRUNED_STATUS_ENV, raising=False)
    psw._LEGACY_ACCEPTANCES.clear()
    assert psw.absence_status_certifies("cutoff") is False
    assert psw.absence_status_certifies("infeasible_or_unbounded") is False
    assert psw.legacy_acceptance_count() == 0


# ---------------------------------------------------------------------------
# the harness refuses an arm that was permitted to take one
# ---------------------------------------------------------------------------
def test_the_stamp_records_permission_and_use(tmp_path, monkeypatch):
    log = tmp_path / "arm.log"
    log.write_text("some output\n[PRUNED-STATUS-LEGACY] status=cutoff ...\n"
                   "[PRUNED-STATUS-LEGACY] status=cutoff ...\n")
    monkeypatch.setenv(TRUST_PRUNED_STATUS_ENV, "1")
    e = _entry()
    _stamp_legacy_status_trust(e, log)
    assert e.native_stats["legacy_pruned_status_permitted"] is True
    assert e.native_stats["legacy_pruned_status_acceptances_logged"] == 2
    assert e.native_stats["publication_eligible"] is False

    monkeypatch.delenv(TRUST_PRUNED_STATUS_ENV, raising=False)
    clean = _entry()
    _stamp_legacy_status_trust(clean, tmp_path / "absent.log")
    assert clean.native_stats["legacy_pruned_status_permitted"] is False
    assert clean.native_stats["legacy_pruned_status_acceptances_logged"] == 0
    assert clean.native_stats["publication_eligible"] is True


def test_permission_alone_invalidates_the_arm():
    """Not "did it use the escape hatch" but "could it have"."""
    v = _publication_gate(
        _entry(legacy_pruned_status_permitted=True,
               legacy_pruned_status_acceptances_logged=0),
        {"valid": True})
    assert v["valid"] is False
    assert v["publication_eligible"] is False
    assert "STOIKA_TRUST_PRUNED_STATUS" in v["why_invalid"]


def test_a_clean_arm_keeps_its_verdict():
    v = _publication_gate(
        _entry(legacy_pruned_status_permitted=False,
               legacy_pruned_status_acceptances_logged=0),
        {"valid": True})
    assert v["valid"] is True
    assert v["publication_eligible"] is True
    assert "why_invalid" not in v


def test_the_gate_also_covers_an_arm_with_no_exact_reference():
    """An arm judged against no reference must still be marked."""
    v = _publication_gate(
        _entry(legacy_pruned_status_permitted=True,
               legacy_pruned_status_acceptances_logged=1),
        {"state": "no_exact_reference"})
    assert v["valid"] is False
    assert v["publication_eligible"] is False
