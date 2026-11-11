"""
Offline guards for the CENSUS phase ledger.

These run without a solver.  They cover the three failure modes the execution
order names explicitly: wrong-ledger selection, resume (a script restart must
not restart the budget) and cap enforcement.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_ledger import BudgetExhausted, CensusLedger, WrongLedger  # noqa: E402

PHASE = "test_phase"


def _open(tmp_path, phase=PHASE, cap=5, wall=3600.0):
    return CensusLedger.open(
        tmp_path / "ledger.jsonl", phase_id=phase, call_cap=cap, wall_cap_sec=wall
    )


def test_reservation_consumes_budget_and_records_four_states(tmp_path):
    led = _open(tmp_path)
    with led.call(stage="s", kind="lp") as rec:
        rec.done(status="optimal", objective=1.0)
    assert led.used == 1
    events = [
        json.loads(l)["event"] for l in led.path.read_text().splitlines() if l.strip()
    ]
    assert events.count("reserved") == 1
    assert events.count("started") == 1
    assert events.count("completed") == 1
    led.close()


def test_interrupted_call_still_costs_budget(tmp_path):
    led = _open(tmp_path)
    with pytest.raises(ZeroDivisionError):
        with led.call(stage="s", kind="lp"):
            1 / 0
    assert led.used == 1, "an interrupted attempt must still consume the budget"
    evs = [json.loads(l) for l in led.path.read_text().splitlines() if l.strip()]
    assert any(e["event"] == "interrupted" for e in evs)
    assert not any(e["event"] == "completed" for e in evs)
    led.close()


def test_resume_does_not_restart_the_budget(tmp_path):
    led = _open(tmp_path)
    for _ in range(3):
        with led.call(stage="s", kind="lp") as rec:
            rec.done(status="optimal")
    led.close()
    again = _open(tmp_path)
    assert again.used == 3, "reopening the ledger must carry the spend forward"
    assert again.remaining == 2
    again.close()


def test_cap_is_enforced_and_the_refused_call_is_not_attempted(tmp_path):
    led = _open(tmp_path, cap=2)
    for _ in range(2):
        with led.call(stage="s", kind="lp") as rec:
            rec.done(status="optimal")
    attempted = False
    with pytest.raises(BudgetExhausted):
        with led.call(stage="s", kind="lp"):
            attempted = True
    assert attempted is False, "a refused reservation must not run the body"
    assert led.used == 2
    led.close()


def test_wrong_phase_id_is_refused(tmp_path):
    led = _open(tmp_path, phase="phase_a")
    with led.call(stage="s", kind="lp") as rec:
        rec.done(status="optimal")
    led.close()
    with pytest.raises(WrongLedger, match="belongs to phase"):
        _open(tmp_path, phase="phase_b")


def test_cap_may_not_be_raised_mid_phase(tmp_path):
    led = _open(tmp_path, cap=3)
    led.close()
    with pytest.raises(WrongLedger, match="cap may not be raised"):
        _open(tmp_path, cap=9999)


def test_orphan_reservation_is_reconciled_as_interrupted(tmp_path):
    """A hard kill leaves a reservation with no terminal event on disk."""
    p = tmp_path / "ledger.jsonl"
    led = CensusLedger.open(p, phase_id=PHASE, call_cap=5, wall_cap_sec=3600.0)
    led.reserve(stage="s", kind="milp")  # deliberately never terminated
    led._fh.close()
    again = CensusLedger.open(p, phase_id=PHASE, call_cap=5, wall_cap_sec=3600.0)
    evs = [json.loads(l) for l in p.read_text().splitlines() if l.strip()]
    assert any(e["event"] == "reconciled_interrupted" for e in evs)
    assert again.used == 1
    again.close()


def test_wall_cap_refuses_new_reservations(tmp_path):
    led = _open(tmp_path, wall=-1.0)
    with pytest.raises(BudgetExhausted, match="wall cap"):
        led.reserve(stage="s", kind="lp")
    led.close()


def test_summary_separates_event_kinds(tmp_path):
    led = _open(tmp_path, cap=10)
    with led.call(stage="a", kind="lp") as rec:
        rec.done(status="optimal", runtime_sec=0.5)
    with pytest.raises(RuntimeError):
        with led.call(stage="b", kind="milp"):
            raise RuntimeError("boom")
    s = led.summary()
    assert s["reserved"] == 2
    assert s["reserved_by_stage"] == {"a": 1, "b": 1}
    assert s["events"]["completed"] == 1
    assert s["events"]["interrupted"] == 1
    assert s["completed_solver_seconds"] == 0.5
    led.close()


# --------------------------------------------------------------------------
# pre-authorised blocks: the cap must bind BEFORE the calls happen
# --------------------------------------------------------------------------
def test_block_reserves_the_cap_up_front(tmp_path):
    led = _open(tmp_path, cap=10)
    led.reserve_block(8, stage="method", kind="milp")
    assert led.used == 8, "the whole block is charged before the method runs"
    assert led.remaining == 2
    led.close()


def test_a_block_that_would_exceed_the_cap_is_refused_before_running(tmp_path):
    led = _open(tmp_path, cap=10)
    led.reserve_block(8, stage="a", kind="milp")
    attempted = False
    with pytest.raises(BudgetExhausted, match="NOT attempted"):
        led.reserve_block(5, stage="b", kind="milp")
        attempted = True
    assert attempted is False
    assert led.used == 8
    led.close()


def test_settlement_returns_the_unused_remainder(tmp_path):
    led = _open(tmp_path, cap=100)
    b = led.reserve_block(50, stage="m", kind="milp")
    assert led.used == 50
    n = led.settle_block(b, event_ids=[f"pid1:{i}" for i in range(7)])
    assert n == 7
    assert led.used == 7, "43 unused calls must go back to the budget"
    led.close()


def test_settlement_charges_an_overrun(tmp_path):
    led = _open(tmp_path, cap=100)
    b = led.reserve_block(3, stage="m", kind="milp")
    n = led.settle_block(b, event_ids=[f"pid1:{i}" for i in range(5)])
    assert n == 5
    assert led.used == 5, "an overrun stays charged, it is not forgiven"
    evs = [
        json.loads(l)["event"] for l in led.path.read_text().splitlines() if l.strip()
    ]
    assert "block_overrun" in evs
    led.close()


def test_event_ids_make_a_re_read_idempotent(tmp_path):
    """Reading the same solver trace twice must not double-count."""
    led = _open(tmp_path, cap=100)
    ids = [f"pid7:{i}" for i in range(6)]
    b1 = led.reserve_block(10, stage="m", kind="milp")
    assert led.settle_block(b1, event_ids=ids) == 6
    b2 = led.reserve_block(10, stage="m", kind="milp")
    assert led.settle_block(b2, event_ids=ids) == 0, "already-seen ids cost nothing"
    assert led.used == 6
    led.close()


def test_event_id_memory_survives_a_reopen(tmp_path):
    led = _open(tmp_path, cap=100)
    b = led.reserve_block(10, stage="m", kind="milp")
    led.settle_block(b, event_ids=[f"pid9:{i}" for i in range(4)])
    used = led.used
    led.close()
    again = _open(tmp_path, cap=100)
    assert again.used == used, "the block counter must carry across a reopen"
    b2 = again.reserve_block(10, stage="m", kind="milp")
    assert again.settle_block(b2, event_ids=[f"pid9:{i}" for i in range(4)]) == 0
    again.close()


def test_a_block_may_not_be_settled_twice(tmp_path):
    led = _open(tmp_path, cap=100)
    b = led.reserve_block(5, stage="m", kind="milp")
    led.settle_block(b, event_ids=["x:1"])
    with pytest.raises(RuntimeError, match="already settled"):
        led.settle_block(b, event_ids=["x:2"])
    led.close()


def test_single_call_reservations_survive_a_later_block_and_a_reopen(tmp_path):
    """
    The rebuild must ADD the three kinds of charge, never assign one of them.

    The 2026-09-14 rebuild incremented on a single-call ``reserved`` event and
    ASSIGNED ``counter_after`` on a block event, so every single-call charge
    appended before a block was silently dropped on the next resume.  The real
    replay ledger lost 150 calls that way, and the phase reported 9 539 native
    calls where 9 689 had been made.
    """
    led = _open(tmp_path, cap=100)
    for _ in range(7):
        with led.call(stage="t", kind="milp") as rec:
            rec.done(status="optimal")
    b = led.reserve_block(10, stage="m", kind="milp")
    led.settle_block(b, event_ids=["p:1", "p:2", "p:3"])
    assert led.used == 10, "7 singles + 3 booked"
    led.close()

    again = _open(tmp_path, cap=100)
    assert again.used == 10, "a reopen must not forget the seven singles"
    again.close()


def test_an_unsettled_reservation_keeps_holding_its_headroom(tmp_path):
    """A killed run leaves its reservation charged; that is the safe reading."""
    led = _open(tmp_path, cap=100)
    led.reserve_block(30, stage="m", kind="milp")  # never settled: killed
    led.close()

    again = _open(tmp_path, cap=100)
    assert again.used == 30
    again.close()


def test_an_unclosed_earlier_holder_is_recorded(tmp_path):
    """
    Two live holders of one ledger keep independent counters; say so.

    The real replay ledger was appended by a long pilot and a pytest run at the
    same time, and nothing in the record said so.
    """
    first = _open(tmp_path, cap=100)  # opened and NOT closed
    second = _open(tmp_path, cap=100)
    rows = [
        json.loads(x)
        for x in (tmp_path / "ledger.jsonl").read_text().splitlines()
        if x.strip()
    ]
    opens = [r for r in rows if r.get("event") == "phase_open"]
    assert opens[0]["unclosed_prior_segments"] == 0
    assert opens[1]["unclosed_prior_segments"] == 1
    second.close()
    first.close()

    third = _open(tmp_path, cap=100)
    rows = [
        json.loads(x)
        for x in (tmp_path / "ledger.jsonl").read_text().splitlines()
        if x.strip()
    ]
    opens = [r for r in rows if r.get("event") == "phase_open"]
    assert opens[2]["unclosed_prior_segments"] == 0, "both holders closed"
    third.close()
