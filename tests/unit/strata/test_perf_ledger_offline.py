"""Offline proof that the campaign ledger cannot be over-spent or reset.

No solver is invoked. Each test drives a ledger pointed at a temporary
database, including from real concurrent processes, because the failure this
module exists to prevent -- three invocations each counting from zero -- is
invisible to a single-process test.
"""

from __future__ import annotations

import importlib
import json
import multiprocessing as mp
import sqlite3
import sys
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))


def _fresh(tmp_path: Path, cap: int = 10, non_endpoint_cap: int = 4,
           long_cap: int = 2, hours_left: float = 1.0):
    import perf_ledger as L
    importlib.reload(L)
    tmp_path.mkdir(parents=True, exist_ok=True)
    L.OUT = tmp_path
    L.DB = tmp_path / "ledger.sqlite"
    L.CLOCK = tmp_path / "clock.json"
    now = time.time()
    L.CLOCK.write_text(json.dumps({
        "hard_deadline_epoch": now + hours_left * 3600,
        "stop_launching_numerical_epoch": now + hours_left * 3600 - 2700}))
    L.MAX_NATIVE_CALLS = cap
    L.MAX_NON_ENDPOINT_CALLS = non_endpoint_cap
    L.MAX_LONG_QUALIFICATION_CALLS = long_cap
    return L


def test_reservation_increments_and_totals_are_readable(tmp_path):
    L = _fresh(tmp_path)
    for _ in range(3):
        L.reserve("endpoint", "lp")
    assert L.totals()["total"] == 3
    assert L.totals()["remaining"] == 7


def test_cap_refuses_before_any_solver_work(tmp_path):
    L = _fresh(tmp_path, cap=2)
    L.reserve("endpoint", "lp")
    L.reserve("endpoint", "lp")
    with pytest.raises(L.BudgetExhausted):
        L.reserve("endpoint", "lp")
    assert L.totals()["total"] == 2, "a refused reservation must not be stored"


def test_non_endpoint_and_long_qualification_have_their_own_caps(tmp_path):
    L = _fresh(tmp_path, cap=100, non_endpoint_cap=2, long_cap=1)
    L.reserve("smoke", "lp")
    L.reserve("conditioning", "lp")
    with pytest.raises(L.BudgetExhausted):
        L.reserve("test", "lp")
    L.reserve("endpoint", "lp")            # endpoints unaffected
    L.reserve("endpoint", "milp", long_qualification=True)
    with pytest.raises(L.BudgetExhausted):
        L.reserve("endpoint", "milp", long_qualification=True)


def test_retries_and_failures_still_consume_budget(tmp_path):
    L = _fresh(tmp_path, cap=3)
    a = L.reserve("endpoint", "lp")
    L.finish(a, "failed", note="solver error")
    b = L.reserve("retry", "lp")
    L.finish(b, "interrupted")
    assert L.totals()["total"] == 2
    assert L.totals()["failed"] == 1 and L.totals()["interrupted"] == 1


def test_totals_survive_a_restart_and_are_never_reset(tmp_path):
    L = _fresh(tmp_path)
    for _ in range(4):
        L.reserve("endpoint", "lp")
    before = L.totals()["total"]
    L2 = _fresh(tmp_path)                   # simulate a new invocation
    assert L2.totals()["total"] == before == 4
    L2.reserve("endpoint", "lp")
    assert L2.totals()["total"] == 5


def _child(db: str, clock: str, cap: int, n: int, q) -> None:
    sys.path.insert(0, str(Path(db).parent))
    import perf_ledger as L
    importlib.reload(L)
    L.DB = Path(db); L.CLOCK = Path(clock); L.OUT = Path(db).parent
    L.MAX_NATIVE_CALLS = cap
    ok = 0
    for _ in range(n):
        try:
            L.reserve("endpoint", "lp")
            ok += 1
        except L.BudgetExhausted:
            pass
        except Exception:
            pass
    q.put(ok)


def test_concurrent_processes_cannot_both_take_the_last_slot(tmp_path):
    """Four processes racing for 20 slots must grant exactly 20."""
    L = _fresh(tmp_path, cap=20)
    ctx = mp.get_context("spawn")
    q = ctx.Queue()
    procs = [ctx.Process(target=_child,
                         args=(str(L.DB), str(L.CLOCK), 20, 15, q))
             for _ in range(4)]
    for p in procs:
        p.start()
    granted = sum(q.get() for _ in procs)
    for p in procs:
        p.join(60)
    assert granted == 20, f"{granted} reservations granted against a cap of 20"
    assert L.totals()["total"] == 20


def test_deadline_refuses_new_reservations(tmp_path):
    L = _fresh(tmp_path, hours_left=-0.01)
    with pytest.raises(L.DeadlinePassed):
        L.reserve("endpoint", "lp")


def test_time_limit_shrinks_to_fit_the_remaining_wall(tmp_path):
    L = _fresh(tmp_path, hours_left=1.0)
    assert L.time_limit_for("lp") == pytest.approx(30.0)
    assert L.time_limit_for("milp") == pytest.approx(60.0)
    assert L.time_limit_for("milp", long_qualification=True) == \
        pytest.approx(120.0)
    L2 = _fresh(tmp_path / "b", hours_left=10 / 3600)   # 10 s left
    assert L2.time_limit_for("milp") < 10.0


def test_stale_started_attempts_are_swept_to_interrupted(tmp_path):
    L = _fresh(tmp_path)
    a = L.reserve("endpoint", "milp")
    con = sqlite3.connect(L.DB)
    con.execute("UPDATE attempts SET started_at=? WHERE id=?",
                (time.time() - 10000, a))
    con.commit(); con.close()
    assert L.sweep_stale(max_age_s=900) == 1
    assert L.totals()["interrupted"] == 1
    assert L.totals()["total"] == 1, "a swept attempt still counts against budget"
