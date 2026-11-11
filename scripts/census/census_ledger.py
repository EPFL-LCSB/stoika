#!/usr/bin/env python
"""
Atomic, resumable native-optimisation-call ledger for one CENSUS phase.

The execution order gives this phase a hard cumulative budget of native
optimisation calls, and requires that *every* call is counted -- reference
checks, repeated seeds, internal preprocessing and subsolves, conditioning,
tests, retries and interrupted attempts alike.  It also requires that a script
restart must NOT restart the budget, and that ``reserved`` / ``started`` /
``completed`` / ``interrupted`` are distinguishable after the fact.

Design
------
* One JSONL file per phase.  Every state transition is one line, appended and
  ``fsync``-ed before the call is allowed to proceed, so a hard kill leaves the
  reservation on disk and it is later reconciled as ``interrupted``.
* The ledger is keyed by ``phase_id``.  Opening a ledger file whose header
  carries a different ``phase_id`` raises -- this is the "wrong ledger
  selection" guard.
* ``count()`` is the number of *reserved* calls, i.e. the budget is consumed at
  reservation time, not at completion.  A call that crashes still costs.
* No dry runs: ``reserve()`` is the only way to obtain permission, and it is
  refused once the cap is reached.

Usage
-----
    led = CensusLedger.open(path, phase_id="census_first_figures_2026_09_11",
                            call_cap=12000, wall_cap_sec=6*3600)
    with led.call(stage="c1_controls", kind="milp", detail={...}) as rec:
        ...solve...
        rec.done(status="optimal", objective=3.0, runtime_sec=0.02)
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
import json
import os
from pathlib import Path
import time
from typing import Any


class BudgetExhausted(RuntimeError):
    """Raised when a reservation would exceed a declared cap."""


class WrongLedger(RuntimeError):
    """Raised when a ledger file belongs to a different phase."""


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


@dataclass
class _Record:
    ledger: CensusLedger
    call_id: int
    stage: str
    kind: str
    t0: float
    _closed: bool = False

    def done(
        self,
        *,
        status: str,
        runtime_sec: float | None = None,
        objective: float | None = None,
        **extra: Any,
    ) -> None:
        if self._closed:
            return
        self.ledger._append(
            {
                "event": "completed",
                "call_id": self.call_id,
                "stage": self.stage,
                "kind": self.kind,
                "utc": _utc(),
                "status": status,
                "runtime_sec": (
                    time.time() - self.t0 if runtime_sec is None else runtime_sec
                ),
                "objective": objective,
                **extra,
            }
        )
        self._closed = True

    def interrupted(self, why: str) -> None:
        if self._closed:
            return
        self.ledger._append(
            {
                "event": "interrupted",
                "call_id": self.call_id,
                "stage": self.stage,
                "kind": self.kind,
                "utc": _utc(),
                "why": why,
                "runtime_sec": time.time() - self.t0,
            }
        )
        self._closed = True


@dataclass
class CensusLedger:
    path: Path
    phase_id: str
    call_cap: int
    wall_cap_sec: float
    started_utc: str
    _reserved: int = 0
    _blocks: dict[str, dict[str, Any]] = field(default_factory=dict)
    _seen_event_ids: set[str] = field(default_factory=set)
    _fh: Any = None
    _t_open: float = field(default_factory=time.time)

    # -- lifecycle ---------------------------------------------------------
    @classmethod
    def open(
        cls, path: str | Path, *, phase_id: str, call_cap: int, wall_cap_sec: float
    ) -> CensusLedger:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        started = None
        # The counter is rebuilt ADDITIVELY from the three things that consume
        # budget.  The 2026-09-14 version mixed two rules in one loop -- a
        # single-call ``reserved`` event incremented the counter while any block
        # event ASSIGNED its ``counter_after`` -- and an assignment discards
        # every increment before it.  With the file also appended by two
        # processes at once, whose in-memory counters are separate series, the
        # replay ledger ended up 150 calls BELOW the truth (9 539 reported,
        # 9 689 real).  Nothing here reads ``counter_after``, so neither
        # interleaving nor per-process block ids can corrupt it.
        booked = singles = reserved_max = settled_max = 0
        open_segments = 0
        if path.exists():
            for line in path.read_text().splitlines():
                if not line.strip():
                    continue
                rec = json.loads(line)
                ev = rec.get("event")
                if ev == "phase_open":
                    if rec["phase_id"] != phase_id:
                        raise WrongLedger(
                            f"{path} belongs to phase {rec['phase_id']!r}, "
                            f"not {phase_id!r}; refusing to share a budget "
                            f"between phases"
                        )
                    if rec["call_cap"] != call_cap:
                        raise WrongLedger(
                            f"{path} was opened with call_cap={rec['call_cap']}, "
                            f"now asked for {call_cap}; a cap may not be raised "
                            f"mid-phase"
                        )
                    started = started or rec["utc"]
                    open_segments += 1
                elif ev == "phase_close":
                    open_segments -= 1
                elif ev == "reserved":
                    singles += 1
                elif ev == "block_reserved":
                    reserved_max += int(rec.get("n_max", 0))
                elif ev == "block_settled":
                    booked += int(rec.get("n_actual", 0))
                    booked += int(rec.get("n_overrun", 0))
                    settled_max += int(rec.get("n_reserved", 0))
        # a reservation that was never settled still holds its headroom: the
        # calls may have been issued and the run killed before it could book
        # them, so the conservative reading keeps them charged.
        held = max(0, reserved_max - settled_max)
        reserved = booked + singles + held
        seen: set[str] = set()
        if path.exists():
            for line in path.read_text().splitlines():
                if not line.strip():
                    continue
                r = json.loads(line)
                if r.get("event") == "event_ids":
                    seen.update(r.get("ids", []))
        led = cls(
            path=path,
            phase_id=phase_id,
            call_cap=call_cap,
            wall_cap_sec=wall_cap_sec,
            started_utc=started or _utc(),
            _reserved=reserved,
            _seen_event_ids=seen,
        )
        led._fh = path.open("a")
        led._append(
            {
                "event": "phase_open",
                "phase_id": phase_id,
                "call_cap": call_cap,
                "wall_cap_sec": wall_cap_sec,
                "utc": _utc(),
                "pid": os.getpid(),
                "resumed_at_count": reserved,
                "counter_basis": {
                    "booked_from_settled_blocks": booked,
                    "single_call_reservations": singles,
                    "unsettled_reservations_held": held,
                },
                # >0 means some earlier holder of this ledger never wrote a
                # phase_close: either it is STILL RUNNING -- in which case
                # the two in-memory counters are independent series and the
                # cap can be overshot -- or it was killed.  Either way it
                # is recorded rather than silently ignored.
                "unclosed_prior_segments": max(0, open_segments),
            }
        )
        led._reconcile()
        return led

    def _append(self, rec: dict[str, Any]) -> None:
        self._fh.write(json.dumps(rec, sort_keys=True, default=str) + "\n")
        self._fh.flush()
        os.fsync(self._fh.fileno())

    def _reconcile(self) -> None:
        """Mark any reservation with no terminal event as interrupted."""
        seen_reserved: set[int] = set()
        seen_terminal: set[int] = set()
        for line in self.path.read_text().splitlines():
            if not line.strip():
                continue
            rec = json.loads(line)
            ev, cid = rec.get("event"), rec.get("call_id")
            if ev == "reserved":
                seen_reserved.add(cid)
            elif ev in ("completed", "interrupted", "reconciled_interrupted"):
                seen_terminal.add(cid)
        orphans = sorted(seen_reserved - seen_terminal)
        for cid in orphans:
            self._append(
                {
                    "event": "reconciled_interrupted",
                    "call_id": cid,
                    "utc": _utc(),
                    "why": "no terminal event found at ledger open",
                }
            )

    # -- accounting --------------------------------------------------------
    @property
    def used(self) -> int:
        return self._reserved

    @property
    def remaining(self) -> int:
        return self.call_cap - self._reserved

    def elapsed(self) -> float:
        return time.time() - self._t_open

    def check_wall(self) -> None:
        if self.elapsed() > self.wall_cap_sec:
            raise BudgetExhausted(
                f"phase wall cap {self.wall_cap_sec:.0f}s exceeded "
                f"({self.elapsed():.0f}s)"
            )

    def reserve(
        self, *, stage: str, kind: str, detail: dict[str, Any] | None = None
    ) -> _Record:
        if self._reserved >= self.call_cap:
            raise BudgetExhausted(
                f"native-call cap {self.call_cap} reached; "
                f"stage {stage!r} kind {kind!r} was NOT attempted"
            )
        self.check_wall()
        self._reserved += 1
        cid = self._reserved
        self._append(
            {
                "event": "reserved",
                "call_id": cid,
                "stage": stage,
                "kind": kind,
                "utc": _utc(),
                "detail": detail or {},
            }
        )
        self._append(
            {
                "event": "started",
                "call_id": cid,
                "stage": stage,
                "kind": kind,
                "utc": _utc(),
            }
        )
        return _Record(ledger=self, call_id=cid, stage=stage, kind=kind, t0=time.time())

    @contextmanager
    def call(
        self, *, stage: str, kind: str, detail: dict[str, Any] | None = None
    ) -> Iterator[_Record]:
        rec = self.reserve(stage=stage, kind=kind, detail=detail)
        try:
            yield rec
        except BaseException as exc:
            rec.interrupted(f"{type(exc).__name__}: {exc}")
            raise
        finally:
            if not rec._closed:
                rec.interrupted("context exited without a terminal event")

    def charge_external(
        self, n: int, *, stage: str, kind: str, detail: dict[str, Any] | None = None
    ) -> int:
        """
        Charge ``n`` native calls that were made inside someone else's code.

        The historical registry entries do not report to this ledger; their
        solves are counted afterwards from the repository's own
        ``STOIKA_MILP_TRACE_DIR`` records, which instrument
        ``GurobiInterface.optimize`` itself and therefore also cover solves made
        inside spawned worker processes.  Each one is appended here as a
        reserved+completed pair carrying ``external: true``, so the cumulative
        count stays truthful even though the reservation could not precede the
        call.  Call :meth:`can_afford` BEFORE launching such a method.
        """
        for i in range(int(n)):
            self._reserved += 1
            cid = self._reserved
            self._append(
                {
                    "event": "reserved",
                    "call_id": cid,
                    "stage": stage,
                    "kind": kind,
                    "utc": _utc(),
                    "external": True,
                    "detail": (detail or {}) if i == 0 else {"batch_member": i + 1},
                }
            )
            self._append(
                {
                    "event": "completed",
                    "call_id": cid,
                    "stage": stage,
                    "kind": kind,
                    "utc": _utc(),
                    "external": True,
                    "status": "counted_from_trace",
                }
            )
        return self._reserved

    def can_afford(self, n: int) -> bool:
        """True when ``n`` further calls would stay inside the cap."""
        return (self._reserved + int(n)) <= self.call_cap

    # -- pre-authorised blocks -------------------------------------------
    #
    # The 2026-09-11 phase booked calls made inside the historical strategies
    # AFTER they had run, by reading the solver trace.  That kept the count
    # truthful but did not enforce the cap BEFORE the calls, which the
    # 2026-09-14 order requires.  A block reserves an upper bound up front,
    # the method runs inside it, and the unused remainder is returned on
    # settlement.  Every booked call carries a unique event id so that a trace
    # read twice cannot be counted twice.
    def reserve_block(
        self, n_max: int, *, stage: str, kind: str, detail: dict[str, Any] | None = None
    ) -> str:
        n_max = int(n_max)
        if self._reserved + n_max > self.call_cap:
            raise BudgetExhausted(
                f"a block of {n_max} would exceed the native-call cap "
                f"{self.call_cap} (used {self._reserved}); stage {stage!r} was "
                f"NOT attempted"
            )
        self.check_wall()
        bid = f"blk{len(self._blocks) + 1:04d}"
        self._blocks[bid] = {
            "reserved": n_max,
            "settled": None,
            "stage": stage,
            "kind": kind,
        }
        self._reserved += n_max
        self._append(
            {
                "event": "block_reserved",
                "block_id": bid,
                "stage": stage,
                "kind": kind,
                "n_max": n_max,
                "utc": _utc(),
                "detail": detail or {},
                "counter_after": self._reserved,
            }
        )
        return bid

    def settle_block(
        self,
        block_id: str,
        *,
        event_ids: Iterable[str],
        detail: dict[str, Any] | None = None,
    ) -> int:
        """
        Book the calls that actually happened and release the remainder.

        ``event_ids`` must be globally unique strings -- one per native call.
        Ids already seen in this phase are ignored, which is what makes a
        re-read of a trace file idempotent.
        """
        blk = self._blocks[block_id]
        if blk["settled"] is not None:
            raise RuntimeError(f"{block_id} is already settled")
        fresh = [e for e in event_ids if e not in self._seen_event_ids]
        dupes = (
            len(list(event_ids)) - len(fresh)
            if not isinstance(event_ids, (list, tuple, set))
            else 0
        )
        for e in fresh:
            self._seen_event_ids.add(e)
        actual = len(fresh)
        over = max(0, actual - int(blk["reserved"]))
        blk["settled"] = actual
        # release the unused remainder; an overrun stays charged
        self._reserved += over - max(0, int(blk["reserved"]) - actual)
        self._append(
            {
                "event": "block_settled",
                "block_id": block_id,
                "stage": blk["stage"],
                "kind": blk["kind"],
                "n_reserved": blk["reserved"],
                "n_actual": actual,
                "n_overrun": over,
                "utc": _utc(),
                "unique_event_ids": actual,
                "counter_after": self._reserved,
                "detail": detail or {},
            }
        )
        if fresh:
            self._append({"event": "event_ids", "block_id": block_id, "ids": fresh})
        if over:
            self._append(
                {
                    "event": "block_overrun",
                    "block_id": block_id,
                    "stage": blk["stage"],
                    "utc": _utc(),
                    "n_overrun": over,
                    "why": "the method issued more native calls than the "
                    "block reserved; the excess is charged",
                }
            )
        return actual

    def block_headroom(self, n_max: int) -> bool:
        return (self._reserved + int(n_max)) <= self.call_cap

    def close(self, note: str = "") -> None:
        self._append(
            {
                "event": "phase_close",
                "utc": _utc(),
                "reserved_total": self._reserved,
                "elapsed_sec": self.elapsed(),
                "note": note,
            }
        )
        self._fh.close()

    # -- reporting ---------------------------------------------------------
    def summary(self) -> dict[str, Any]:
        counts: dict[str, int] = {}
        by_stage: dict[str, int] = {}
        secs = 0.0
        for line in self.path.read_text().splitlines():
            if not line.strip():
                continue
            rec = json.loads(line)
            ev = rec.get("event", "?")
            counts[ev] = counts.get(ev, 0) + 1
            if ev == "reserved":
                by_stage[rec["stage"]] = by_stage.get(rec["stage"], 0) + 1
            if ev == "completed" and rec.get("runtime_sec"):
                secs += float(rec["runtime_sec"])
        blocks = {b: dict(v) for b, v in self._blocks.items()}
        return {
            "blocks": blocks,
            "n_unique_event_ids": len(self._seen_event_ids),
            "phase_id": self.phase_id,
            "path": str(self.path),
            "call_cap": self.call_cap,
            "reserved": self._reserved,
            "remaining": self.remaining,
            "events": counts,
            "reserved_by_stage": by_stage,
            "completed_solver_seconds": round(secs, 3),
        }
