#!/usr/bin/env python
"""The four essential comparators of the CENSUS execution order, section 4.

These are *reference* implementations built directly on the case description.
They exist so that the historical registry entries can be judged against
something whose semantics are fully stated, and so that the cheapest sound
answer (the whole-universe outer bound) is always on the plot.

    E   enumeration          -- no-good cuts over supports, with an explicit
                                exhaustion certificate
    M   direct membership    -- test z_j = 1 on the common family, and harvest
                                EVERY validated member of each returned witness
    B   batched discovery    -- maximise the number of still-unresolved members
                                in one query; a valid bound below 1 closes U
    U   whole-universe bound  -- A_minus = {}, A_plus = J, zero solver calls

Every comparator emits the same chronological event stream so they can be
plotted on one axis.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any, Callable, Sequence

import gurobipy as gp
from gurobipy import GRB

from census_reference import STATUS, Case, CardinalityMILP, NumericalPolicy, build_lp


# ---------------------------------------------------------------------------
@dataclass
class Event:
    """One chronological observation, emitted at an actual query boundary."""
    elapsed: float
    a_minus: frozenset[str]
    a_plus: frozenset[str]
    support_count: int | None
    solver_calls: int
    evidence_state: str
    evidence_source: str

    def row(self, **extra: Any) -> dict[str, Any]:
        return {
            "elapsed": round(self.elapsed, 6),
            "a_minus": sorted(self.a_minus), "n_a_minus": len(self.a_minus),
            "a_plus": sorted(self.a_plus), "n_a_plus": len(self.a_plus),
            "d_union": sorted(self.a_plus - self.a_minus),
            "n_d_union": len(self.a_plus - self.a_minus),
            "support_count": self.support_count,
            "solver_calls": self.solver_calls,
            "evidence_state": self.evidence_state,
            "evidence_source": self.evidence_source, **extra,
        }


@dataclass
class ComparatorResult:
    method_id: str
    case_id: str
    events: list[Event]
    a_minus: frozenset[str]
    a_plus: frozenset[str]
    k_star: int | None
    k_star_evidence: str
    supports: list[frozenset[str]]
    family_closed: bool
    union_closed: bool
    union_closure_time: float | None
    family_closure_time: float | None
    terminal_state: str
    solver_calls: int
    wall_sec: float
    preprocessing_sec: float = 0.0
    query_sec: float = 0.0
    audit_sec: float = 0.0
    notes: list[str] = field(default_factory=list)

    def to_json(self) -> dict[str, Any]:
        return {
            "method_id": self.method_id, "case_id": self.case_id,
            "a_minus": sorted(self.a_minus), "n_a_minus": len(self.a_minus),
            "a_plus": sorted(self.a_plus), "n_a_plus": len(self.a_plus),
            "d_union": sorted(self.a_plus - self.a_minus),
            "n_d_union": len(self.a_plus - self.a_minus),
            "k_star": self.k_star, "k_star_evidence": self.k_star_evidence,
            "n_supports": len(self.supports),
            "supports": [sorted(s) for s in self.supports],
            "family_closed": self.family_closed,
            "union_closed": self.union_closed,
            "union_closure_time": self.union_closure_time,
            "family_closure_time": self.family_closure_time,
            "terminal_state": self.terminal_state,
            "solver_calls": self.solver_calls,
            "wall_sec": round(self.wall_sec, 4),
            "preprocessing_sec": round(self.preprocessing_sec, 4),
            "query_sec": round(self.query_sec, 4),
            "audit_sec": round(self.audit_sec, 4),
            "notes": self.notes,
            "events": [e.row() for e in self.events],
        }


# ---------------------------------------------------------------------------
class _Base:
    """Shared MILP plumbing: one immutable case, fresh model per query."""

    method_id = "abstract"

    def __init__(self, case: Case, policy: NumericalPolicy, ledger, *,
                 budget_sec: float = 300.0, per_call_sec: float = 30.0,
                 k_star: int | None = None, k_star_evidence: str = ""):
        self.case, self.policy, self.ledger = case, policy, ledger
        self.budget_sec, self.per_call_sec = budget_sec, per_call_sec
        self.k_star, self.k_star_evidence = k_star, k_star_evidence
        self._calls = 0

    # -- model construction ------------------------------------------------
    def _model(self, env: gp.Env, *, lock_cardinality: bool = True):
        m, v = build_lp(self.case, self.policy, env)
        z = {rid: m.addVar(vtype=GRB.BINARY, name=f"z_{rid}")
             for rid in self.case.counted}
        m.update()
        for rid in self.case.counted:
            lo, hi = self.case.off_bounds(rid)
            m.addGenConstrIndicator(z[rid], False, v[rid], GRB.LESS_EQUAL, hi)
            m.addGenConstrIndicator(z[rid], False, v[rid], GRB.GREATER_EQUAL, lo)
        if lock_cardinality:
            if self.k_star is None:
                raise ValueError("cardinality lock requested without a k*")
            m.addConstr(gp.quicksum(z.values()) == self.k_star, name="CARD")
        m.update()
        return m, v, z

    def _solve(self, m: gp.Model, stage: str, kind: str,
               remaining: float) -> tuple[str, float]:
        tl = min(self.per_call_sec, max(0.0, remaining))
        t0 = time.time()
        with self.ledger.call(stage=stage, kind=kind,
                              detail={"case": self.case.case_id,
                                      "method": self.method_id}) as rec:
            self.policy.apply(m, tl)
            m.optimize()
            st = STATUS.get(m.Status, f"gurobi_{m.Status}")
            rec.done(status=st, runtime_sec=time.time() - t0,
                     objective=(float(m.ObjVal) if m.SolCount > 0 else None))
        self._calls += 1
        return st, time.time() - t0

    def _harvest(self, v, z) -> tuple[frozenset[str], frozenset[str], dict]:
        """Every validated participating member of one witness, not only the
        component that was queried."""
        flux = {r: float(var.X) for r, var in v.items()}
        bits = frozenset(j for j in self.case.counted if z[j].X > 0.5)
        active = frozenset(
            j for j in self.case.counted
            if self.case.is_active(j, flux[j], self.policy.activity_eps))
        return bits, active, flux


# ---------------------------------------------------------------------------
class WholeUniverseBound(_Base):
    """The cost-free informativeness reference.  J itself is a sound A_plus."""

    method_id = "ref.whole_universe_bound"

    def run(self) -> ComparatorResult:
        t0 = time.time()
        J = frozenset(self.case.counted)
        ev = Event(elapsed=0.0, a_minus=frozenset(), a_plus=J,
                   support_count=None, solver_calls=0,
                   evidence_state="valid_bounded",
                   evidence_source="J is a superset of every support by definition")
        return ComparatorResult(
            method_id=self.method_id, case_id=self.case.case_id, events=[ev],
            a_minus=frozenset(), a_plus=J, k_star=self.k_star,
            k_star_evidence="not established by this method",
            supports=[], family_closed=False, union_closed=False,
            union_closure_time=None, family_closure_time=None,
            terminal_state="valid_bounded", solver_calls=0,
            wall_sec=time.time() - t0,
            notes=["zero solver calls; sound but uninformative by construction"])


# ---------------------------------------------------------------------------
class Enumeration(_Base):
    """No-good-cut enumeration of the minimum-cardinality support family."""

    method_id = "ref.enumeration"

    def run(self) -> ComparatorResult:
        t0 = time.time()
        env = gp.Env(params={"OutputFlag": 0})
        events: list[Event] = []
        supports: list[frozenset[str]] = []
        a_minus: frozenset[str] = frozenset()
        J = frozenset(self.case.counted)
        closed = False
        terminal = "unresolved"
        notes: list[str] = []
        q_sec = 0.0
        try:
            m, v, z = self._model(env)
            while True:
                if time.time() - t0 > self.budget_sec:
                    terminal = "budget"
                    notes.append("wall budget reached before exhaustion; the "
                                 "remaining family is NOT excluded")
                    break
                # an objective is not needed: any feasible point is a new support
                m.setObjective(0.0, GRB.MINIMIZE)
                st, dt = self._solve(m, "enumeration", "milp",
                                     self.budget_sec - (time.time() - t0))
                q_sec += dt
                if st == "infeasible":
                    closed = True
                    terminal = "complete_family"
                    events.append(Event(
                        time.time() - t0, a_minus, a_minus, len(supports),
                        self._calls, "complete_family",
                        "the cardinality-locked problem became infeasible after "
                        "excluding every found support: exhaustion proof"))
                    break
                if m.SolCount == 0:
                    terminal = ("time_limit" if st == "time_limit" else st)
                    notes.append(f"stopped with no incumbent: {st}")
                    break
                bits, active, _ = self._harvest(v, z)
                if bits in supports:
                    notes.append("a duplicate support was returned; the "
                                 "no-good cut did not bind")
                    terminal = "invalid"
                    break
                supports.append(bits)
                a_minus = a_minus | active
                events.append(Event(
                    time.time() - t0, a_minus,
                    (a_minus if closed else J), len(supports), self._calls,
                    "witness_accepted",
                    f"support #{len(supports)} accepted, {len(active)} members "
                    f"validated by activity"))
                # exclude exactly this support
                m.addConstr(
                    gp.quicksum(z[j] for j in bits)
                    - gp.quicksum(z[j] for j in self.case.counted if j not in bits)
                    <= len(bits) - 1, name=f"nogood_{len(supports)}")
                m.update()
            m.dispose()
        finally:
            env.dispose()
        a_plus = a_minus if closed else J
        return ComparatorResult(
            method_id=self.method_id, case_id=self.case.case_id, events=events,
            a_minus=a_minus, a_plus=a_plus, k_star=self.k_star,
            k_star_evidence=self.k_star_evidence, supports=supports,
            family_closed=closed, union_closed=closed,
            union_closure_time=(events[-1].elapsed if closed and events else None),
            family_closure_time=(events[-1].elapsed if closed and events else None),
            terminal_state=terminal, solver_calls=self._calls,
            wall_sec=time.time() - t0, query_sec=q_sec, notes=notes)


# ---------------------------------------------------------------------------
class DirectMembership(_Base):
    """For each j, test z_j = 1 on the common family.

    Feasible -> j is established, AND every other validated active member of the
    same witness is established too.  Infeasible -> j is soundly excluded.
    """

    method_id = "ref.direct_membership"

    def run(self) -> ComparatorResult:
        t0 = time.time()
        env = gp.Env(params={"OutputFlag": 0})
        events: list[Event] = []
        a_minus: frozenset[str] = frozenset()
        excluded: set[str] = set()
        J = frozenset(self.case.counted)
        unresolved = set(self.case.counted)
        terminal = "unresolved"
        notes: list[str] = []
        q_sec = 0.0
        supports: list[frozenset[str]] = []
        try:
            for j in self.case.counted:
                if j in a_minus:
                    # already harvested from an earlier witness: no query needed
                    unresolved.discard(j)
                    continue
                if time.time() - t0 > self.budget_sec:
                    terminal = "budget"
                    notes.append("wall budget reached; remaining components stay "
                                 "unresolved, NOT excluded")
                    break
                m, v, z = self._model(env)
                m.addConstr(z[j] == 1, name=f"force_{j}")
                m.setObjective(0.0, GRB.MINIMIZE)
                st, dt = self._solve(m, "direct_membership", "milp",
                                     self.budget_sec - (time.time() - t0))
                q_sec += dt
                if st == "infeasible":
                    excluded.add(j)
                    unresolved.discard(j)
                    src = (f"z_{j}=1 with the cardinality locked at k* is "
                           f"infeasible: sound exclusion")
                    state = "excluded"
                elif m.SolCount > 0:
                    bits, active, _ = self._harvest(v, z)
                    supports.append(bits)
                    a_minus = a_minus | active
                    unresolved -= set(active)
                    src = (f"witness for z_{j}=1 validated {len(active)} members "
                           f"by activity")
                    state = "witness_accepted"
                else:
                    src = f"query for {j} returned {st}: unresolved"
                    state = "unresolved"
                    notes.append(src)
                m.dispose()
                a_plus = frozenset(J - excluded)
                events.append(Event(time.time() - t0, a_minus, a_plus,
                                    len(supports), self._calls, state, src))
            else:
                terminal = ("exact_union" if not unresolved else "valid_bounded")
        finally:
            env.dispose()
        a_plus = frozenset(J - excluded)
        union_closed = not (a_plus - a_minus)
        if union_closed:
            terminal = "exact_union"
        closure_t = next((e.elapsed for e in events
                          if not (e.a_plus - e.a_minus)), None)
        return ComparatorResult(
            method_id=self.method_id, case_id=self.case.case_id, events=events,
            a_minus=a_minus, a_plus=a_plus, k_star=self.k_star,
            k_star_evidence=self.k_star_evidence, supports=supports,
            family_closed=False, union_closed=union_closed,
            union_closure_time=closure_t, family_closure_time=None,
            terminal_state=terminal, solver_calls=self._calls,
            wall_sec=time.time() - t0, query_sec=q_sec,
            notes=notes + ["the family is not enumerated by this method; "
                           "only the union is decided"])


# ---------------------------------------------------------------------------
class BatchedDiscovery(_Base):
    """max sum(z_j for j in U) over the still-unresolved set U.

    A feasible witness adds every member it validates.  An objective bound
    strictly below 1 -- or accepted infeasibility of "at least one member of U"
    -- closes U.  Stagnation closes nothing.
    """

    method_id = "ref.batched_discovery"

    def run(self) -> ComparatorResult:
        t0 = time.time()
        env = gp.Env(params={"OutputFlag": 0})
        events: list[Event] = []
        a_minus: frozenset[str] = frozenset()
        J = frozenset(self.case.counted)
        U = set(self.case.counted)
        terminal = "unresolved"
        closed = False
        notes: list[str] = []
        q_sec = 0.0
        supports: list[frozenset[str]] = []
        try:
            while U:
                if time.time() - t0 > self.budget_sec:
                    terminal = "budget"
                    notes.append("wall budget reached; U is NOT closed")
                    break
                m, v, z = self._model(env)
                m.setObjective(gp.quicksum(z[j] for j in U), GRB.MAXIMIZE)
                st, dt = self._solve(m, "batched_discovery", "milp",
                                     self.budget_sec - (time.time() - t0))
                q_sec += dt
                if st == "infeasible":
                    closed = True
                    src = ("the cardinality-locked problem is infeasible: U is "
                           "closed by infeasibility")
                    state = "excluded"
                    U.clear()
                elif m.SolCount > 0 and float(m.ObjVal) >= 0.5:
                    bits, active, _ = self._harvest(v, z)
                    supports.append(bits)
                    gained = active - a_minus
                    a_minus = a_minus | active
                    U -= set(active)
                    src = (f"witness with {int(round(m.ObjVal))} member(s) of U; "
                           f"{len(gained)} newly validated")
                    state = "witness_accepted"
                    if not gained:
                        notes.append("a witness validated nothing new; this is "
                                     "stagnation and closes nothing")
                        # a query that gains nothing cannot be repeated forever
                        U.clear()
                        terminal = "stagnation"
                        break
                elif m.SolCount > 0 and float(m.ObjBound) < 0.5:
                    closed = True
                    src = (f"objective bound {m.ObjBound:.6g} < 1 proves no "
                           f"member of U participates: U is closed")
                    state = "excluded"
                    U.clear()
                elif m.SolCount == 0 and st == "optimal":
                    closed = True
                    src = "no member of U can participate"
                    state = "excluded"
                    U.clear()
                else:
                    src = f"query returned {st} with bound {getattr(m,'ObjBound','?')}: unresolved"
                    state = "unresolved"
                    notes.append(src)
                    m.dispose()
                    events.append(Event(time.time() - t0, a_minus,
                                        frozenset(a_minus | U), len(supports),
                                        self._calls, state, src))
                    break
                m.dispose()
                a_plus = frozenset(a_minus | U)
                events.append(Event(time.time() - t0, a_minus, a_plus,
                                    len(supports), self._calls, state, src))
        finally:
            env.dispose()
        a_plus = frozenset(a_minus | U)
        union_closed = closed and not U
        if union_closed:
            terminal = "exact_union"
        closure_t = next((e.elapsed for e in events
                          if not (e.a_plus - e.a_minus)), None)
        return ComparatorResult(
            method_id=self.method_id, case_id=self.case.case_id, events=events,
            a_minus=a_minus, a_plus=a_plus, k_star=self.k_star,
            k_star_evidence=self.k_star_evidence, supports=supports,
            family_closed=False, union_closed=union_closed,
            union_closure_time=closure_t, family_closure_time=None,
            terminal_state=terminal, solver_calls=self._calls,
            wall_sec=time.time() - t0, query_sec=q_sec, notes=notes)


COMPARATORS: dict[str, type[_Base]] = {
    c.method_id: c for c in
    (Enumeration, DirectMembership, BatchedDiscovery, WholeUniverseBound)
}
