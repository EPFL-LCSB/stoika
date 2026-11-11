#!/usr/bin/env python
"""Independent reference implementations and the inner/outer-bound checker.

Nothing in this module calls a CENSUS strategy.  It builds its own Gurobi
models from a plain stoichiometric description, so a disagreement between this
module and a CENSUS arm is evidence about CENSUS, not a tautology.  The
numerical backend is shared with CENSUS (Gurobi); that is *algorithmic*
independence, not an independent solver proof, and is disclosed as such.

Two references are provided:

``SubsetReference``
    Brute-force enumeration of subsets of J.  A subset S is *achievable* when
    the case is feasible with every counted component outside S switched off.
    Scanning cardinalities upward gives k*, and the achievable subsets at
    cardinality k* are exactly F0 (proof in SUPPORT_CONTRACT.md).  Pure LP.

``CardinalityMILP``
    A direct minimum-cardinality MILP on the same description, used only as a
    second independent route for k* and for single-member membership queries.

Both are bounded by a :class:`~census_ledger.CensusLedger`.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from dataclasses import dataclass, field
from typing import Any, Iterable, Mapping, Sequence

import gurobipy as gp
from gurobipy import GRB


# ---------------------------------------------------------------------------
# numerical policy
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class NumericalPolicy:
    """The pinned numerical settings for this phase.

    These are a *qualification configuration*, not a soundness theorem: they
    are frozen before the biological run and read back from every native model
    that is actually solved.
    """
    feasibility_tol: float = 1e-9
    optimality_tol: float = 1e-9
    integrality_tol: float = 1e-9
    mip_gap: float = 0.0
    mip_gap_abs: float = 0.0
    threads: int = 1
    seed: int = 0
    presolve: int = 0        # see the presolve-parity note in SUPPORT_CONTRACT.md
    numeric_focus: int = 0
    activity_eps: float = 1e-7   # |v_j| below this is NOT counted as activity
    output_flag: int = 0

    def apply(self, model: gp.Model, time_limit: float) -> None:
        model.Params.FeasibilityTol = self.feasibility_tol
        model.Params.OptimalityTol = self.optimality_tol
        model.Params.IntFeasTol = self.integrality_tol
        model.Params.MIPGap = self.mip_gap
        model.Params.MIPGapAbs = self.mip_gap_abs
        model.Params.Threads = self.threads
        model.Params.Seed = self.seed
        model.Params.Presolve = self.presolve
        model.Params.NumericFocus = self.numeric_focus
        model.Params.OutputFlag = self.output_flag
        model.Params.TimeLimit = max(0.0, time_limit)

    def read_back(self, model: gp.Model) -> dict[str, Any]:
        """What the native model actually holds, not what we asked for."""
        return {
            "FeasibilityTol": model.Params.FeasibilityTol,
            "OptimalityTol": model.Params.OptimalityTol,
            "IntFeasTol": model.Params.IntFeasTol,
            "MIPGap": model.Params.MIPGap,
            "MIPGapAbs": model.Params.MIPGapAbs,
            "Threads": model.Params.Threads,
            "Seed": model.Params.Seed,
            "Presolve": model.Params.Presolve,
            "NumericFocus": model.Params.NumericFocus,
            "TimeLimit": model.Params.TimeLimit,
        }

    def to_dict(self) -> dict[str, Any]:
        return {k: getattr(self, k) for k in self.__dataclass_fields__}


STATUS = {
    GRB.OPTIMAL: "optimal", GRB.INFEASIBLE: "infeasible",
    GRB.INF_OR_UNBD: "infeasible_or_unbounded", GRB.UNBOUNDED: "unbounded",
    GRB.TIME_LIMIT: "time_limit", GRB.INTERRUPTED: "interrupted",
    GRB.SUBOPTIMAL: "suboptimal", GRB.NUMERIC: "numeric",
    GRB.ITERATION_LIMIT: "iteration_limit", GRB.NODE_LIMIT: "node_limit",
    GRB.CUTOFF: "cutoff", GRB.SOLUTION_LIMIT: "solution_limit",
    GRB.LOADED: "loaded",
}


# ---------------------------------------------------------------------------
# case description
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Case:
    """One declared case theta with its counted universe J."""
    case_id: str
    reactions: Mapping[str, tuple[Mapping[str, float], float, float]]
    counted: tuple[str, ...]
    requirement: tuple[str, float]
    counting_mode: str = "net_flux"   # 'net_flux' | 'uptake'

    @property
    def metabolites(self) -> list[str]:
        seen: list[str] = []
        for stoich, _, _ in self.reactions.values():
            for m in stoich:
                if m not in seen:
                    seen.append(m)
        return seen

    def off_bounds(self, rid: str) -> tuple[float, float]:
        """Bounds that switch a counted component OFF.

        ``net_flux``  -- the component carries no flux at all.
        ``uptake``    -- uptake is disabled, the declared secretion capacity of
                         the same exchange channel is untouched.
        """
        _, lb, ub = self.reactions[rid]
        if self.counting_mode == "uptake":
            return (0.0, ub)
        return (0.0, 0.0)

    def is_active(self, rid: str, v: float, eps: float) -> bool:
        if self.counting_mode == "uptake":
            return v < -eps          # negative exchange flux == uptake
        return abs(v) > eps


def build_lp(case: Case, policy: NumericalPolicy, env: gp.Env,
             *, disabled: Iterable[str] = ()) -> tuple[gp.Model, dict[str, gp.Var]]:
    m = gp.Model(case.case_id, env=env)
    disabled = set(disabled)
    v: dict[str, gp.Var] = {}
    for rid, (_, lb, ub) in case.reactions.items():
        if rid in disabled:
            lb, ub = case.off_bounds(rid)
        v[rid] = m.addVar(lb=lb, ub=ub, name=rid)
    m.update()
    rows: dict[str, gp.LinExpr] = {}
    for rid, (stoich, _, _) in case.reactions.items():
        for met, coef in stoich.items():
            rows.setdefault(met, gp.LinExpr()).add(v[rid], coef)
    for met, expr in rows.items():
        m.addConstr(expr == 0.0, name=f"mb_{met}")
    obj_id, level = case.requirement
    m.addConstr(v[obj_id] >= level, name="requirement")
    m.setObjective(0.0, GRB.MINIMIZE)
    m.update()
    return m, v


# ---------------------------------------------------------------------------
# the subset reference
# ---------------------------------------------------------------------------
@dataclass
class SubsetDecision:
    subset: frozenset[str]
    state: str                       # feasible | infeasible | unresolved
    solver_status: str
    runtime_sec: float
    witness: dict[str, float] | None = None
    observed_support: frozenset[str] | None = None
    note: str = ""


@dataclass
class SubsetReferenceResult:
    case_id: str
    n_counted: int
    cardinalities_closed: list[int]
    k_star: int | None
    k_star_evidence: str
    family: list[frozenset[str]]
    union: frozenset[str] | None
    decisions: list[SubsetDecision]
    unresolved: list[frozenset[str]]
    completeness_scope: str
    feasible_case: bool
    calls: int
    wall_sec: float

    def to_json(self) -> dict[str, Any]:
        return {
            "case_id": self.case_id, "n_counted": self.n_counted,
            "cardinalities_closed": self.cardinalities_closed,
            "k_star": self.k_star, "k_star_evidence": self.k_star_evidence,
            "family_size": len(self.family),
            "family": [sorted(s) for s in self.family],
            "union": sorted(self.union) if self.union is not None else None,
            "union_size": len(self.union) if self.union is not None else None,
            "n_unresolved_subsets": len(self.unresolved),
            "unresolved": [sorted(s) for s in self.unresolved],
            "completeness_scope": self.completeness_scope,
            "feasible_case": self.feasible_case,
            "calls": self.calls, "wall_sec": round(self.wall_sec, 3),
            "decisions": [
                {"subset": sorted(d.subset), "state": d.state,
                 "solver_status": d.solver_status,
                 "runtime_sec": round(d.runtime_sec, 4),
                 "observed_support": (sorted(d.observed_support)
                                      if d.observed_support is not None else None),
                 "note": d.note}
                for d in self.decisions
            ],
        }


class SubsetReference:
    """Brute-force subset enumeration -- the independent truth for small J.

    ``reuse_model=True`` builds the LP once and only rewrites the bounds of the
    counted components between subsets.  Every counted bound is restored from
    the case description on each test, so no state can leak from one subset to
    the next; this is ordinary fair solver reuse, not a shortcut through the
    feasible set.  It matters on genome-scale cases, where rebuilding ~3000
    columns per subset dominates the solve.
    """

    def __init__(self, case: Case, policy: NumericalPolicy, ledger,
                 *, per_call_sec: float = 30.0, max_subset_tests: int = 4096,
                 wall_sec: float = 90 * 60, stage: str = "reference",
                 reuse_model: bool = False):
        self.case, self.policy, self.ledger = case, policy, ledger
        self.per_call_sec = per_call_sec
        self.max_subset_tests = max_subset_tests
        self.wall_sec = wall_sec
        self.stage = stage
        self.reuse_model = reuse_model
        self._cached: tuple[gp.Model, dict[str, gp.Var]] | None = None

    def _reusable(self, env: gp.Env):
        if self._cached is None:
            self._cached = build_lp(self.case, self.policy, env)
        return self._cached

    def _test(self, env: gp.Env, subset: frozenset[str],
              remaining_wall: float) -> SubsetDecision:
        J = set(self.case.counted)
        disabled = J - subset
        tl = min(self.per_call_sec, max(0.0, remaining_wall))
        t0 = time.time()
        with self.ledger.call(stage=self.stage, kind="lp",
                              detail={"case": self.case.case_id,
                                      "subset": sorted(subset)}) as rec:
            if self.reuse_model:
                m, v = self._reusable(env)
                # restore EVERY counted bound from the case, then switch off
                for rid in self.case.counted:
                    _, lb, ub = self.case.reactions[rid]
                    if rid in disabled:
                        lb, ub = self.case.off_bounds(rid)
                    v[rid].lb, v[rid].ub = lb, ub
                m.update()
            else:
                m, v = build_lp(self.case, self.policy, env, disabled=disabled)
            self.policy.apply(m, tl)
            m.optimize()
            st = STATUS.get(m.Status, f"gurobi_{m.Status}")
            dt = time.time() - t0
            witness = obs = None
            if m.Status == GRB.OPTIMAL and m.SolCount > 0:
                witness = {r: float(var.X) for r, var in v.items()}
                obs = frozenset(
                    r for r in self.case.counted
                    if self.case.is_active(r, witness[r], self.policy.activity_eps)
                )
                state = "feasible"
            elif m.Status == GRB.INFEASIBLE:
                state = "infeasible"
            else:
                state = "unresolved"
            rec.done(status=st, runtime_sec=dt,
                     objective=None, state=state)
            if not self.reuse_model:
                m.dispose()
        return SubsetDecision(subset=subset, state=state, solver_status=st,
                              runtime_sec=dt, witness=witness,
                              observed_support=obs)

    def run(self) -> SubsetReferenceResult:
        t_start = time.time()
        J = tuple(self.case.counted)
        n = len(J)
        decisions: list[SubsetDecision] = []
        unresolved: list[frozenset[str]] = []
        closed: list[int] = []
        k_star: int | None = None
        family: list[frozenset[str]] = []
        calls_used = 0
        env = gp.Env(params={"OutputFlag": 0})

        try:
            # cardinality 0 upward
            for k in range(0, n + 1):
                level_unresolved = 0
                level_feasible: list[frozenset[str]] = []
                combos = list(itertools.combinations(J, k))
                if calls_used + len(combos) > self.max_subset_tests:
                    break
                for combo in combos:
                    if time.time() - t_start > self.wall_sec:
                        break
                    d = self._test(env, frozenset(combo),
                                   self.wall_sec - (time.time() - t_start))
                    decisions.append(d)
                    calls_used += 1
                    if d.state == "feasible":
                        level_feasible.append(d.subset)
                    elif d.state == "unresolved":
                        unresolved.append(d.subset)
                        level_unresolved += 1
                tested = sum(1 for d in decisions if len(d.subset) == k)
                if tested == len(combos) and level_unresolved == 0:
                    closed.append(k)
                if level_feasible:
                    k_star = k
                    family = sorted(level_feasible, key=lambda s: sorted(s))
                    break
                if level_unresolved:
                    break
        finally:
            if self._cached is not None:
                self._cached[0].dispose()
                self._cached = None
            env.dispose()

        wall = time.time() - t_start
        feasible_case = k_star is not None
        if k_star is not None and all(c in closed for c in range(0, k_star + 1)):
            ev = (f"every subset of cardinality 0..{k_star} was decided; "
                  f"no subset below {k_star} is feasible and {len(family)} "
                  f"subsets at {k_star} are")
            scope = f"complete for cardinalities 0..{k_star} of {n} counted components"
        elif k_star is not None:
            ev = (f"a feasible subset of cardinality {k_star} was found, but "
                  f"{len(unresolved)} lower/equal subsets are unresolved; "
                  f"k* is an UPPER BOUND only")
            scope = "partial"
            k_star = None if unresolved else k_star
        else:
            ev = ("no feasible subset was found within the tested cardinalities; "
                  "the case is infeasible over the tested scope or unresolved")
            scope = (f"cardinalities {sorted(set(len(d.subset) for d in decisions))} "
                     f"tested")

        union = frozenset().union(*family) if family else (
            frozenset() if (k_star == 0) else None)
        if family:
            union = frozenset().union(*family)
        elif k_star == 0:
            union = frozenset()

        return SubsetReferenceResult(
            case_id=self.case.case_id, n_counted=n, cardinalities_closed=closed,
            k_star=k_star, k_star_evidence=ev, family=family, union=union,
            decisions=decisions, unresolved=unresolved,
            completeness_scope=scope, feasible_case=feasible_case,
            calls=calls_used, wall_sec=wall)


# ---------------------------------------------------------------------------
# a second independent route: direct minimum-cardinality MILP
# ---------------------------------------------------------------------------
class CardinalityMILP:
    """min sum(z_j) s.t. the case is feasible and z_j = 0 forces j off.

    ``z_j = 0 -> component j off`` is imposed with an indicator constraint, not
    a big-M, so the encoding carries no scale-dependent slack.
    """

    def __init__(self, case: Case, policy: NumericalPolicy, ledger,
                 *, per_call_sec: float = 30.0, stage: str = "reference_milp"):
        self.case, self.policy, self.ledger = case, policy, ledger
        self.per_call_sec = per_call_sec
        self.stage = stage

    def _build(self, env: gp.Env) -> tuple[gp.Model, dict[str, gp.Var], dict[str, gp.Var]]:
        m, v = build_lp(self.case, self.policy, env)
        z: dict[str, gp.Var] = {}
        for rid in self.case.counted:
            z[rid] = m.addVar(vtype=GRB.BINARY, name=f"z_{rid}")
        m.update()
        for rid in self.case.counted:
            off_lb, off_ub = self.case.off_bounds(rid)
            m.addGenConstrIndicator(z[rid], False, v[rid], GRB.LESS_EQUAL, off_ub,
                                    name=f"ind_ub_{rid}")
            m.addGenConstrIndicator(z[rid], False, v[rid], GRB.GREATER_EQUAL, off_lb,
                                    name=f"ind_lb_{rid}")
        m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
        m.update()
        return m, v, z

    def solve(self, *, force_member: str | None = None,
              forbid_supports: Sequence[frozenset[str]] = (),
              time_limit: float | None = None) -> dict[str, Any]:
        env = gp.Env(params={"OutputFlag": 0})
        t0 = time.time()
        try:
            with self.ledger.call(
                stage=self.stage, kind="milp",
                detail={"case": self.case.case_id, "force_member": force_member,
                        "n_cuts": len(forbid_supports)}) as rec:
                m, v, z = self._build(env)
                if force_member is not None:
                    m.addConstr(z[force_member] == 1, name="force_member")
                for k, S in enumerate(forbid_supports):
                    # no-good cut: exclude exactly this support
                    m.addConstr(
                        gp.quicksum(z[j] for j in S)
                        - gp.quicksum(z[j] for j in self.case.counted if j not in S)
                        <= len(S) - 1, name=f"nogood_{k}")
                self.policy.apply(m, time_limit or self.per_call_sec)
                readback = self.policy.read_back(m)
                m.optimize()
                st = STATUS.get(m.Status, f"gurobi_{m.Status}")
                out: dict[str, Any] = {
                    "status": st, "runtime_sec": time.time() - t0,
                    "param_readback": readback,
                    "n_binaries": len(z),
                }
                if m.SolCount > 0:
                    flux = {r: float(var.X) for r, var in v.items()}
                    bits = frozenset(j for j in self.case.counted if z[j].X > 0.5)
                    active = frozenset(
                        j for j in self.case.counted
                        if self.case.is_active(j, flux[j], self.policy.activity_eps))
                    out.update({
                        "objective": float(m.ObjVal),
                        "bound": float(m.ObjBound),
                        "bits": sorted(bits), "active": sorted(active),
                        "bits_without_activity": sorted(bits - active),
                        "active_without_bit": sorted(active - bits),
                        "witness": flux,
                        "requirement_value": flux[self.case.requirement[0]],
                    })
                rec.done(status=st, runtime_sec=out["runtime_sec"],
                         objective=out.get("objective"))
                m.dispose()
        finally:
            env.dispose()
        return out


# ---------------------------------------------------------------------------
# the inner/outer-bound checker
# ---------------------------------------------------------------------------
@dataclass
class BoundVerdict:
    valid: bool
    violations: list[str]
    missed_true_members: list[str]
    false_established_members: list[str]
    conservative_excess: list[str]
    d_union: list[str]

    def to_json(self) -> dict[str, Any]:
        return {
            "valid": self.valid, "violations": self.violations,
            "missed_true_members": self.missed_true_members,
            "n_missed_true_members": len(self.missed_true_members),
            "false_established_members": self.false_established_members,
            "n_false_established_members": len(self.false_established_members),
            "conservative_excess": self.conservative_excess,
            "n_conservative_excess": len(self.conservative_excess),
            "d_union": self.d_union, "n_d_union": len(self.d_union),
        }


def check_bounds(a_minus: Iterable[str], a_plus: Iterable[str],
                 a_star: Iterable[str]) -> BoundVerdict:
    """Verify ``A_minus subset A* subset A_plus`` against an exact reference.

    ``D_union = A_plus \\ A_minus`` is the *unresolved* set and is NOT the same
    quantity as the conservative excess ``A_plus \\ A*``.
    """
    am, ap, st = set(a_minus), set(a_plus), set(a_star)
    viol: list[str] = []
    false_est = sorted(am - st)
    missed = sorted(st - am)
    if false_est:
        viol.append(f"A_minus claims {len(false_est)} non-member(s): "
                    f"{false_est[:8]}")
    if not st <= ap:
        viol.append(f"A_plus omits {len(sorted(st - ap))} true member(s): "
                    f"{sorted(st - ap)[:8]}")
    if not am <= ap:
        viol.append("A_minus is not contained in A_plus")
    return BoundVerdict(
        valid=not viol, violations=viol,
        missed_true_members=missed,
        false_established_members=false_est,
        conservative_excess=sorted(ap - st),
        d_union=sorted(ap - am),
    )
