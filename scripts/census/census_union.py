#!/usr/bin/env python
"""Direct union queries on a fixed, two-way net-flux activity formulation.

This qualification harness uses the same Case data as the old references but
builds its own activity formulation. A counted reaction is either exactly off
or carries at least epsilon in one direction. Reversible net flux counts once.
No secondary flux objective, obligatory-core classification, or support cuts
are used by the four direct methods. Solver certificates are numerical, not
exact-arithmetic proofs. Every native optimization consumes the phase ledger.
"""
from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
import math
import time

import gurobipy as gp
from gurobipy import GRB

from census_reference import Case, NumericalPolicy, STATUS, build_lp
from stoika.analysis.parsimony.reaction_activity.coverage_proof import (
    zero_unseen_coverage_proven,
)

METHODS = ("membership", "expansion", "max_coverage", "hybrid", "enumeration")


def case_record(case: Case) -> dict:
    data = asdict(case)
    data["sha256"] = hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()
    return data


def audit_witness(case: Case, policy: NumericalPolicy, flux: dict, activity: dict,
                  *, k_star: int | None = None, slack: int = 0) -> dict:
    """Independent primal audit of the declared case and two-way activity.

    Validate the whole flux vector, including background reactions, instead of
    checking only the reaction queried. The acceptance margin is reported and
    must stay well below the activity floor.
    """
    tol = 10 * policy.feasibility_tol
    failures = []
    if set(flux) != set(case.reactions) or set(activity) != set(case.counted):
        return {"valid": False, "failures": ["incomplete primal vector"]}
    if not all(math.isfinite(x) for x in (*flux.values(), *activity.values())):
        return {"valid": False, "failures": ["nonfinite primal vector"]}
    support = {j for j, z in activity.items() if z > 0.5}
    integrality = max((abs(z - round(z)) for z in activity.values()), default=0.)
    if integrality > 10 * policy.integrality_tol or any(
            z < -tol or z > 1 + tol for z in activity.values()):
        failures.append("invalid activity binary")
    rows = {}
    bound_error = 0.
    for rid, (stoich, lb, ub) in case.reactions.items():
        bound_error = max(bound_error, lb - flux[rid], flux[rid] - ub)
        for met, coef in stoich.items():
            rows[met] = rows.get(met, 0.) + coef * flux[rid]
    balance = max((abs(x) for x in rows.values()), default=0.)
    task_error = max(0., case.requirement[1] - flux[case.requirement[0]])
    off_error = max((abs(flux[j]) for j in case.counted if j not in support), default=0.)
    on_min = min((abs(flux[j]) for j in support), default=None)
    if max(bound_error, balance, task_error, off_error) > tol:
        failures.append("flux feasibility or inactive-flux violation")
    if on_min is not None and on_min < policy.activity_eps - tol:
        failures.append("active bit without activity-floor flux")
    if k_star is not None and not k_star <= len(support) <= k_star + slack:
        failures.append("support outside cardinality window")
    return {"valid": not failures, "failures": failures, "support": sorted(support),
            "balance_max": balance, "bound_violation_max": bound_error,
            "task_violation": task_error, "off_flux_max": off_error,
            "on_flux_min": on_min, "integrality_error_max": integrality,
            "audit_absolute_tolerance": tol}


def add_activity_layer(case, policy, m, v, *, k_star=None, slack=0):
    if case.counting_mode != "net_flux":
        raise ValueError("this union qualification currently supports net_flux only")
    if policy.activity_eps / policy.feasibility_tol < 100 * (1 - 1e-12):
        raise ValueError("activity floor must be separated from feasibility tolerance")
    z = m.addVars(case.counted, vtype=GRB.BINARY, name="active")
    for j in case.counted:
        lb, ub = case.reactions[j][1:]
        f = m.addVar(vtype=GRB.BINARY, ub=float(ub >= policy.activity_eps), name=f"f_{j}")
        b = m.addVar(vtype=GRB.BINARY, ub=float(lb <= -policy.activity_eps), name=f"b_{j}")
        m.addConstr(z[j] == f + b)
        m.addGenConstrIndicator(z[j], False, v[j] == 0.)
        m.addGenConstrIndicator(f, True, v[j] >= policy.activity_eps)
        m.addGenConstrIndicator(b, True, v[j] <= -policy.activity_eps)
    card = gp.quicksum(z.values())
    if k_star is not None:
        m.addConstr(card >= k_star, name="minimum_cardinality")
        m.addConstr(card <= k_star + slack, name="cardinality_slack")
    m.update()
    return m, v, z


def build_activity_model(case, policy, env, *, k_star=None, slack=0):
    m, v = build_lp(case, policy, env)
    return add_activity_layer(case, policy, m, v, k_star=k_star, slack=slack)


def _harvest_with_backend(case, policy, m, v, z, backend, *, k_star=None, slack=0):
    if backend is None:
        return harvest(case, policy, v, z, k_star=k_star, slack=slack)
    return backend.harvest(case, policy, m, v, z, k_star=k_star, slack=slack)


def solve_logged(m, policy, ledger, *, stage, case_id, limit, detail=None):
    t0 = time.perf_counter()
    with ledger.call(stage=stage, kind="milp", detail={"case": case_id, **(detail or {})}) as rec:
        policy.apply(m, limit)
        # No objective cutoff, reduced-status ambiguity, or heuristic stop.
        m.Params.DualReductions = 0
        m.optimize()
        status = STATUS.get(m.Status, f"gurobi_{m.Status}")
        obj = float(m.ObjVal) if m.SolCount else None
        try:
            bound = float(m.ObjBound)
            bound = bound if math.isfinite(bound) else None
        except (AttributeError, gp.GurobiError):
            bound = None
        rec.done(status=status, runtime_sec=float(m.Runtime), objective=obj,
                 best_bound=bound, native_settings=policy.read_back(m))
    return {"status": status, "objective": obj, "best_bound": bound,
            "native_sec": float(m.Runtime), "has_incumbent": bool(m.SolCount),
            "wall_sec": time.perf_counter() - t0}


def harvest(case, policy, v, z, *, k_star=None, slack=0):
    flux = {j: float(x.X) for j, x in v.items()}
    activity = {j: float(x.X) for j, x in z.items()}
    audit = audit_witness(case, policy, flux, activity, k_star=k_star, slack=slack)
    return {"support": audit.get("support", []), "flux": flux,
            "activity": activity, "audit": audit}


def prepare_family(case, policy, ledger, *, limit=30., backend=None):
    """Establish a feasible witness and k*, shared unchanged by all methods."""
    t0 = time.perf_counter()
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.start()
        builder = build_activity_model if backend is None else backend.build
        m, v, z = builder(case, policy, env)
        try:
            m.setObjective(gp.quicksum(z.values()), GRB.MINIMIZE)
            solve = solve_logged(m, policy, ledger, stage="union_k_star",
                                 case_id=case.case_id, limit=limit)
            out = {**solve, "k_star": None, "certified": False, "witness": None}
            if m.SolCount:
                w = _harvest_with_backend(case, policy, m, v, z, backend)
                k = len(w["support"])
                bound = solve["best_bound"]
                certified = (w["audit"]["valid"] and solve["status"] == "optimal"
                             and bound is not None and k - 1 + 1e-6 < bound <= k + 1e-6)
                out.update(k_star=k, certified=certified, witness=w)
            out["wall_sec"] = time.perf_counter() - t0
            return out
        finally:
            m.dispose()


def run_union(case, policy, ledger, prepared, *, method, slack=0,
              budget_sec=20., per_call_sec=5., call_cap=64, hybrid_batches=2, backend=None):
    """Compute witnessed/excluded sets, with every unresolved member retained."""
    if method not in METHODS or slack < 0:
        raise ValueError("unsupported method or slack")
    if not prepared["certified"]:
        raise ValueError("a certified k* is required for this qualification")
    t0 = time.perf_counter()
    J = set(case.counted)
    initial = prepared["witness"]
    initial_audit = (
        audit_witness(case, policy, initial["flux"], initial["activity"],
                      k_star=prepared["k_star"], slack=slack)
        if backend is None else backend.audit(case, policy, initial,
                                              k_star=prepared["k_star"], slack=slack)
    )
    if not initial_audit["valid"]:
        raise ValueError("shared initial witness failed revalidation")
    seen, absent = set(initial["support"]), set()
    witnesses = [initial]
    support_keys = {frozenset(seen)}
    queries, events = [], []
    family_closed = False
    attempted = set()
    terminal = "unresolved"
    closure_time = None
    def event(evidence):
        events.append({"elapsed_sec": time.perf_counter() - t0, "solver_calls": len(queries),
                       "seen": sorted(seen), "absent": sorted(absent),
                       "unresolved": sorted(J - seen - absent), "evidence": evidence})
    event("shared validated minimum witness")
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.start()
        builder = build_activity_model if backend is None else backend.build
        m, v, z = builder(case, policy, env, k_star=prepared["k_star"], slack=slack)
        try:
            if backend is not None:
                backend.warm_start(m, initial)
            for j in v:
                v[j].Start = initial["flux"][j]
            for j in z:
                z[j].Start = initial["activity"][j]
            def exclude_support(s):
                m.addConstr(gp.quicksum(1-z[j] if j in s else z[j] for j in case.counted) >= 1)
            if method == "enumeration":
                exclude_support(seen)
            while True:
                residual = J - seen - absent
                if not residual and method != "enumeration":
                    terminal = "union_closed"
                    closure_time = time.perf_counter() - t0
                    break
                remaining = budget_sec - (time.perf_counter() - t0)
                if remaining <= 0 or len(queries) >= call_cap:
                    terminal = "budget"
                    break
                mode = method
                if method == "hybrid":
                    mode = "max_coverage" if len(queries) < hybrid_batches else "membership"
                query_row = None
                target = None
                if mode == "membership":
                    candidates = sorted(residual - attempted)
                    if not candidates:
                        terminal = "unresolved_membership"
                        break
                    target = candidates[0]
                    attempted.add(target)
                    z[target].LB = 1.
                    m.setObjective(0., GRB.MINIMIZE)
                elif mode == "expansion":
                    query_row = m.addConstr(gp.quicksum(z[j] for j in residual) >= 1.)
                    m.setObjective(0., GRB.MINIMIZE)
                elif mode == "max_coverage":
                    m.setObjective(gp.quicksum(z[j] for j in residual), GRB.MAXIMIZE)
                else:
                    m.setObjective(0., GRB.MINIMIZE)
                q = solve_logged(m, policy, ledger, stage=f"union_{method}", case_id=case.case_id,
                                 limit=min(remaining, per_call_sec),
                                 detail={"mode": mode, "slack": slack, "target": target,
                                         "seed": policy.seed, "n_unseen": len(residual)})
                q.update(mode=mode, target=target, gain=[], certificate=None)
                queries.append(q)
                if q["status"] == "infeasible":
                    if mode == "membership":
                        absent.add(target)
                        q["certificate"] = "individual_membership_infeasible"
                    elif mode in {"expansion", "enumeration"}:
                        absent |= residual
                        q["certificate"] = "unseen_feasibility_infeasible" if mode == "expansion" else "family_exhausted"
                        family_closed = mode == "enumeration"
                    else:
                        # The unchanged family contains the initial witness.
                        terminal = "invalid_family_infeasibility"
                elif m.SolCount:
                    w = _harvest_with_backend(case, policy, m, v, z, backend,
                                              k_star=prepared["k_star"], slack=slack)
                    support = set(w["support"])
                    gain = support - seen
                    if (not w["audit"]["valid"] or support & absent
                            or (mode == "membership" and target not in support)
                            or (mode == "expansion" and not gain)):
                        q["rejected_witness"] = w
                        terminal = "invalid_witness"
                    else:
                        if frozenset(support) not in support_keys:
                            witnesses.append(w)
                            support_keys.add(frozenset(support))
                        seen |= support
                        q["gain"] = sorted(gain)
                        if mode == "enumeration":
                            exclude_support(support)
                if mode == "max_coverage" and not terminal.startswith("invalid"):
                    proved = zero_unseen_coverage_proven(status=q["status"], best_bound=q["best_bound"],
                                                        n_unseen=len(residual), sense="max_active")
                    if proved and q["gain"]:
                        terminal = "invalid_coverage_bound"
                    elif proved:
                        absent |= residual
                        q["certificate"] = "global_coverage_bound_below_one"
                    elif not q["gain"] and method != "hybrid":
                        terminal = "zero_gain_without_bound"
                if target is not None:
                    z[target].LB = 0.
                if query_row is not None:
                    m.remove(query_row)
                event(q["certificate"] or ("validated_witness" if q["gain"] else q["status"]))
                if terminal.startswith("invalid") or terminal == "zero_gain_without_bound":
                    break
                if family_closed:
                    terminal = "family_closed"
                    closure_time = time.perf_counter() - t0
                    break
                if (mode in {"expansion", "enumeration"} and not q["has_incumbent"]
                        and q["status"] != "infeasible"):
                    terminal = f"unresolved:{q['status']}"
                    break
        finally:
            m.dispose()
    unresolved = J - seen - absent
    closed = not unresolved and not terminal.startswith("invalid")
    if closed and closure_time is None:
        closure_time = time.perf_counter() - t0
    return {"case_id": case.case_id, "method": method, "slack": slack, "seed": policy.seed,
            "k_star": prepared["k_star"], "n_counted": len(J), "a_minus": sorted(seen),
            "a_plus": sorted(J - absent), "excluded": sorted(absent), "unresolved": sorted(unresolved),
            "union_closed": closed, "family_closed": family_closed, "terminal": terminal,
            "union_closure_sec": closure_time, "wall_sec": time.perf_counter() - t0,
            "native_sec": sum(q["native_sec"] for q in queries), "solver_calls": len(queries),
            "n_witnesses": len(witnesses), "witnesses": witnesses,
            "queries": queries, "events": events,
            "shared_preprocessing_sec": prepared["wall_sec"],
            "certificate_scope": ("fixed FBA family under declared numerical and activity policy"
                                  if backend is None else backend.certificate_scope)}
