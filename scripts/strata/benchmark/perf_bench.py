"""Shared benchmark adapter: apply a numerical policy, read back what stuck,
and collect one endpoint's evidence identically in every arm.

This is deliberately NOT a new solver abstraction. It does three things:

* applies a frozen profile to a native model AFTER construction/deserialisation
  and BEFORE optimisation, in whichever process owns that model;
* reads the policy back OFF THAT MODEL, not off the config object that was
  supposed to have set it, and refuses to accept a timing whose consequential
  parameters do not match;
* returns the same evidence fields on both sides of a comparison, so that one
  arm cannot be timed while materialising more than the other.

Gurobi's `getParamInfo` returns `(name, type, current, min, max, default)`.
Index 3 is the MINIMUM, not the default; reading it as the default is how a
"1e-9 default" appears where Gurobi actually defaults to 1e-6.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from typing import Any

#: Parameters whose value changes what the solver is allowed to do or how hard
#: it must work. A timing is not accepted as matched unless these agree.
CONSEQUENTIAL = (
    "Method", "Presolve", "Threads", "Seed", "FeasibilityTol", "OptimalityTol",
    "IntFeasTol", "MIPGap", "MIPGapAbs", "MIPFocus", "Heuristics", "Cuts",
    "Symmetry", "NumericFocus", "ScaleFlag", "ObjScale", "LPWarmStart",
    "Crossover", "BarConvTol", "TimeLimit", "WorkLimit", "NodeLimit",
    "IterationLimit", "SolutionLimit", "Cutoff", "BestObjStop", "BestBdStop",
)

#: Reported in the snapshot for completeness even though they do not steer the
#: search: output, file paths, memory behaviour.
CONTEXT_PARAMS = ("OutputFlag", "LogToConsole", "NodefileStart", "MemLimit",
                  "SoftMemLimit", "Aggregate", "AggFill", "PreDual")

_BASE = {
    "Method": -1, "Presolve": -1, "Threads": 1,
    "FeasibilityTol": 1e-6, "OptimalityTol": 1e-6, "IntFeasTol": 1e-6,
    "MIPGap": 1e-6, "MIPGapAbs": 1e-8, "MIPFocus": 0,
    "Heuristics": 0.05, "Cuts": -1, "Symmetry": -1, "NumericFocus": 0,
}

#: SHARED_N_BASE with presolve switched off, for the integer arms.
#:
#: Added 2026-09-11, after a two-route parity check caught Gurobi's presolve
#: returning a WRONG optimum carrying a matching bound on the PUB_SC
#: thermodynamic MILP: status OPTIMAL, MIPGap exactly 0.0, ObjBound equal to
#: the incumbent, at -0.0, where the same model with Presolve=0 proves
#: 0.09911020067418676. Nothing in the status, the gap or the bound reveals it,
#: so it is not detectable by reading a single run's evidence -- only by
#: solving twice. PUB_EC and PUB_HS agree under both settings, so exactly one
#: of the three cases was affected, and it is the one whose source arrived
#: last. Applied to BOTH frameworks, so the arms stay matched; the continuous
#: arms keep N_BASE, where no disagreement was found.
#: See results/strata/benchmark/publication_panel/registry/presolve_parity.json.
PROFILES: dict[str, dict[str, Any]] = {
    "N_BASE": dict(_BASE),
    "N_BASE_CERTIFIED": {**_BASE, "Presolve": 0},
    "N_TIGHT": {**_BASE, "FeasibilityTol": 1e-8, "OptimalityTol": 1e-8,
                "IntFeasTol": 1e-8, "MIPGap": 1e-8, "MIPGapAbs": 1e-10},
    "N_SEARCH": {**_BASE, "MIPFocus": 1},
}

#: Frozen audit allowances. Declared before any outcome is seen.
AUDIT = {
    "N_BASE": {"row_abs": 1e-6, "row_scale": 1e-9, "int_abs": 1e-6,
               "atol": 1e-6, "rtol": 1e-6},
    "N_BASE_CERTIFIED": {"row_abs": 1e-6, "row_scale": 1e-9, "int_abs": 1e-6,
                         "atol": 1e-6, "rtol": 1e-6},
    "N_SEARCH": {"row_abs": 1e-6, "row_scale": 1e-9, "int_abs": 1e-6,
                 "atol": 1e-6, "rtol": 1e-6},
    "N_TIGHT": {"row_abs": 1e-8, "row_scale": 1e-11, "int_abs": 1e-8,
                "atol": 1e-8, "rtol": 1e-8},
}


class ProfileMismatch(RuntimeError):
    """A consequential parameter on the live model is not what was requested.

    Raised BEFORE the timing is accepted. A run that trips this is recorded as
    invalid rather than reported as a measurement.
    """


_DEFAULT_CACHE: dict | None = None


def pinned_defaults() -> dict:
    """Every consequential parameter at the installed backend's factory default.

    The profile table names the parameters the experiment varies. Everything
    else must still be EQUAL across arms, and "equal" cannot be assumed: a
    framework may set a consequential parameter of its own. STRATA's MILP config
    sets ScaleFlag=2 while cobra leaves it at -1, which is exactly the kind of
    silent asymmetry the pilot shipped. Pinning the whole set makes such a
    difference impossible rather than merely unlikely.
    """
    global _DEFAULT_CACHE
    if _DEFAULT_CACHE is not None:
        return dict(_DEFAULT_CACHE)
    import gurobipy as gp
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    m = gp.Model("defaults", env=env)
    out = {}
    for name in CONSEQUENTIAL:
        try:
            out[name] = m.getParamInfo(name)[-1]
        except Exception:
            pass
    m.dispose(); env.dispose()
    _DEFAULT_CACHE = out
    return dict(out)


def profile_settings(name: str, seed: int, time_limit_s: float) -> dict:
    p = pinned_defaults()
    p.update(PROFILES[name])
    p["Seed"] = int(seed)
    p["TimeLimit"] = float(time_limit_s)
    # An infinite default limit cannot be requested as a finite setting; drop
    # the ones that mean "no limit" so they are verified at their default.
    for k in ("WorkLimit", "NodeLimit", "IterationLimit", "SolutionLimit",
              "Cutoff", "BestObjStop", "BestBdStop", "ObjScale", "BarConvTol"):
        p.pop(k, None)
    return p


def apply_profile(gm, settings: dict) -> list[str]:
    """Apply on the live model. Returns the names that could not be set."""
    unsupported = []
    for k, v in settings.items():
        try:
            gm.setParam(k, v)
        except Exception:
            unsupported.append(k)
    gm.update()
    return unsupported


def snapshot(gm) -> dict:
    """Full supported-parameter snapshot with current-vs-default differences."""
    cur, nondefault, unsupported = {}, {}, []
    for name in tuple(CONSEQUENTIAL) + tuple(CONTEXT_PARAMS):
        try:
            info = gm.getParamInfo(name)
        except Exception:
            unsupported.append(name)
            continue
        value, default = info[2], info[-1]
        cur[name] = value
        if value != default:
            nondefault[name] = {"value": value, "default": default,
                                "type": str(info[1])}
    digest = hashlib.sha256(
        json.dumps({k: cur[k] for k in sorted(cur)},
                   sort_keys=True, default=str).encode()).hexdigest()[:16]
    return {"current": cur, "nondefault_vs_pinned_default": nondefault,
            "unsupported_or_inapplicable": unsupported,
            "profile_digest": digest}


def verify(gm, settings: dict, *, where: str = "") -> dict:
    """Confirm the consequential subset on the LIVE model matches the request.

    Raises :class:`ProfileMismatch` rather than letting a mismatched arm be
    timed. Returns the snapshot so the check itself is on the record.
    """
    snap = snapshot(gm)
    bad = []
    for k, want in settings.items():
        if k not in CONSEQUENTIAL:
            continue
        got = snap["current"].get(k)
        if got is None:
            bad.append(f"{k}: not readable")
            continue
        if isinstance(want, float):
            if not math.isclose(float(got), want, rel_tol=1e-12, abs_tol=0.0):
                bad.append(f"{k}: requested {want!r}, live {got!r}")
        elif int(got) != int(want):
            bad.append(f"{k}: requested {want!r}, live {got!r}")
    if bad:
        raise ProfileMismatch(f"{where}: " + "; ".join(bad))
    return snap


# --------------------------------------------------------------------------- #
# E_ENDPOINT -- one endpoint, same fields on both sides
# --------------------------------------------------------------------------- #

def solve_endpoint(gm, var_name: str, sense: str, *, is_milp: bool,
                   collect_assignment: bool = True) -> dict:
    """Solve one endpoint on an already-configured live model.

    The same fields are collected regardless of framework: status, termination,
    incumbent, bound, gap, runtime, work and the full primal assignment. A
    timeout is `unresolved` for a requested optimal endpoint even when a usable
    primal exists -- that primal is reported separately, never as the endpoint.
    """
    import gurobipy as gp
    from gurobipy import GRB

    var = gm.getVarByName(var_name)
    if var is None:
        return {"variable": var_name, "sense": sense, "resolved": False,
                "outcome": "variable_not_found", "value": None}

    gm.setObjective(gp.LinExpr(var),
                    GRB.MINIMIZE if sense == "min" else GRB.MAXIMIZE)
    gm.update()
    t0 = time.monotonic()
    gm.optimize()
    wall = time.monotonic() - t0

    st = int(gm.Status)
    names = {GRB.OPTIMAL: "optimal", GRB.INFEASIBLE: "infeasible",
             GRB.UNBOUNDED: "unbounded", GRB.INF_OR_UNBD: "inf_or_unbounded",
             GRB.TIME_LIMIT: "time_limit", GRB.INTERRUPTED: "interrupted",
             GRB.SUBOPTIMAL: "suboptimal", GRB.NUMERIC: "numeric_trouble",
             GRB.WORK_LIMIT: "work_limit", GRB.NODE_LIMIT: "node_limit"}
    term = names.get(st, f"status_{st}")

    def attr(name):
        try:
            return getattr(gm, name)
        except Exception:
            return None

    has_primal = (attr("SolCount") or 0) > 0
    incumbent = attr("ObjVal") if has_primal else None
    bound = attr("ObjBound") if is_milp else None
    boundc = attr("ObjBoundC") if is_milp else None
    if not is_milp and st == GRB.OPTIMAL:
        # For an LP at optimality the objective IS the bound; recording it as a
        # separate "bound" would fabricate independent evidence, so it is left
        # explicitly unavailable and the dual witness is what carries the proof.
        bound = None

    gap_rel = attr("MIPGap") if is_milp else None
    gap_abs = (None if (incumbent is None or bound is None)
               else abs(incumbent - bound))

    rec = {
        "variable": var_name, "sense": sense,
        "status_code": st, "termination": term,
        "resolved": st == GRB.OPTIMAL,
        "outcome": ("qualified_optimum" if st == GRB.OPTIMAL else
                    "unresolved_time_limit" if st == GRB.TIME_LIMIT else
                    "infeasible" if st == GRB.INFEASIBLE else
                    "unbounded" if st in (GRB.UNBOUNDED, GRB.INF_OR_UNBD) else
                    "unresolved_other"),
        "value": incumbent if st == GRB.OPTIMAL else None,
        "primal_if_unresolved": incumbent if st != GRB.OPTIMAL else None,
        "bound": bound, "bound_continuous": boundc,
        "gap_relative": gap_rel, "gap_absolute": gap_abs,
        "solver_runtime_s": attr("Runtime"), "wall_s": wall,
        "work_units": attr("Work"), "iterations": attr("IterCount"),
        "nodes": attr("NodeCount"), "sol_count": attr("SolCount"),
        "is_milp": is_milp,
    }
    if not is_milp:
        # LP proof evidence: a dual witness where the interface supplies one.
        try:
            rec["dual_available"] = gm.Pi is not None
            rec["kappa"] = attr("KappaExact") or attr("Kappa")
        except Exception:
            rec["dual_available"] = False
    if collect_assignment and has_primal:
        try:
            rec["assignment"] = list(gm.getAttr("X", gm.getVars()))
            if not is_milp:
                rec["duals"] = list(gm.getAttr("Pi", gm.getConstrs()))
        except Exception:
            rec["assignment"] = None
    return rec


def agreement_ok(a: float | None, b: float | None, audit: dict) -> bool:
    if a is None or b is None:
        return False
    tol = audit["atol"] + audit["rtol"] * max(1.0, abs(a), abs(b))
    return abs(a - b) <= tol
