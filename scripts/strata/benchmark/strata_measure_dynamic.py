#!/usr/bin/env python
"""One dynamic simulation, measured step by step.

The mirror image of the variability figure. There, 2N problems never talk to
each other and the only question is how much of that independence a framework
lets you spend. Here each step's problem is built from the PREVIOUS step's
solution -- the uptake bound follows the substrate concentration, which follows
the flux that was just computed -- so nothing can be run ahead and parallelism
is unavailable by construction.

That leaves exactly one lever: how cheaply the next problem can be reached from
the last. It is the reuse axis Figure 2 measures for a single change, applied
once per step for hundreds of steps, where a per-step overhead is multiplied by
the step count rather than paid once.

THREE PROBLEM CLASSES, because a sequential loop is where the class of the
problem matters most: an LP step warm-starts from the previous basis in a
handful of pivots, while an integer step may rebuild a search tree from
scratch every time. Asking "what does reuse buy" without separating them
averages two different machines.

    lp             continuous flux balance.
    milp_nothermo  the directionality binaries, zero Gibbs rows. The tier that
                   separates the cost of INTEGRALITY from the cost of
                   THERMODYNAMICS, which are otherwise confounded in any
                   FBA-versus-TFA comparison.
    milp           the full thermodynamic formulation (dynamic TFA).

Arms, all driving the SAME trajectory:

    cobra              the LP loop through COBRApy and optlang.
    strata_persistent  keep the native model; move one bound; re-solve.
    strata_rebuild     rebuild the problem from the model every step. The
                       control: the difference between these two IS what
                       persistence is worth, measured rather than asserted.
    strata_nothermo    the integer loop, persistent, no thermodynamics.
    strata_nothermo_rebuild   its rebuild control.
    pytfa_nothermo     the same integer loop through pyTFA's own model.
    strata_thermo      dynamic TFA on the native path.
    pytfa              dynamic TFA through pyTFA, to pair with strata_thermo.

Every arm takes the same initial condition, the same Michaelis-Menten uptake
law, the same fixed step, the same step count and the same stopping rule, and
records the whole trajectory. A faster simulation that walks a different path is
not the same simulation, so the trajectories are compared and not just the
clocks.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

SLUG = "publication_panel_v1"
CFG = ROOT / "configs/strata/benchmark/publication_panel"
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_dynamic"
REG = {r["case_id"]: r for r in
       json.loads((CFG / "publication_panel_registry.json").read_text())}

#: The simulation, declared once and identical on every arm.
#:
#: A fixed step and a fixed count, deliberately: an adaptive integrator would
#: let two arms take different numbers of steps over the same interval, and the
#: per-step cost -- the thing being measured -- would then be entangled with how
#: many steps each arm chose to take.
SIM = {
    "dt_hours": 0.05,
    "n_steps": 200,
    "substrate_mM_initial": 10.0,
    "biomass_gdw_per_L_initial": 0.01,
    "michaelis_constant_mM": 0.5,
    "integrator": "explicit Euler, fixed step",
    "stop_when": "substrate exhausted below 1e-9 mM, or the solve is not optimal",
}

#: The uptake reaction is the case's own Figure-2 bound target -- the largest
#: finite active carbon-bearing uptake strictly inside the model's open
#: envelope. A case with no such reaction gets no dynamic arm; no medium is
#: invented to create one.
def apply_medium(model, case_id: str) -> dict:
    """The declared physiological medium and the +/-100 clamp.

    The same omission that made Figure 4 describe a different organism from
    Figures 2 and 3: the dynamic arms loaded the raw canonical model, so a
    trajectory here would have started from +/-1000 bounds and whatever
    exchange set the file shipped with. Applied BEFORE any problem is built,
    because bounds are baked in at build time.
    """
    _arch = str(ROOT / "scripts/strata/benchmark")
    if _arch not in sys.path:
        sys.path.insert(0, _arch)
    import arch_medium as MED
    report = MED.apply_medium(model, case_id)
    return {"medium": report, "max_abs_bound": MED.MAX_ABS_BOUND,
            "exchange_fingerprint": MED.exchange_fingerprint(model)}


def substrate_of(case_id: str) -> tuple[str, float] | None:
    b = REG[case_id]["figure2_bound_intervention"]
    if b.get("state") != "selected":
        return None
    return b["reaction"], abs(float(b["old_bounds"][0]))


def michaelis_menten(conc: float, v_max: float) -> float:
    km = SIM["michaelis_constant_mM"]
    return v_max * conc / (km + conc) if conc > 0 else 0.0


def _integrate(state: dict, mu: float, uptake: float) -> None:
    """One explicit-Euler step, identical for every arm."""
    dt = SIM["dt_hours"]
    state["biomass"] += mu * state["biomass"] * dt
    # uptake is negative for consumption, so this decreases the substrate
    state["substrate"] = max(0.0, state["substrate"] + uptake * state["biomass"] * dt)
    state["t"] += dt


def run_cobra(case_id: str, thermo: bool) -> dict:
    import cobra

    rid, v_max = substrate_of(case_id)
    t0 = time.monotonic()
    m = cobra.io.load_json_model(str(ROOT / REG[case_id]["canonical_path"]))
    med = apply_medium(m, case_id)
    build_s = time.monotonic() - t0
    rxn = m.reactions.get_by_id(rid)

    state = {"t": 0.0, "biomass": SIM["biomass_gdw_per_L_initial"],
             "substrate": SIM["substrate_mM_initial"]}
    per_step, traj = [], []
    for _ in range(SIM["n_steps"]):
        t = time.monotonic()
        rxn.lower_bound = -michaelis_menten(state["substrate"], v_max)
        sol = m.optimize()
        per_step.append(time.monotonic() - t)
        if sol.status != "optimal":
            break
        mu, uptake = float(sol.objective_value), float(sol.fluxes[rid])
        traj.append([state["t"], state["biomass"], state["substrate"], mu])
        _integrate(state, mu, uptake)
        if state["substrate"] <= 1e-9:
            break
    return {"build_seconds": build_s, "per_step_seconds": per_step,
            "trajectory": traj, "substrate_reaction": rid, "v_max": v_max,
            "level": "lp", "declared_medium": med}


def _strata_problem(case_id: str, level: str):
    """Build the native problem once and hand back the live Gurobi model.

    Returns ``(gurobi_model, bound_handle, medium_report)``. The bound handle
    is what the loop moves each step, and it is NOT the same object at every
    level: ``signed_net`` gives one signed column per reaction, while the
    thermodynamic representations split it into F_/R_ and the uptake bound
    lives on the reverse column. Getting that wrong would move a bound that
    does not constrain uptake and silently simulate a different experiment.
    """
    import strata_measure_variability as V
    from stoika.io import load_model_auto_detect
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    if level == "milp":
        tm = V.build_strata(case_id, True)          # medium applied inside
        med = getattr(tm, "_vva_medium", None)
        ap = ProblemBuilder().build_tfba_problem(tm, representation="compact")
    elif level == "milp_nothermo":
        # the integer structure with NO Gibbs rows: build the thermodynamic
        # problem shape from a model carrying no thermodynamic data, which is
        # what arch_registry already does for the framework panels. It returns
        # (GurobiInterface, ThermoModel) and has ALREADY built and stripped the
        # native model, so it is returned here rather than rebuilt.
        _arch = str(ROOT / "scripts/strata/benchmark")
        if _arch not in sys.path:
            sys.path.insert(0, _arch)
        import arch_registry as AR
        si, _tm = AR._build_nothermo(case_id, "strata", strip_thermo=True)
        gm = si._solver_problem
        gm.setParam("OutputFlag", 0)
        for k, v in V.MILP_POLICIES["strict"].items():
            try:
                gm.setParam(k, v)
            except Exception:                                  # noqa: BLE001
                pass
        gm.update()
        return gm, {"medium": getattr(si, "_arch_medium", None),
                    "stripped_thermo_columns": getattr(si, "_arch_stripped", None)}
    else:
        base = load_model_auto_detect(str(ROOT / REG[case_id]["canonical_path"]))
        tm = ThermoModel(id_or_model=base, name=f"dyn_{case_id}")
        med = apply_medium(tm, case_id)
        # one signed column per reaction: a dynamic FBA moves a bound and reads
        # a net flux, and has no thermodynamics needing a split
        ap = ProblemBuilder().build_fba_problem(tm, representation="signed_net")
    si = GurobiInterface(model_name=f"dyn_{case_id}")
    si.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    gm = si._solver_problem
    gm.setParam("OutputFlag", 0)
    for k, v in (V.MILP_POLICIES["strict"] if level != "lp"
                 else V.LP_POLICY).items():
        try:
            gm.setParam(k, v)
        except Exception:                                      # noqa: BLE001
            pass
    gm.update()
    return gm, med


def _uptake_handle(gm, rid: str):
    """How to bound, and how to read, the uptake of ``rid`` in this problem.

    ``signed_net`` carries one signed column: uptake is a negative net flux and
    the bound is its lower bound. The thermodynamic representations split the
    reaction into ``F_``/``R_``, both non-negative, with net = F - R; uptake is
    then carried by the REVERSE column and bounding it means capping R's upper
    bound. Setting ``LB`` on a column that does not exist, or on the forward
    column, would move a bound that does not constrain uptake at all -- the
    loop would run, report timings, and simulate something else.
    """
    net = gm.getVarByName(rid)
    if net is not None:
        return ("signed", net, None)
    fwd, rev = gm.getVarByName(f"F_{rid}"), gm.getVarByName(f"R_{rid}")
    if rev is None:
        raise KeyError(
            f"the uptake reaction {rid!r} has neither a net column nor an "
            f"F_/R_ pair in this problem; refusing to simulate a bound that "
            f"is not there")
    return ("split", fwd, rev)


def _set_uptake(handle, magnitude: float) -> None:
    kind, a, b = handle
    if kind == "signed":
        a.LB = -magnitude
    else:
        b.UB = magnitude          # reverse column carries uptake


def _read_uptake(handle) -> float:
    kind, a, b = handle
    return float(a.X) if kind == "signed" else float(a.X) - float(b.X)


def run_strata(case_id: str, level: str, persistent: bool) -> dict:
    import gurobipy as gp

    rid, v_max = substrate_of(case_id)
    t0 = time.monotonic()
    gm, med = _strata_problem(case_id, level)
    build_s = time.monotonic() - t0
    handle = _uptake_handle(gm, rid)

    state = {"t": 0.0, "biomass": SIM["biomass_gdw_per_L_initial"],
             "substrate": SIM["substrate_mM_initial"]}
    per_step, traj, rebuild_s = [], [], []
    for _ in range(SIM["n_steps"]):
        t = time.monotonic()
        if not persistent:
            # the naive path: throw the problem away and build it again
            gm, _ = _strata_problem(case_id, level)
            handle = _uptake_handle(gm, rid)
            rebuild_s.append(time.monotonic() - t)
        _set_uptake(handle, michaelis_menten(state["substrate"], v_max))
        gm.optimize()
        per_step.append(time.monotonic() - t)
        if gm.Status != gp.GRB.OPTIMAL:
            break
        mu, uptake = float(gm.ObjVal), _read_uptake(handle)
        traj.append([state["t"], state["biomass"], state["substrate"], mu])
        _integrate(state, mu, uptake)
        if state["substrate"] <= 1e-9:
            break
    out = {"build_seconds": build_s, "per_step_seconds": per_step,
           "trajectory": traj, "substrate_reaction": rid, "v_max": v_max,
           "level": level, "persistent": persistent, "declared_medium": med}
    if rebuild_s:
        out["rebuild_seconds"] = rebuild_s
    return out


def run_pytfa(case_id: str, thermo: bool = True) -> dict:
    """pyTFA's own loop, at the thermodynamic level or with it removed.

    ``thermo=False`` reuses the same construction the framework panels use:
    pyTFA's real prepare()/convert() with no metabolite annotations, so the
    sentinel leaves every reaction without thermodynamics while the integer
    structure stands, then the orphan LC columns are stripped. See
    arch_registry._build_nothermo.
    """
    import strata_measure_variability as V

    rid, v_max = substrate_of(case_id)
    t0 = time.monotonic()
    if thermo:
        tm = V._build_pytfa_model(case_id, apply_medium=True)
        # The medium IS applied above; recording None meant the record could
        # not PROVE it, which for six of fifty-four dynamic records made the
        # footing unauditable from the file alone. Verified separately that the
        # model carries the clamp (lb_min -100, ub_max 100, nothing beyond it);
        # this makes the record say so.
        import sys as _sys
        _arch = str(ROOT / "scripts/strata/benchmark")
        if _arch not in _sys.path:
            _sys.path.insert(0, _arch)
        import arch_medium as MED
        med = {"medium": getattr(tm, "_medium_report", None),
               "max_abs_bound": MED.MAX_ABS_BOUND,
               "exchange_fingerprint": MED.exchange_fingerprint(tm)}
    else:
        _arch = str(ROOT / "scripts/strata/benchmark")
        if _arch not in sys.path:
            sys.path.insert(0, _arch)
        import arch_registry as AR
        tm, _ = AR._build_nothermo(case_id, "pytfa", strip_thermo=True)
        med = getattr(tm, "_arch_medium", None)
    build_s = time.monotonic() - t0
    rxn = tm.reactions.get_by_id(rid)

    # MATCH the integer policy STRATA's arms run under. Left alone, this arm
    # sets nothing: optlang gives it Presolve=0 and Method=0, but MIPGap,
    # IntFeasTol, NumericFocus, IntegralityFocus and Threads come from
    # wherever they happen to default -- and STRATA's arms set all five. The
    # dynamic panel was therefore comparing two frameworks at two policies,
    # which is the exact error MILP_POLICIES exists to prevent and which was
    # already found once in the variability panel.
    #
    # Measured, it is not a small effect and it does not favour who you would
    # expect: on iJO1366 no-thermo, pyTFA runs 396 ms/step under its own
    # settings and 221 ms/step under this one. The mismatch was penalising
    # pyTFA, so declaring it makes the comparison both fair AND less
    # flattering to STRATA.
    pol = V.MILP_POLICIES["strict"]
    gm = tm.solver.problem
    via_optlang, via_raw = [], []
    try:
        tm.solver.configuration.presolve = (False if pol["Presolve"] == 0 else None)
        via_optlang.append("Presolve")
    except Exception:                                          # noqa: BLE001
        pass
    try:
        tm.solver.configuration.lp_method = "primal" if pol["Method"] == 0 else "auto"
        via_optlang.append("Method")
    except Exception:                                          # noqa: BLE001
        pass
    for k, v in pol.items():
        if k in via_optlang:
            continue
        try:
            gm.setParam(k, v)
            via_raw.append(k)
        except Exception:                                      # noqa: BLE001
            via_raw.append(f"{k} (REFUSED)")
    applied = {"requested": dict(pol),
               "set_via_optlang_public_api": via_optlang,
               "set_by_reaching_past_optlang": via_raw,
               "effective": {k: gm.getParamInfo(k)[2] for k in pol}}

    state = {"t": 0.0, "biomass": SIM["biomass_gdw_per_L_initial"],
             "substrate": SIM["substrate_mM_initial"]}
    per_step, traj = [], []
    stopped = "step budget exhausted"
    for _ in range(SIM["n_steps"]):
        t = time.monotonic()
        rxn.lower_bound = -michaelis_menten(state["substrate"], v_max)
        # pyTFA RAISES rather than returning a status when the step is not
        # solvable -- get_solution reads X off a model that has no solution.
        # A trajectory that ends because the problem stopped being solvable is
        # a finished simulation, not a crashed arm, and the two must not be
        # confused: the first is the substrate running out, the second is a
        # measurement that never happened.
        try:
            sol = tm.optimize()
        except Exception as e:                                 # noqa: BLE001
            per_step.append(time.monotonic() - t)
            stopped = f"solver raised at step {len(per_step)}: {type(e).__name__}"
            break
        per_step.append(time.monotonic() - t)
        if tm.solver.status != "optimal":
            stopped = f"status {tm.solver.status} at step {len(per_step)}"
            break
        mu, uptake = float(sol.objective_value), float(sol.fluxes[rid])
        traj.append([state["t"], state["biomass"], state["substrate"], mu])
        _integrate(state, mu, uptake)
        if state["substrate"] <= 1e-9:
            break
    return {"build_seconds": build_s, "per_step_seconds": per_step,
            "trajectory": traj, "substrate_reaction": rid, "v_max": v_max,
            "level": "milp" if thermo else "milp_nothermo",
            "stopped_because": stopped, "declared_medium": med,
            "milp_policy": "strict", "milp_policy_values": dict(pol),
            "solver_policy": applied}


ARMS = {
    # lp
    "cobra": lambda c: run_cobra(c, False),
    "strata_persistent": lambda c: run_strata(c, "lp", True),
    "strata_rebuild": lambda c: run_strata(c, "lp", False),
    # milp_nothermo -- integrality without thermodynamics
    "strata_nothermo": lambda c: run_strata(c, "milp_nothermo", True),
    "strata_nothermo_rebuild": lambda c: run_strata(c, "milp_nothermo", False),
    "pytfa_nothermo": lambda c: run_pytfa(c, thermo=False),
    # milp -- the full thermodynamic formulation
    "strata_thermo": lambda c: run_strata(c, "milp", True),
    "strata_thermo_rebuild": lambda c: run_strata(c, "milp", False),
    "pytfa": lambda c: run_pytfa(c, thermo=True),
}

#: which problem class each arm drives, so a panel can group by it
ARM_LEVEL = {
    "cobra": "lp", "strata_persistent": "lp", "strata_rebuild": "lp",
    "strata_nothermo": "milp_nothermo",
    "strata_nothermo_rebuild": "milp_nothermo",
    "pytfa_nothermo": "milp_nothermo",
    "strata_thermo": "milp", "strata_thermo_rebuild": "milp", "pytfa": "milp",
}
#: which arms carry thermodynamics, for the dFBA-versus-dTFA panel
THERMO_ARMS = {"strata_thermo", "strata_thermo_rebuild", "pytfa"}
#: persistent/rebuild pairs -- the difference IS what reuse is worth
REUSE_PAIRS = [("strata_persistent", "strata_rebuild", "lp"),
               ("strata_nothermo", "strata_nothermo_rebuild", "milp_nothermo"),
               ("strata_thermo", "strata_thermo_rebuild", "milp")]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True, choices=sorted(ARMS))
    ap.add_argument("--case", required=True)
    ap.add_argument("--rep", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    # Figure 6 runs under the figures phase; see strata_ledger_figures.
    import strata_ledger_figures as PL
    PL.start()
    if not PL.may_launch_numerical():
        raise SystemExit("the follow-up window is closed; renew it before measuring")
    if substrate_of(a.case) is None:
        raise SystemExit(f"{a.case} declares no finite carbon uptake; no medium "
                         f"is invented to give it one")

    aid = PL.reserve("measured",
                     "lp" if ARM_LEVEL[a.arm] == "lp" else "milp",
                     framework=a.arm, case_id=a.case, task="dynamic",
                     operation="trajectory", repetition=a.rep,
                     run_id="strata_dynamic")
    PL.native_started(aid)

    rec = {"arm": a.arm, "case": a.case, "rep": a.rep, "attempt_id": aid,
           "level": ARM_LEVEL[a.arm],
           "carries_thermodynamics": a.arm in THERMO_ARMS,
           "pid": os.getpid(), "simulation": dict(SIM),
           "thermodynamic": a.arm in THERMO_ARMS,
           "canonical_sha256": REG[a.case]["canonical_sha256"]}
    try:
        rec.update(ARMS[a.arm](a.case))
        steps = rec["per_step_seconds"]
        rec["steps_taken"] = len(steps)
        rec["seconds_per_step_mean"] = sum(steps) / len(steps) if steps else None
        rec["simulation_seconds"] = sum(steps)
        rec["total_seconds"] = rec["build_seconds"] + rec["simulation_seconds"]
        rec["final_biomass"] = rec["trajectory"][-1][1] if rec["trajectory"] else None
        PL.finish(aid, "completed", status="ok")
    except Exception as exc:                                   # noqa: BLE001
        rec["error"] = f"{type(exc).__name__}: {exc}"
        PL.finish(aid, "failed", status=type(exc).__name__)

    dest = Path(a.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(rec, indent=2) + "\n")
    print(json.dumps({k: v for k, v in rec.items()
                      if k not in ("trajectory", "per_step_seconds")},
                     indent=2, default=str))
    return 0 if "error" not in rec else 1


if __name__ == "__main__":
    raise SystemExit(main())
