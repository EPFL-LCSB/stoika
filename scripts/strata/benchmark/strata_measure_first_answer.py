#!/usr/bin/env python
"""Figure 1 - from a canonical publication input to ONE checked biomass optimum.

One process per (framework, case, block). The clock starts before the framework
is imported, so startup is measured rather than assumed, and stops when the
checked answer exists.

The timed boundary is `canonical-input-to-checked-answer`. Acquiring the
published archive and converting it once into the canonical file happen before
any of this and are reported separately: neither arm is charged for that work
and neither is spared it.

Phases are exclusive. COBRApy builds its native model while loading the
biological one, so its load/formulate/translate are reported as one combined
phase; splitting them would be instrumentation fiction. `not_applicable` is
recorded distinctly from a measured zero.

The evidence contract is the same on both sides. Objective-only extraction on
one arm and full checking on the other would not be a comparison, so both arms
pull the complete primal assignment, recompute the objective from it, and
measure the worst row residual and bound violation.
"""

from __future__ import annotations

import argparse
import json
import os
import time

T0 = time.monotonic()

import subprocess  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

SLUG = "publication_panel_v1"
CFG = ROOT / "configs/strata/benchmark/publication_panel"
REG = {r["case_id"]: r for r in
       json.loads((CFG / "publication_panel_registry.json").read_text())}
POLICY = json.loads((CFG / "publication_panel_policy.json").read_text())
ZERO_BAND = POLICY["numerical_zero_band"]["value"]


#: The continuous arms keep SHARED_N_BASE. The integer arms take it with
#: presolve switched off, because Gurobi's presolve was caught returning a
#: wrong optimum with a matching bound on one of the three cases and nothing in
#: a single run's evidence reveals that. Both frameworks take the same one, so
#: the arms stay matched. See perf_bench.PROFILES["N_BASE_CERTIFIED"].
PROFILE_FOR = {"lp": "N_BASE", "milp": "N_BASE_CERTIFIED"}


def profile(gm, seed: int = 0, problem_class: str = "lp"):
    """The frozen policy for this problem class, applied and read back off THIS
    model.

    Identical on every arm of a given class; the time limit follows the problem
    class, as the controlling order specifies (60 s LP, 300 s TFA).
    """
    import strata_ledger as PL
    import perf_bench as B
    s = B.profile_settings(PROFILE_FOR[problem_class], seed,
                           PL.LIMIT_LP_S if problem_class == "lp"
                           else PL.LIMIT_TFA_S)
    B.apply_profile(gm, s)
    snap = B.verify(gm, s, where="pp_fig1")
    return s, snap


def check_solution(gm, case_id: str) -> dict:
    """The common evidence contract, applied identically to both arms.

    Pulls the full primal assignment, recomputes the objective from it, and
    measures the worst constraint residual and bound violation on the live
    native model. Numerical agreement here is agreement to a stated tolerance,
    not exact arithmetic.
    """
    import gurobipy as gp
    status = int(gm.Status)
    ev = {
        "status_code": status,
        "status_name": {2: "OPTIMAL", 3: "INFEASIBLE", 4: "INF_OR_UNBD",
                        5: "UNBOUNDED", 9: "TIME_LIMIT",
                        13: "SUBOPTIMAL"}.get(status, f"CODE_{status}"),
        "accepted_optimal": status == gp.GRB.OPTIMAL,
        "vars": gm.NumVars, "rows": gm.NumConstrs, "nnz": gm.NumNZs,
        "binaries": gm.NumBinVars, "integers": gm.NumIntVars,
        "is_pure_lp": gm.NumBinVars == 0 and gm.NumIntVars == 0,
        "solver_runtime_s": gm.Runtime, "iterations": gm.IterCount,
        "barrier_iterations": gm.BarIterCount, "nodes": gm.NodeCount,
        "solution_count": gm.SolCount,
    }
    if not gm.SolCount:
        ev.update({"objective": None, "n_assignment": 0,
                   "objective_recomputed": None,
                   "max_row_residual": None, "max_bound_violation": None,
                   "zero_growth_boundary": None})
        return ev

    variables = gm.getVars()
    x = gm.getAttr("X", variables)
    ev["n_assignment"] = len(x)
    ev["objective"] = gm.ObjVal

    # objective recomputed from the extracted assignment, not read back
    obj = gm.getObjective()
    recomputed = obj.getConstant() if hasattr(obj, "getConstant") else 0.0
    for i in range(obj.size()):
        recomputed += obj.getCoeff(i) * obj.getVar(i).X
    ev["objective_recomputed"] = recomputed
    ev["objective_recompute_difference"] = abs(recomputed - gm.ObjVal)

    # worst row residual and bound violation on the live model
    worst_row, worst_row_name = 0.0, None
    for c in gm.getConstrs():
        row = gm.getRow(c)
        lhs = sum(row.getCoeff(i) * row.getVar(i).X for i in range(row.size()))
        sense, rhs = c.Sense, c.RHS
        if sense == "=":
            r = abs(lhs - rhs)
        elif sense == "<":
            r = max(0.0, lhs - rhs)
        else:
            r = max(0.0, rhs - lhs)
        if r > worst_row:
            worst_row, worst_row_name = r, c.ConstrName
    ev["max_row_residual"] = worst_row
    ev["max_row_residual_at"] = worst_row_name

    worst_b = 0.0
    for v in variables:
        worst_b = max(worst_b, v.LB - v.X, v.X - v.UB)
    ev["max_bound_violation"] = max(0.0, worst_b)

    # dual evidence exists only for a continuous problem
    if ev["is_pure_lp"]:
        try:
            ev["dual_objective"] = gm.ObjBound
            ev["primal_dual_gap"] = abs(gm.ObjVal - gm.ObjBound)
        except Exception:
            ev["dual_objective"] = None
    else:
        ev["incumbent"] = gm.ObjVal
        ev["best_bound"] = gm.ObjBound
        ev["mip_gap"] = gm.MIPGap

    ev["zero_growth_boundary"] = abs(gm.ObjVal) < ZERO_BAND
    return ev


#: The declared medium is a property of the biological condition, not of either
#: framework's construction machinery, so it is applied OUTSIDE every timed
#: phase and recorded once per process. Without it these runs sat on the
#: +/-1000 placeholder bounds the published files ship with, which is a
#: different problem from the one Figures 4-8 measure -- and the clamp moves
#: STRATA's big-M while leaving pyTFA's untouched, so the gap is not cosmetic.
_MEDIUM_REPORT = None


def apply_declared_medium(model, case_id: str) -> dict:
    """Declared medium + clamp, with a fingerprint so parity is checkable."""
    global _MEDIUM_REPORT
    _arch = str(ROOT / "scripts/strata/benchmark")
    if _arch not in sys.path:
        sys.path.insert(0, _arch)
    import arch_medium as MED

    report = MED.apply_medium(model, case_id)
    _MEDIUM_REPORT = {"medium": report,
                      "exchange_fingerprint": MED.exchange_fingerprint(model),
                      "max_abs_bound": MED.MAX_ABS_BOUND}
    return _MEDIUM_REPORT


def run_cobra(case_id: str) -> dict:
    ph = {}
    t = time.monotonic(); import cobra; ph["startup"] = time.monotonic() - t

    rec = REG[case_id]
    t = time.monotonic()
    model = cobra.io.load_json_model(str(ROOT / rec["canonical_path"]))
    gm = model.solver.problem
    gm.update()
    # COBRApy builds the native model as part of loading: one combined phase
    ph["load_formulate_translate_combined"] = time.monotonic() - t
    ph["prepare"] = "not_applicable"

    apply_declared_medium(model, case_id)
    gm.update()          # flush the bound changes before the solve is timed

    _, snap = profile(gm)
    t = time.monotonic(); gm.optimize(); ph["solve"] = time.monotonic() - t

    t = time.monotonic()
    ev = check_solution(gm, case_id)
    ph["extract_check"] = time.monotonic() - t
    return {"phases": ph, "evidence": ev, "profile_digest": snap["profile_digest"],
            "profile_readback": snap.get("values")}


def run_strata(case_id: str, representation: str) -> dict:
    ph = {}
    t = time.monotonic()
    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG
    ph["startup"] = time.monotonic() - t

    rec = REG[case_id]
    t = time.monotonic()
    base = load_model_auto_detect(str(ROOT / rec["canonical_path"]))
    ph["load"] = time.monotonic() - t

    t = time.monotonic()
    model = ThermoModel(base)     # no reference data: contributes no row
    ph["prepare"] = time.monotonic() - t

    apply_declared_medium(model, case_id)

    t = time.monotonic()
    ap = ProblemBuilder().build_fba_problem(model, representation=representation)
    ph["formulate"] = time.monotonic() - t
    kinds = {v.type for v in ap.variables}
    assert kinds == {"continuous"}, f"plain-FBA route emitted {kinds}, not an LP"

    t = time.monotonic()
    solver = GurobiInterface(model_name=f"pp_{case_id}")
    solver.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    gm = solver._solver_problem
    gm.update()
    ph["translate"] = time.monotonic() - t

    _, snap = profile(gm)
    t = time.monotonic(); gm.optimize(); ph["solve"] = time.monotonic() - t

    t = time.monotonic()
    ev = check_solution(gm, case_id)
    ph["extract_check"] = time.monotonic() - t
    return {"phases": ph, "evidence": ev, "profile_digest": snap["profile_digest"],
            "profile_readback": snap.get("values")}


#: Reference packages for the thermodynamic level, per case. A case with no
#: usable package has no such level; it is not substituted from another organism.
def data_path(rel: str) -> Path:
    """``ROOT / rel``, or its copy in the unpacked data archive (``data/archive/``).

    iJO1366's eQuilibrator database (7.8 MB) is not in the repository; the
    STRATA data archive (``strata_supporting_records``) holds it at the same
    relative path, so ``fetch_data_archive.py --extract`` puts it at
    ``data/archive/data/equilibrator_thermo/iJO1366.json``.
    """
    here = ROOT / rel
    archived = ROOT / "data/archive" / rel
    return here if here.exists() or not archived.exists() else archived


THERMO_PACKAGE = {
    "PUB_EC": {"thermo": "data/equilibrator_thermo/iJO1366.json",
               "compartments": "models/e_coli/e_coli_core/compartments.json",
               "lexicon": None},
    "PUB_SC": {"thermo": "models/yeast/yeast8.3.4/thermo/thermo.json",
               "compartments": "models/yeast/yeast8.3.4/compartments.json",
               "lexicon": "models/yeast/yeast8.3.4/thermo/lexicon.csv"},
    "PUB_HS": {"thermo": "models/human/recon3d/thermo.json",
               "compartments": "models/human/recon3d/compartments.json",
               "lexicon": "models/human/recon3d/lexicon.csv"},
}


def run_strata_milp(case_id: str) -> dict:
    """The directionality MILP with NO thermodynamic content.

    Same biology, same net-flux projection, but every reaction carries a
    directionality binary pair and there are zero Gibbs rows. This is the level
    that separates the cost of integrality from the cost of thermodynamics --
    the two are otherwise confounded in any FBA-versus-TFA comparison.
    """
    ph = {}
    t = time.monotonic()
    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG
    ph["startup"] = time.monotonic() - t

    rec = REG[case_id]
    t = time.monotonic()
    base = load_model_auto_detect(str(ROOT / rec["canonical_path"]))
    ph["load"] = time.monotonic() - t

    t = time.monotonic()
    model = ThermoModel(base)          # deliberately NO reference data
    ph["prepare"] = time.monotonic() - t

    apply_declared_medium(model, case_id)

    t = time.monotonic()
    ap = ProblemBuilder().build_tfba_problem(model)
    ph["formulate"] = time.monotonic() - t

    t = time.monotonic()
    solver = GurobiInterface(model_name=f"pp_milp_{case_id}")
    solver.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    gm = solver._solver_problem
    gm.update()
    ph["translate"] = time.monotonic() - t

    _, snap = profile(gm, problem_class="milp")
    t = time.monotonic(); gm.optimize(); ph["solve"] = time.monotonic() - t
    t = time.monotonic(); ev = check_solution(gm, case_id)
    ph["extract_check"] = time.monotonic() - t
    rows = [c.ConstrName for c in gm.getConstrs()]
    ev["gibbs_rows"] = sum(1 for n in rows
                           if n.startswith(("G_", "GIBBS", "DGoRerr", "TD_FEAS")))
    return {"phases": ph, "evidence": ev, "profile_digest": snap["profile_digest"]}


def run_strata_tfba(case_id: str) -> dict:
    """The full thermodynamic MILP, on the case's own reference package."""
    spec = THERMO_PACKAGE.get(case_id)
    if spec is None:
        raise RuntimeError(f"no thermodynamic package for {case_id}; "
                           "no substitute from another organism was used")
    ph = {}
    t = time.monotonic()
    from stoika.io import load_model_auto_detect
    from stoika.model_setup.thermo_setup import (ThermoSetupConfig,
                                                     setup_thermo_model)
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG
    ph["startup"] = time.monotonic() - t

    rec = REG[case_id]
    t = time.monotonic()
    base = load_model_auto_detect(str(ROOT / rec["canonical_path"]))
    ph["load"] = time.monotonic() - t

    t = time.monotonic()
    cfg = ThermoSetupConfig(
        thermo_data_filepath=data_path(spec["thermo"]),
        compartment_data_filepath=data_path(spec["compartments"]),
        lexicon_filepath=data_path(spec["lexicon"]) if spec["lexicon"] else None)
    tm = setup_thermo_model(base, cfg, model_name_suffix="ladder").thermo_model
    tm.prepare_thermo_data(assume_input_dgf_units=tm.thermo_db_units)
    tm._preserve_thermo_during_build = True
    ph["prepare"] = time.monotonic() - t

    apply_declared_medium(tm, case_id)

    t = time.monotonic()
    ap = ProblemBuilder().build_tfba_problem(tm)
    ph["formulate"] = time.monotonic() - t

    t = time.monotonic()
    solver = GurobiInterface(model_name=f"pp_tfba_{case_id}")
    solver.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    gm = solver._solver_problem
    gm.update()
    ph["translate"] = time.monotonic() - t

    _, snap = profile(gm, problem_class="milp")
    t = time.monotonic(); gm.optimize(); ph["solve"] = time.monotonic() - t
    t = time.monotonic(); ev = check_solution(gm, case_id)
    ph["extract_check"] = time.monotonic() - t
    rows = [c.ConstrName for c in gm.getConstrs()]
    ev["gibbs_rows"] = sum(1 for n in rows
                           if n.startswith(("G_", "GIBBS", "DGoRerr", "TD_FEAS")))
    return {"phases": ph, "evidence": ev, "profile_digest": snap["profile_digest"]}


ARMS = {
    "cobra": lambda c: run_cobra(c),
    "strata_no_split": lambda c: run_strata(c, "signed_net"),
    "strata_compact": lambda c: run_strata(c, "expression_net"),
    "strata_explicit": lambda c: run_strata(c, "explicit_net"),
    "strata_milp": lambda c: run_strata_milp(c),
    "strata_tfba": lambda c: run_strata_tfba(c),
}

#: which arms pose a mixed-integer problem, and so take the MILP time limit
MILP_ARMS = {"strata_milp", "strata_tfba"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True, choices=sorted(ARMS))
    ap.add_argument("--case", required=True)
    ap.add_argument("--block", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ledger", default="fig123",
                    choices=("phase", "followup", "fig123"),
                    help="'fig123' (default) is the ledger of the runs behind "
                         "Figs S3-S7, the one the drivers use; 'phase' is the "
                         "publication-panel ledger (closed: it needs that "
                         "phase's clock file); 'followup' is the separately-bound "
                         "ledger for follow-up work after that phase's window "
                         "expired")
    ap.add_argument("--kind", default="measured",
                    help="'measured' for a panel run; 'diagnostic' for a smoke "
                         "or gate run, which is capped separately")
    a = ap.parse_args()

    if a.ledger == "fig123":
        import strata_ledger_fig123 as PL
        PL.start()
    elif a.ledger == "followup":
        import strata_ledger_followup as PL
        PL.start()
    else:
        import strata_ledger as PL
        PL.bind(PL.PHASE_ID, PL.ORDER_SHA256)  # refuse a foreign phase up front

    problem_class = "milp" if a.arm in MILP_ARMS else "lp"
    aid = PL.reserve(a.kind, problem_class, framework=a.arm, case_id=a.case,
                     task="first_answer", block=a.block,
                     profile=PROFILE_FOR[problem_class],
                     run_id=("pp_fig1_first_answer" if a.kind == "measured"
                             else "pp_fig1_smoke"))
    rec = {"arm": a.arm, "case": a.case, "block": a.block, "attempt_id": aid,
           "pid": os.getpid(), "startup_before_import_s": None}
    try:
        PL.native_started(aid)
        out = ARMS[a.arm](a.case)
        rec.update(out)
        rec["total_process_s"] = time.monotonic() - T0
        acc = sum(v for v in out["phases"].values() if isinstance(v, (int, float)))
        rec["phase_sum_s"] = acc
        rec["unclassified_residue_s"] = rec["total_process_s"] - acc
        rec["error"] = None
        rec["declared_medium"] = _MEDIUM_REPORT
        PL.finish(aid, "completed",
                  status=out["evidence"]["status_name"],
                  objective=out["evidence"].get("objective"))
    except Exception as exc:                      # recorded, never swallowed
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["total_process_s"] = time.monotonic() - T0
        PL.finish(aid, "failed", status=type(exc).__name__, note=str(exc)[:400])
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(rec, indent=2, default=str) + "\n")
    print(json.dumps({"arm": a.arm, "case": a.case, "block": a.block,
                      "total_s": rec.get("total_process_s"),
                      "obj": rec.get("evidence", {}).get("objective"),
                      "status": rec.get("evidence", {}).get("status_name"),
                      "error": rec["error"]}))
    return 0 if rec["error"] is None else 1


if __name__ == "__main__":
    raise SystemExit(main())
