#!/usr/bin/env python3
"""Transfer one published flux interval to core FBA under a frozen protocol.

--prepare records the protocol without importing a solver or running a model.
--run requires the exact prepared driver and source bytes. Native execution is
reserved for the root agent's review and approved host run. No physiological
accuracy, comparative usability, or unique modeling capability is claimed.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import traceback
import warnings

ROOT = Path(__file__).resolve().parents[3]
def _in_archive(root, rel):
    """Path of a recorded cohort input. The cohort models, the three cohort model
    lists and the records the cohort policy names come from the data archive,
    unpacked into data/archive/ (data/archive/README.md). Paths recorded in the
    working layout (the folder names they were measured under) are translated
    to this repository's folder names first. Any other path is read as recorded."""
    rel = str(rel)
    for old, new in _RECORDED:
        if rel == old or rel.startswith(old + "/"):
            rel = new + rel[len(old):]
            break
    if rel.startswith(_ARCHIVED) or rel.rstrip("/") + "/" in _ARCHIVED:
        return root / "data/archive" / rel
    return root / rel


_ARCHIVED = ('data/cohort/pilot/', 'data/cohort/original/', 'data/cohort/scale/', 'configs/strata/cohort/pilot/cohort_registry.json', 'configs/strata/cohort/original/cohort_registry.json', 'configs/strata/cohort/scale/cohort_registry.json', 'results/strata/cohort/confirmation/memory_preflight.json', 'results/strata/cohort/query_budget/offline_checks.json', 'results/strata/cohort/query_budget/preflight_attempt_2026-10-19.json', 'results/strata/cohort/scaling/preflight.json')
_RECORDED = (('results/strata/cohort_amortization_v1', 'results/strata/cohort/amortization'), ('results/strata/cohort_query_budget_v1', 'results/strata/cohort/query_budget'), ('results/strata/cohort_confirmation_v1', 'results/strata/cohort/confirmation'), ('configs/strata/cohort_amortization_v1', 'configs/strata/cohort/amortization'), ('configs/strata/cohort_query_budget_v1', 'configs/strata/cohort/query_budget'), ('configs/strata/cohort_confirmation_v1', 'configs/strata/cohort/confirmation'), ('results/strata/cohort_condition_v1', 'results/strata/cohort/conditions'), ('configs/strata/cohort_condition_v1', 'configs/strata/cohort/conditions'), ('results/strata/cohort_original_v1', 'results/strata/cohort/original'), ('configs/strata/cohort_original_v1', 'configs/strata/cohort/original'), ('results/strata/cohort_scaling_v2', 'results/strata/cohort/scaling'), ('configs/strata/cohort_scaling_v2', 'configs/strata/cohort/scaling'), ('results/strata/cohort_pilot_v1', 'results/strata/cohort/pilot'), ('results/strata/cohort_scale_v1', 'results/strata/cohort/scale'), ('configs/strata/cohort_pilot_v1', 'configs/strata/cohort/pilot'), ('configs/strata/cohort_scale_v1', 'configs/strata/cohort/scale'), ('data/strata/cohort_original_v1', 'data/cohort/original'), ('data/strata/cohort_pilot_v1', 'data/cohort/pilot'), ('data/strata/cohort_scale_v1', 'data/cohort/scale'))


BASE = ROOT / "results/strata/edit_routes"
OUT = BASE / "physiology"
PROTOCOL = BASE / "physiology_protocol.json"
SOURCE = ROOT / "models/e_coli/e_coli_core/model.json"
SOURCES = BASE / "physiology_sources.json"
SOURCE_SHA = "97c6e9116d0f7d3be1c41fe14e5741a702e875be3ff26ed41e2a2a062d5db5da"
GLUCOSE = 7.6
LOWER_RATIO, UPPER_RATIO = 0.282, 0.308
GROWTH_FRACTION = 0.9
TOL = 1e-7
PROFILE = {"Threads": 1, "Method": 0, "Presolve": 0, "Seed": 0,
           "FeasibilityTol": 1e-8, "OptimalityTol": 1e-8}
OUTPUTS = {
    "acetate_secretion": {"EX_ac_e": 1.0},
    "oxygen_import": {"EX_o2_e": -1.0},
    "net_transhydrogenase_NADPH": {"THD2": 1.0, "NADTRHD": -1.0},
}
INPUTS = [SOURCE, SOURCES,
          BASE / "published_inputs/schuetz_2007_experimental_fluxes.xls",
          BASE / "published_inputs/schuetz_2007_experimental_fluxes.xlsx",
          BASE / "published_inputs/perrenoud_2005_primary.html"]
IMPLEMENTATION = [ROOT / "src/stoika/optim/problem_builder.py",
                  ROOT / "src/stoika/optim/problem.py",
                  ROOT / "src/stoika/optim/canonical.py",
                  ROOT / "src/stoika/solvers/gurobi_interface.py",
                  ROOT / "src/stoika/solvers/attestation.py"]
COUNTS = {"Gurobi_constructions": 0, "Gurobi_optimizations": 0,
          "independent_SciPy_HiGHS_optimizations": 0,
          "supported_objective_sync_calls": 0}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean(value):
    if isinstance(value, float) and not math.isfinite(value):
        return "+inf" if value > 0 else "-inf" if value < 0 else "NaN"
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    return value


def dump(path, value, *, exclusive=False):
    with path.open("x" if exclusive else "w") as stream:
        json.dump(clean(value), stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def digest(value):
    return hashlib.sha256(json.dumps(clean(value), sort_keys=True,
                                     separators=(",", ":")).encode()).hexdigest()


def versions():
    result = {}
    for name in ["stoika", "gurobipy", "scipy", "numpy"]:
        try:
            result[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            result[name] = "not-distribution-installed"
    return result


def prepare():
    """Write once; a second preparation must not overwrite the frozen plan."""
    assert sha(SOURCE) == SOURCE_SHA
    source = json.loads(SOURCE.read_text())
    evidence = json.loads(SOURCES.read_text())
    assert len(source["reactions"]) == 95 and len(source["metabolites"]) == 72
    assert evidence["selected_source"]["chosen_interval"] == [LOWER_RATIO, UPPER_RATIO]
    assert evidence["original_experimental_context"]["summary_values"]["glucose_uptake_mean"] == GLUCOSE
    protocol = {
        "schema_version": 1,
        "created_utc_before_run": datetime.now(timezone.utc).isoformat(),
        "status": "frozen_before_any_native_execution",
        "purpose": "Source-backed physiological constraint-transfer example; not new physiology, a phenotype validation, speed benchmark or comparative usability study.",
        "source_model": {"reactions": 95, "metabolites": 72, "stoichiometric_nonzeros": 360},
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in INPUTS},
        "implementation_sha256": {str(p.relative_to(ROOT)): sha(p) for p in IMPLEMENTATION},
        "driver_sha256": sha(Path(__file__)),
        "software_distribution_versions": versions(),
        "medium": {"EX_glc__D_e": {"lb": -GLUCOSE, "ub": -GLUCOSE},
                   "all_other_reaction_bounds": "Unmodified source JSON, including oxygen availability. Not a quantitative recreation of M9 recipe or dissolved oxygen."},
        "arms": ["baseline", "published_PPP_interval"],
        "ratio": {"numerator": "G6PDH2r", "positive_denominator": "GLCpts",
                  "mean": 0.295, "reported_SD": 0.013,
                  "chosen_lower": LOWER_RATIO, "chosen_upper": UPPER_RATIO,
                  "interval_interpretation": "Chosen published mean +/- one reported SD; not a 95% CI, joint uncertainty region or robust-optimization guarantee.",
                  "rows": [{"name": "published_PPP_ratio_lower", "expression": {"G6PDH2r": 1.0, "GLCpts": -LOWER_RATIO}, "lb": 0.0, "ub": "+inf"},
                           {"name": "published_PPP_ratio_upper", "expression": {"G6PDH2r": 1.0, "GLCpts": -UPPER_RATIO}, "lb": "-inf", "ub": 0.0}],
                  "insertion": "Add both inequalities to stored mathematical problem P before native construction N. No manual N row edits."},
        "growth": {"objective": "Unmodified source biomass objective", "observed_context_only": "0.65 +/- 0.01 h^-1 in original BW25113 Table2; not imposed or fitted.",
                   "source_curated_header": "Schuetz2007 SI TableII labels the aerobic batch column 0.6/h; do not replace this with a claim of exact paired growth .65/h."},
        "FVA": {"common_growth_floor_rule": "0.9 * min(baseline_max_growth, published_PPP_interval_max_growth)",
                "growth_fraction": GROWTH_FRACTION, "same_floor_both_arms": True,
                "objectives": OUTPUTS, "directions_each": ["min", "max"],
                "update_method": "For each arm deepcopy P, add the common growth-floor row, construct N once; set only P's linear objective then call sync_from_abstract before each optimization."},
        "counts_planned": {"Gurobi_constructions": 4, "Gurobi_growth_optimizations": 2,
                           "Gurobi_FVA_optimizations": 12,
                           "independent_SciPy_HiGHS_growth_optimizations": 2,
                           "all_optimizations": 16,
                           "supported_objective_sync_calls": 12},
        "solver_profile": PROFILE,
        "checks_before_each_Gurobi_solve": ["All original source stoichiometric coefficients and bounds equal P, apart from declared fixed glucose.",
                                           "Every native named linear coefficient, RHS, variable bound/type and objective equals P.",
                                           "Explicit effective-settings attestation, including Threads=1."],
        "checks_after_every_solution": ["All 95 source fluxes finite and present", "All 72 source metabolite balances", "All source bounds with declared fixed glucose override", "All P variable bounds and constraints", "Current objective value", "Source biomass value and declared common floor", "Ratio interval in the interval arm"],
        "absolute_check_tolerance": TOL,
        "reference_scope": "Two local SciPy linprog/HiGHS LP-only growth references, translated independently from P. Not a production STRATA HiGHS adapter, portability claim or independently fitted biological model. Requested HiGHS threads are forwarded but not read back.",
        "output_policy": "Save full 95-flux vectors, canonical P, actual native named snapshots and profile attestations. No selection of outputs, interval or growth policy after inspecting results. An unchanged output is reportable.",
        "limitations": ["The normalized 2007 ratio and the separate original 2005 WT physiological means are not proven paired replicates.",
                        "The source experiment includes a nonzero ED pathway; the core model lacks this route. Only PPP entry is projected.",
                        "Original glucose uncertainty +/-0.2 is not propagated; glucose is fixed at its reported mean.",
                        "Core biomass, maintenance and cofactor routes can differ from the source inference model and actual strain.",
                        "A G6PDH2r/glucose entry-flux ratio is not necessarily a literal carbon-partition fraction under recycling.",
                        "Single-arm FVA ranges are marginal extrema, not jointly attainable vectors or probability intervals.",
                        "COBRApy/optlang and direct solver APIs can also encode these inequalities; no exclusive biological capability is asserted."],
    }
    PROTOCOL.parent.mkdir(parents=True, exist_ok=True)
    dump(PROTOCOL, protocol, exclusive=True)
    print(json.dumps({"status": protocol["status"], "protocol": str(PROTOCOL.relative_to(ROOT)),
                      "sha256": sha(PROTOCOL), "solver_initializations": 0, "optimizations": 0}, indent=2))


def verify_protocol():
    protocol = json.loads(PROTOCOL.read_text())
    assert protocol["driver_sha256"] == sha(Path(__file__)), "Prepared driver changed; do not silently revise a frozen protocol."
    for group in ["input_sha256", "implementation_sha256"]:
        for path, expected in protocol[group].items():
            assert sha(_in_archive(ROOT, path)) == expected, f"Frozen input changed: {path}"
    assert protocol["software_distribution_versions"] == versions()
    return protocol


def validate_source_problem(problem, source, *, interval, growth_floor=None):
    """Independent source-to-P comparison, unaffected by the objective choice."""
    source_rxns = {r["id"]: r for r in source["reactions"]}
    assert set(source_rxns) == {v.name for v in problem.variables}
    assert all(v.type == "continuous" for v in problem.variables)
    assert not problem.indicator_constraints and not problem.sos_constraints
    assert not problem.objective.quadratic_expression
    for variable in problem.variables:
        src = source_rxns[variable.name]
        expected = (-GLUCOSE, -GLUCOSE) if variable.name == "EX_glc__D_e" else (src["lower_bound"], src["upper_bound"])
        assert (variable.lb, variable.ub) == expected
    source_rows = {"stoich_" + m["id"]: {r["id"]: float(r["metabolites"][m["id"]])
                   for r in source["reactions"] if m["id"] in r["metabolites"]}
                   for m in source["metabolites"]}
    for name, expr in source_rows.items():
        row = problem.constraints[name]
        assert row.lb == row.ub == 0.0 and row.expression == expr
    extras = set(c.name for c in problem.constraints) - set(source_rows)
    expected_extras = {"published_PPP_ratio_lower", "published_PPP_ratio_upper"} if interval else set()
    if growth_floor is not None:
        expected_extras.add("common_growth_floor")
        growth = {r["id"]: float(r["objective_coefficient"]) for r in source["reactions"] if r.get("objective_coefficient", 0) != 0}
        row = problem.constraints["common_growth_floor"]
        assert row.expression == growth and row.lb == growth_floor and row.ub == math.inf
    assert extras == expected_extras
    if interval:
        lo, hi = problem.constraints["published_PPP_ratio_lower"], problem.constraints["published_PPP_ratio_upper"]
        assert lo.expression == {"G6PDH2r": 1.0, "GLCpts": -LOWER_RATIO} and lo.lb == 0 and lo.ub == math.inf
        assert hi.expression == {"G6PDH2r": 1.0, "GLCpts": -UPPER_RATIO} and hi.lb == -math.inf and hi.ub == 0
    return {"source_stoichiometry_exact": True, "source_bounds_equal_with_declared_fixed_glucose": True,
            "source_reactions_checked": len(source_rxns), "source_balances_checked": len(source_rows),
            "source_nonzeros_checked": sum(len(e) for e in source_rows.values()), "declared_extra_rows": sorted(extras)}


def native_snapshot(solver):
    """Local audit readback; private Gurobi access is not a public STRATA API."""
    gm = solver._solver_problem
    gm.update()
    assert gm.NumQConstrs == gm.NumQNZs == gm.NumGenConstrs == gm.NumSOS == 0
    variables = {v.VarName: {"lb": float(v.LB), "ub": float(v.UB), "type": v.VType,
                            "objective": float(v.Obj)} for v in gm.getVars()}
    rows = {}
    for c in gm.getConstrs():
        terms = gm.getRow(c)
        rows[c.ConstrName] = {"sense": c.Sense, "rhs": float(c.RHS), "expression":
            {terms.getVar(i).VarName: float(terms.getCoeff(i)) for i in range(terms.size())}}
    return {"variables": variables, "constraints": rows,
            "objective_direction": "max" if gm.ModelSense == -1 else "min", "objective_constant": float(gm.ObjCon)}


def declared_snapshot(problem):
    rows = {}
    for c in problem.constraints:
        if c.lb == c.ub:
            sense, rhs = "=", c.lb
        elif math.isfinite(c.lb) and c.ub == math.inf:
            sense, rhs = ">", c.lb
        elif c.lb == -math.inf and math.isfinite(c.ub):
            sense, rhs = "<", c.ub
        else:
            raise AssertionError("This local LP checker excludes ranged/free constraints.")
        rows[c.name] = {"sense": sense, "rhs": float(rhs),
                        "expression": {n: float(k) for n, k in c.expression.items() if k != 0}}
    return {"variables": {v.name: {"lb": float(v.lb), "ub": float(v.ub), "type": "C",
                                   "objective": float(problem.objective.expression.get(v.name, 0))}
                           for v in problem.variables}, "constraints": rows,
            "objective_direction": problem.objective.direction, "objective_constant": 0.0}


def make_solver(problem, name):
    from stoika.solvers import GurobiInterface, SolverConfig
    COUNTS["Gurobi_constructions"] += 1
    solver = GurobiInterface(model_name=name)
    solver.build_problem_from_abstract(problem, config=SolverConfig(
        output_verbosity_level=0, solver_specific_params={"gurobi": PROFILE}))
    return solver


def check_solution(fluxes, objective, problem, source, *, interval, growth_floor=None):
    assert set(fluxes) == {r["id"] for r in source["reactions"]}
    assert all(math.isfinite(v) for v in fluxes.values())
    balance = {m["id"]: 0.0 for m in source["metabolites"]}
    source_bounds, growth = 0.0, 0.0
    for r in source["reactions"]:
        value = fluxes[r["id"]]
        lower, upper = (-GLUCOSE, -GLUCOSE) if r["id"] == "EX_glc__D_e" else (r["lower_bound"], r["upper_bound"])
        source_bounds = max(source_bounds, lower - value, value - upper)
        growth += r.get("objective_coefficient", 0.0) * value
        for met, coefficient in r["metabolites"].items():
            balance[met] += coefficient * value
    declared_bounds = max(max(0.0, v.lb - fluxes[v.name], fluxes[v.name] - v.ub) for v in problem.variables)
    declared_rows = 0.0
    for c in problem.constraints:
        lhs = sum(coefficient * fluxes[name] for name, coefficient in c.expression.items())
        declared_rows = max(declared_rows, c.lb - lhs, lhs - c.ub)
    calculated_objective = sum(coefficient * fluxes[name] for name, coefficient in problem.objective.expression.items())
    assert fluxes["GLCpts"] > TOL
    ratio = fluxes["G6PDH2r"] / fluxes["GLCpts"]
    errors = {"source_mass_balance_max_abs": max(map(abs, balance.values())),
              "source_bound_violation": max(0.0, source_bounds),
              "declared_variable_bound_violation": declared_bounds,
              "declared_constraint_violation": max(0.0, declared_rows),
              "current_objective_error": abs(calculated_objective - objective),
              "fixed_glucose_error": abs(fluxes["EX_glc__D_e"] + GLUCOSE),
              "glucose_import_mapping_error": abs(fluxes["GLCpts"] - GLUCOSE),
              "ratio_interval_violation": max(0.0, LOWER_RATIO - ratio, ratio - UPPER_RATIO) if interval else 0.0,
              "common_growth_floor_violation": max(0.0, growth_floor - growth) if growth_floor is not None else 0.0}
    assert max(errors.values()) <= TOL, errors
    return {"source_fluxes_checked": len(fluxes), "source_balances_checked": len(balance),
            "declared_variables_checked": len(problem.variables), "declared_constraints_checked": len(problem.constraints),
            "source_growth": growth, "PPP_to_glucose_ratio": ratio, "errors": errors}


def solve(solver, problem, source, case, *, interval, growth_floor=None):
    from stoika.optim.canonical import canonical_problem_dict, problem_digest
    from stoika.solvers.attestation import attest_solver_profile
    source_equality = validate_source_problem(problem, source, interval=interval, growth_floor=growth_floor)
    native = native_snapshot(solver)
    declared = declared_snapshot(problem)
    assert native == declared, {"native": digest(native), "declared": digest(declared)}
    attestation = attest_solver_profile(solver, PROFILE, required=tuple(PROFILE))
    COUNTS["Gurobi_optimizations"] += 1
    solution = solver.optimize()
    assert solution.status == "optimal" and solution.primals is not None, solution.status
    fluxes = {n: float(v) for n, v in solution.primals.items()}
    checks = check_solution(fluxes, float(solution.objective_value), problem, source,
                            interval=interval, growth_floor=growth_floor)
    record = {"case": case, "backend": "STRATA GurobiInterface", "status": solution.status,
              "objective": float(solution.objective_value), "objective_expression": dict(problem.objective.expression),
              "objective_direction": problem.objective.direction, "growth_floor": growth_floor,
              "interval_applied": interval, "fluxes": fluxes, "checks": checks,
              "source_to_P_equality": source_equality,
              "P_to_native_exact_named_math_equal": True,
              "native_named_snapshot": native, "native_snapshot_sha256": digest(native),
              "P_snapshot_sha256": digest(declared), "P_digest": problem_digest(problem),
              "canonical_problem": canonical_problem_dict(problem), "profile_attestation": attestation}
    dump(OUT / (case + ".json"), record)
    return record


def highs_reference(problem, source, case, *, interval):
    """Independent local LP translator, deliberately outside production adapters."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    names = [v.name for v in problem.variables]
    index = {name: i for i, name in enumerate(names)}
    eq, eq_rhs, ub, ub_rhs = [], [], [], []
    for row in problem.constraints:
        values = np.zeros(len(names))
        for name, coefficient in row.expression.items():
            values[index[name]] = coefficient
        if row.lb == row.ub:
            eq.append(values); eq_rhs.append(row.lb)
        else:
            if math.isfinite(row.ub):
                ub.append(values); ub_rhs.append(row.ub)
            if math.isfinite(row.lb):
                ub.append(-values); ub_rhs.append(-row.lb)
    c = np.array([problem.objective.expression.get(name, 0.0) for name in names])
    assert problem.objective.direction == "max"
    COUNTS["independent_SciPy_HiGHS_optimizations"] += 1
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = linprog(-c, A_ub=csr_matrix(ub) if ub else None, b_ub=np.array(ub_rhs) if ub else None,
                         A_eq=csr_matrix(eq), b_eq=np.array(eq_rhs),
                         bounds=[(v.lb, v.ub) for v in problem.variables], method="highs",
                         options={"presolve": False, "threads": 1,
                                  "primal_feasibility_tolerance": 1e-8, "dual_feasibility_tolerance": 1e-8})
    assert result.success and result.status == 0, result.message
    fluxes = dict(zip(names, map(float, result.x)))
    objective = float(c @ result.x)
    checks = check_solution(fluxes, objective, problem, source, interval=interval)
    record = {"case": case, "backend": "Independent local SciPy linprog / HiGHS", "status": int(result.status),
              "production_STRATA_adapter": False, "objective": objective, "fluxes": fluxes,
              "checks": checks, "requested_options_not_read_back": {"threads": 1, "presolve": False},
              "warnings": [str(w.message) for w in caught],
              "scope": "Local LP-only reference, not a STRATA backend, portability or biological validation claim."}
    dump(OUT / (case + ".json"), record)
    return record


def run():
    from stoika.io import load_model_auto_detect
    from stoika.optim.canonical import canonical_problem_dict
    from stoika.optim.constraints import OptimizationConstraint
    from stoika.optim.objective import OptimizationObjective
    from stoika.optim.problem_builder import ProblemBuilder
    protocol = verify_protocol()
    OUT.mkdir(parents=True, exist_ok=True)
    assert not (OUT / "physiology_report.json").exists(), "Do not overwrite a completed run."
    source = json.loads(SOURCE.read_text())
    source_growth = {r["id"]: float(r["objective_coefficient"]) for r in source["reactions"] if r.get("objective_coefficient", 0) != 0}
    arms, maxima, references, fva = {}, {}, {}, {}

    # --- actual source-backed API listing begins ---
    model = load_model_auto_detect(SOURCE)
    glucose = model.reactions.get_by_id("EX_glc__D_e")
    glucose.lower_bound = -GLUCOSE
    glucose.upper_bound = -GLUCOSE
    baseline = ProblemBuilder().build_fba_problem(model, representation="signed_net")
    published = deepcopy(baseline)
    published.add_constraint(OptimizationConstraint(
        "published_PPP_ratio_lower", {"G6PDH2r": 1.0, "GLCpts": -LOWER_RATIO}, lb=0.0))
    published.add_constraint(OptimizationConstraint(
        "published_PPP_ratio_upper", {"G6PDH2r": 1.0, "GLCpts": -UPPER_RATIO}, ub=0.0))
    # Both new constraints exist in P before either native solver is built.
    arms = {"baseline": baseline, "published_PPP_interval": published}
    for arm, problem in arms.items():
        assert problem.objective.expression == source_growth and problem.objective.direction == "max"
        validate_source_problem(problem, source, interval=arm != "baseline")
        dump(OUT / (arm + "_canonical_problem.json"), canonical_problem_dict(problem))
        native = make_solver(problem, "physiology_growth_" + arm)
        try:
            maxima[arm] = solve(native, problem, source, arm + "_growth", interval=arm != "baseline")
        finally:
            native.clear_problem()

    common_growth_floor = GROWTH_FRACTION * min(r["objective"] for r in maxima.values())
    for arm, original_problem in arms.items():
        problem = deepcopy(original_problem)
        problem.add_constraint(OptimizationConstraint("common_growth_floor", source_growth, lb=common_growth_floor))
        native = make_solver(problem, "physiology_FVA_" + arm)
        fva[arm] = {}
        try:
            for output, expression in OUTPUTS.items():
                fva[arm][output] = {}
                for direction in ("min", "max"):
                    problem.objective = OptimizationObjective(expression=dict(expression), direction=direction)
                    native.sync_from_abstract(problem)
                    COUNTS["supported_objective_sync_calls"] += 1
                    record = solve(native, problem, source, arm + "_" + output + "_" + direction,
                                   interval=arm != "baseline", growth_floor=common_growth_floor)
                    fva[arm][output][direction] = record
        finally:
            native.clear_problem()
    # --- actual source-backed API listing ends ---

    for arm, problem in arms.items():
        references[arm] = highs_reference(problem, source, arm + "_independent_HiGHS_growth", interval=arm != "baseline")
        assert abs(references[arm]["objective"] - maxima[arm]["objective"]) <= TOL
    assert maxima["published_PPP_interval"]["objective"] <= maxima["baseline"]["objective"] + TOL
    for arm in arms:
        for output in OUTPUTS:
            assert fva[arm][output]["min"]["objective"] <= fva[arm][output]["max"]["objective"] + TOL
    assert COUNTS == {"Gurobi_constructions": 4, "Gurobi_optimizations": 14,
                      "independent_SciPy_HiGHS_optimizations": 2, "supported_objective_sync_calls": 12}
    source_script = Path(__file__).read_text()
    listing = source_script.split("# --- actual source-backed API listing begins ---\n", 1)[1].split("    # --- actual source-backed API listing ends ---", 1)[0]
    listing = "\n".join(line[4:] if line.startswith("    ") else line for line in listing.splitlines()) + "\n"
    (OUT / "actual_api_listing.py").write_text(listing)
    all_results = list(maxima.values()) + list(references.values()) + [r for arm in fva.values() for output in arm.values() for r in output.values()]
    report = {
        "schema_version": 1, "status": "passed_checked_source_backed_constraint_transfer",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "protocol_path": str(PROTOCOL.relative_to(ROOT)), "protocol_sha256": sha(PROTOCOL),
        "protocol": protocol, "source_provenance_path": str(SOURCES.relative_to(ROOT)),
        "source_provenance_sha256": sha(SOURCES), "counts": COUNTS, "total_optimizations": 16,
        "growth_maxima": maxima, "independent_HiGHS_growth_references": references,
        "common_growth_floor": common_growth_floor, "growth_floor_rule": protocol["FVA"]["common_growth_floor_rule"],
        "FVA": fva, "absolute_check_tolerance": TOL,
        "largest_solution_residual": max(e for r in all_results for e in r["checks"]["errors"].values()),
        "results_summary": {arm: {"maximum_growth": maxima[arm]["objective"],
                                  "PPP_ratio_at_one_growth_optimum": maxima[arm]["checks"]["PPP_to_glucose_ratio"],
                                  "output_ranges": {output: [records["min"]["objective"], records["max"]["objective"]]
                                                    for output, records in fva[arm].items()}} for arm in arms},
        "interpretation": "Conditional feasible-flux-space effect of a published input relation in a core-model projection. No improved biological accuracy, experimental recreation or unique STRATA capability is claimed. FVA ranges are marginal extrema at a shared declared growth floor.",
        "implementation_sha256": protocol["implementation_sha256"], "driver_sha256": sha(Path(__file__)),
        "output_sha256": {str(p.relative_to(ROOT)): sha(p) for p in sorted(OUT.iterdir()) if p.is_file() and p.name not in ["physiology_report.json", "failure_report.json"]},
    }
    dump(OUT / "physiology_report.json", report, exclusive=True)
    print(json.dumps({"status": report["status"], "counts": COUNTS, "total_optimizations": 16,
                      "common_growth_floor": common_growth_floor, "results_summary": report["results_summary"],
                      "largest_residual": report["largest_solution_residual"], "report_sha256": sha(OUT / "physiology_report.json")}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", action="store_true", help="Freeze protocol only; no model/solver execution.")
    mode.add_argument("--run", action="store_true", help="Execute only after root review and host approval.")
    args = parser.parse_args()
    if args.prepare:
        prepare()
    else:
        try:
            run()
        except Exception:
            OUT.mkdir(parents=True, exist_ok=True)
            dump(OUT / "failure_report.json", {"status": "failed_or_incomplete_do_not_claim_pass",
                 "created_utc": datetime.now(timezone.utc).isoformat(), "counts_so_far": COUNTS,
                 "protocol_sha256": sha(PROTOCOL) if PROTOCOL.exists() else None,
                 "driver_sha256": sha(Path(__file__)), "traceback": traceback.format_exc()})
            raise
