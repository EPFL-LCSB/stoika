#!/usr/bin/env python
"""One variability analysis, measured end to end.

A variability analysis is the cleanest case this chapter has for the claim that
the three layers come apart. The biological condition theta and the mathematical
formulation phi are fixed and built ONCE; what follows is 2N independent
optimisations over that one formulation, differing only in which variable is
pushed and in which direction. Nothing couples them. So the execution layer is
free to run them in any order, on any number of workers, and the answer is the
same -- which is exactly what a framework that hides the execution layer cannot
exploit on the user's behalf.

Two levels, because they are not the same problem:

    LP    the continuous relaxation. Flux intervals only; this is ordinary FVA
          and it is what COBRApy can do.
    MILP  the thermodynamic problem. Flux intervals AND the variables that only
          exist once thermodynamics is in the formulation -- log
          concentrations and reaction Gibbs energies. No FBA tool has these to
          vary, which is the point of measuring them separately.

ACCOUNTING. One analysis is many native solves. The ledger reserves ONE entry
per analysis, because one analysis is one measured outcome, and the number of
native solves it contained is recorded on that entry as
``internal_native_solves`` rather than hidden. A run that cannot say how many
times it called the solver is not accounted for, whatever its reserved count.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))

SLUG = "publication_panel_v1"
CFG = ROOT / "configs/strata/benchmark/publication_panel"
OUT = ROOT / "results/strata/benchmark/publication_panel/raw_variability"
REG = {r["case_id"]: r for r in
       json.loads((CFG / "publication_panel_registry.json").read_text())}

#: Targets are sampled deterministically when a model is too large to vary in
#: full at every worker count. Evenly spaced over the SORTED id list, so the
#: sample is reproducible from the model file alone -- no seed, no shuffle, and
#: the same reactions in every arm of every comparison.
#: Both LP arms run at this feasibility/optimality tolerance. It is COBRApy's
#: own live setting, read off its Gurobi model, not a value chosen here.
LP_TOLERANCE = 1e-7

#: The continuous policy, applied IDENTICALLY to both arms.
#:
#: This exists for the same reason MILP_POLICIES does, and its absence was a
#: real defect: the LP arms were compared with COBRApy on Presolve=0 (optlang's
#: Configuration defaults presolve=False, whose setter writes 0) and STRATA on
#: Gurobi's default -1. Two frameworks at two presolve settings is not a
#: comparison of frameworks, and the integer arms have had an apparatus to
#: prevent exactly this since 2026-09-14 while the continuous arms had none.
LP_POLICY: dict[str, Any] = {
    "Presolve": 0,
    "Method": 0,          # primal simplex; the objective-only change keeps the
                          # previous basis primal feasible
    "Threads": 1,
    "FeasibilityTol": LP_TOLERANCE,
    "OptimalityTol": LP_TOLERANCE,
}

#: The integer policies, applied IDENTICALLY to both frameworks.
#:
#: A bar chart comparing two frameworks at two different solver policies is not
#: a comparison of frameworks. The first draft of this measurement had STRATA on
#: DEFAULT_MILP_CONFIG -- which silently adds ScaleFlag=2, IntegralityFocus=1
#: and a 100x tighter MIP gap -- against pyTFA on Gurobi's defaults, and read
#: the difference as STRATA being slower. It is not: at ``strict`` STRATA is
#: faster, at ``loose`` it is slower, and the interesting quantity is how much
#: each framework pays for rigour.
#:
#: ``loose``  what pyTFA runs if left alone: Gurobi's own MIP defaults.
#: ``strict`` the rigour this project reports under -- presolve off after it was
#:            caught returning a wrong optimum with a matching bound, a MIP gap
#:            100x tighter, integer feasibility 4 orders tighter, and Gurobi
#:            asked to prioritise integrality.
#: FeasibilityTol and OptimalityTol are DECLARED here, and their absence was
#: the same defect this dict exists to prevent -- one arm measured at a
#: tolerance the other never saw.
#:
#: The STRATA arm drives its endpoints through the FVA worker, whose
#: DEFAULT_FVA_SOLVER_PARAMS_GUROBI hard-codes FeasibilityTol=OptimalityTol=
#: 1e-9. That is Gurobi's MINIMUM permitted value, not a rigorous choice: the
#: solver's own default is 1e-6 and this project's LP arm declares 1e-7. The
#: pyTFA arm goes through pyTFA's own `_variability_analysis_element`, which
#: never sees those worker defaults, so it ran at 1e-6. The integer panel was
#: therefore STRATA at 1e-9 against pyTFA at 1e-6 -- three orders of magnitude
#: tighter on one side, undeclared on both.
#:
#: On yeast it did more than cost time. With the fraction-of-optimum row pinning
#: the objective to within 4.6e-7 of its optimum, 1e-9 made every
#: log-concentration endpoint INFEASIBLE: 99 of 100 envelopes came back empty
#: and the run reported success. Measured on that exact model file, changing
#: nothing else: 1e-9 and 1e-8 give 0/5 endpoints, 1e-7 gives 5/5 in 10.6 s,
#: 1e-6 gives 5/5 in 80.5 s. 1e-7 is both feasible and the fastest of the
#: three, and it is what the LP arm already declares.
MILP_POLICIES: dict[str, dict[str, Any]] = {
    "loose": {"Presolve": -1, "Method": 0, "Threads": 1, "Seed": 0,
              "MIPGap": 1e-4, "IntFeasTol": 1e-5, "NumericFocus": 0,
              "FeasibilityTol": 1e-6, "OptimalityTol": 1e-6},
    "strict": {"Presolve": 0, "Method": 0, "Threads": 1, "Seed": 0,
               "MIPGap": 1e-6, "IntFeasTol": 1e-9, "NumericFocus": 1,
               "IntegralityFocus": 1,
               "FeasibilityTol": LP_TOLERANCE, "OptimalityTol": LP_TOLERANCE},
}

FULL_IF_AT_MOST = 3000
SAMPLE_SIZE = 400


def sampled_targets(ids: list[str], limit: int | None) -> tuple[list[str], dict]:
    ids = sorted(ids)
    if limit is None or len(ids) <= limit:
        return ids, {"rule": "all targets", "n_available": len(ids),
                     "n_used": len(ids), "sampled": False}
    step = len(ids) / limit
    picked = [ids[int(i * step)] for i in range(limit)]
    picked = sorted(dict.fromkeys(picked))
    return picked, {"rule": f"evenly spaced over the sorted id list, every "
                            f"{step:.3f} ids", "n_available": len(ids),
                    "n_used": len(picked), "sampled": True}


#: The declared physiological medium, and the +/-100 bound ceiling, are
#: properties of the PROBLEM -- not of the arch phase that happened to
#: introduce them. Figures 2 and 3 apply them; until 2026-09-21 the variability
#: arms did not, so Figure 4 was measured on the raw canonical model: +/-1000
#: bounds, 3,207 reactions past the ceiling on iJO1366, and whatever exchange
#: set the file shipped with. Two figures of the same chapter then described
#: two different organisms' worth of constraint, which is the exact
#: contradiction this phase was opened to prevent.
#:
#: Applied to EVERY arm, before the problem is built, because bounds are baked
#: in at build time -- applying them afterwards leaves the emitted problem
#: carrying the file's values.
def apply_declared_medium(model, case_id: str) -> dict:
    """Declared medium + clamp, with a fingerprint so parity is checkable."""
    import sys as _sys
    _arch = str(ROOT / "scripts/strata/benchmark")
    if _arch not in _sys.path:
        _sys.path.insert(0, _arch)
    import arch_medium as MED

    report = MED.apply_medium(model, case_id)
    return {"medium": report,
            "exchange_fingerprint": MED.exchange_fingerprint(model),
            "max_abs_bound": MED.MAX_ABS_BOUND}


def build_strata(case_id: str, thermo: bool):
    import strata_measure_tfa_strata as S
    import strata_measure_first_answer as FA
    from stoika.io import load_model_auto_detect
    from stoika.core.thermo_model import ThermoModel
    from stoika.model_setup.thermo_setup import (ThermoSetupConfig,
                                                     setup_thermo_model)

    base = load_model_auto_detect(str(ROOT / REG[case_id]["canonical_path"]))
    if not thermo:
        tm = ThermoModel(id_or_model=base, name=f"vva_{case_id}")
        tm._vva_medium = apply_declared_medium(tm, case_id)
        return tm
    refs = S.REFERENCES_BY_CASE.get(case_id, S.REFERENCES)
    ref = next((r for r in refs if r.endswith("_matched")), None) or next(iter(refs))
    spec = refs[ref]
    cfg = ThermoSetupConfig(thermo_data_filepath=spec["thermo_json"],
                            compartment_data_filepath=spec["compartments"],
                            lexicon_filepath=spec.get("lexicon"))
    tm = setup_thermo_model(base, cfg, model_name_suffix=f"vva_{case_id}").thermo_model
    tm.prepare_thermo_data(assume_input_dgf_units=tm.thermo_db_units)
    tm._preserve_thermo_during_build = True
    tm._vva_reference = ref
    # After prepare_thermo_data, which reads thermodynamic data and not bounds,
    # and before any problem is built from this model.
    tm._vva_medium = apply_declared_medium(tm, case_id)
    return tm


def run_strata(case_id: str, level: str, variable: str, workers: int,
               limit: int | None, policy: str = "strict",
               preprocessing: bool = False) -> dict:
    from stoika.analysis.variability_analysis import variable_variability_analysis
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG, SolverConfig
    import perf_bench as B

    # Three levels, not two. ``milp_nothermo`` carries the directionality
    # binaries and ZERO Gibbs rows -- the level that separates the cost of
    # integrality from the cost of thermodynamics, which are otherwise
    # confounded in any FBA-versus-TFA comparison.
    thermo = level == "milp"
    integer = level in ("milp", "milp_nothermo")
    t0 = time.monotonic()
    tm = build_strata(case_id, thermo)
    build_s = time.monotonic() - t0

    if variable == "flux":
        ids = [r.id for r in tm.reactions]
    elif variable == "log_concentration":
        ids = [m.id for m in tm.metabolites]
    else:                                   # dg_actual / dg_std
        ids = [r.id for r in tm.reactions
               if (getattr(r, "thermo", None) or {}).get("is_thermo_calculated")]
    targets, sampling = sampled_targets(ids, limit)

    # DEFAULT_MILP_CONFIG ships Presolve=2, which is the setting that was
    # caught returning a wrong optimum with a matching bound on the PUB_SC
    # thermodynamic MILP. Every worker in this analysis therefore takes
    # Presolve=0, the same certified setting the panel's integer arms use.
    if integer:
        pol = MILP_POLICIES[policy]
        # The gurobi block is REPLACED, not merged: DEFAULT_MILP_CONFIG carries
        # ScaleFlag=2, which costs this analysis 2.7x on its own and is not part
        # of either declared policy. A parameter that is not in the policy is
        # not applied to one arm and withheld from the other.
        cfg = DEFAULT_MILP_CONFIG.model_copy(update={
            "milp_gap_relative": pol["MIPGap"],
            "milp_integer_feasibility_tolerance": pol["IntFeasTol"],
            "solver_specific_params": {"gurobi": dict(pol)}})
    else:
        # MATCHED to what COBRApy actually runs, read off its live Gurobi model
        # rather than assumed: FeasibilityTol and OptimalityTol both 1e-7. An
        # earlier draft pinned STRATA to 1e-9 against COBRApy's 1e-7, which is
        # not a comparison -- tighter tolerances buy more simplex iterations.
        # Method 0 is primal simplex, which is also what COBRApy's model runs.
        # It matters more here than it looks: between two endpoints only the
        # OBJECTIVE changes, so the previous optimal basis is still primal
        # feasible and primal simplex resumes from it in a handful of pivots.
        # Gurobi's automatic choice does not know the sequence is a warm-start
        # chain and may pick a method that throws that basis away.
        cfg = SolverConfig(output_verbosity_level=0, time_limit_sec=60,
                           lp_optimality_tolerance=LP_TOLERANCE,
                           lp_feasibility_tolerance=LP_TOLERANCE,
                           solver_specific_params={"gurobi": dict(LP_POLICY)})
    t0 = time.monotonic()
    # The integer arm builds pyTFA's formulation shape so the pipeline
    # comparison varies the implementation and not the problem; see
    # an unpublished evidence note
    # ``preprocessing`` defaults OFF, and that default is the comparison.
    #
    # STRATA's FVA preprocessing derives enzyme subsets from the kernel of S
    # and folds 55 % of the endpoints out analytically. Neither COBRApy nor
    # pyTFA does anything of the kind -- both arms below solve two LPs for
    # every single target, and say so. Leaving it on therefore compares a
    # REDUCTION ALGORITHM against two tools that have none, which answers a
    # different question than "what does this architecture cost". Worse, the
    # reduction's cost is serial and its saving is parallel, so the arm it
    # flatters at one worker it penalises at sixteen: measured 1.12x faster
    # at w=1 and 2.71x slower at w=16.
    #
    # With it off, all three arms issue exactly 2 solves per target and the
    # only thing varying is the construction/execution interface. The
    # reduction is a real STRATA capability and gets its own figure; it does
    # not belong inside the like-for-like panel.
    # See an unpublished evidence note
    df = variable_variability_analysis(
        thermo_model=tm, variable_type=variable, targets=targets,
        processes=workers, solver_interface_prototype=GurobiInterface(),
        solver_config=cfg, lp_relaxation_only=not integer,
        tfba_representation="compact" if thermo else "explicit_net",
        use_fva_preprocessing=preprocessing,
        enable_cache=False)
    analysis_s = time.monotonic() - t0

    # the count of problems actually solved, not an assumed two per row.
    # The fallback used to be `2 * len(df)`, which INVENTED a count: a run in
    # which the compact representation could express none of its flux targets
    # solved nothing in 1.03 s and reported 200 calls. A missing attribute
    # means the analysis did not say what it did, and that is not something to
    # guess in a record that exists to be compared against another framework.
    if "solver_calls" not in df.attrs:
        raise RuntimeError(
            "the analysis returned no solver_calls attribute, so the number of "
            "problems it solved is unknown; refusing to assume two per result "
            "row in a record used for a framework comparison")
    solver_calls = df.attrs["solver_calls"]
    removed = df.attrs.get("endpoints_removed_by_preprocessing", 0)
    lo = df["minimum"] if "minimum" in df else df.iloc[:, 0]
    hi = df["maximum"] if "maximum" in df else df.iloc[:, 1]
    widths = (hi - lo).tolist()
    return {
        "build_seconds": build_s, "analysis_seconds": analysis_s,
        "targets": sampling, "internal_native_solves": solver_calls,
        "solver_calls": solver_calls,
        "endpoints_removed_by_preprocessing": removed,
        "fva_preprocessing": preprocessing,
        "declared_medium": getattr(tm, "_vva_medium", None),
        "n_results": len(df),
        "reference": getattr(tm, "_vva_reference", None),
        "interval_widths": widths,
        "width_summary": _summary(widths),
        "profile": B.PROFILES["N_BASE_CERTIFIED" if integer else "N_BASE"],
        "lp_tolerance": None if integer else LP_TOLERANCE,
        "milp_policy": policy if integer else None,
        "milp_policy_values": MILP_POLICIES[policy] if integer else None,
        "carries_thermodynamics": thermo,
    }


#: pyTFA's DGo bounds per case, read once per process
_PYTFA_DGO_CACHE: dict[str, dict[str, tuple[float, float]]] = {}

#: pyTFA reports Gibbs energies in kcal/mol; this package works in kJ/mol.
KCAL_TO_KJ = 4.184
#: the 95 % factor both sides apply to a 1-sigma uncertainty
DG_CI_FACTOR = 1.96


def pytfa_thermo_overlay(tm, case_id: str) -> dict:
    """Put pyTFA's Gibbs numbers onto a STRATA model, for a matched comparison.

    Once units are reconciled the two tools agree on the Gibbs MEANS. What they
    do not agree on is the UNCERTAINTY: on yeast STRATA's sigma is several times
    pyTFA's for the reactions that matter, which makes its DGSTD boxes wider,
    its relaxation weaker, and its branch-and-bound tree larger. Measured on
    yeast, 60 endpoints: 4315.4 ms and 147.18 nodes per endpoint on STRATA's own
    numbers against 616.4 ms and 6.67 nodes on pyTFA's -- a 7x difference that
    has nothing to do with either implementation.

    So a workflow comparison that wants to isolate the implementation has to
    hold the thermodynamics fixed too, not only the formulation. This reads
    pyTFA's own DGo bounds off its built model, converts them, and writes the
    implied mean and 1-sigma onto the STRATA reactions.

    Returns a record of what was copied, so a run can state it rather than
    imply it.
    """
    # Cached across calls in a process. Reading pyTFA's numbers means BUILDING
    # a pyTFA model, and charging that to the STRATA arm's build clock would
    # report pyTFA's own construction cost as STRATA's -- it inflated the
    # matched-thermo build from 3.6 s to 27.5 s on iJO1366 and from 10.0 s to
    # 199.4 s on Recon3D. The overlay is reference data, not work the arm does.
    cached = _PYTFA_DGO_CACHE.get(case_id)
    if cached is None:
        ptm = _build_pytfa_model(case_id)
        pg = ptm.solver.problem
        pg.update()
        cached = {}
        for v in pg.getVars():
            if v.VarName.startswith("DGo_") and abs(v.LB) < 1e29 and abs(v.UB) < 1e29:
                cached[v.VarName[len("DGo_"):]] = (v.LB, v.UB)
        _PYTFA_DGO_CACHE[case_id] = cached
    pg = None

    supplied, copied, skipped = 0, 0, 0
    for rxn in tm.reactions:
        bounds = cached.get(rxn.id)
        if bounds is None:
            continue
        lb, ub = bounds
        supplied += 1
        thermo = getattr(rxn, "thermo", None)
        if not thermo or not thermo.get("is_thermo_calculated"):
            # pyTFA constrains a reaction STRATA does not; adding it here would
            # change STRATA's coverage, which is a separate axis
            skipped += 1
            continue
        mid = 0.5 * (lb + ub) * KCAL_TO_KJ
        half = 0.5 * (ub - lb) * KCAL_TO_KJ
        thermo["dG_prime_o_r"] = mid
        thermo["dG_prime_o_r_unc"] = half / DG_CI_FACTOR if half > 0 else 0.0
        copied += 1
    tm._preserve_thermo_during_build = True
    return {"source": "pytfa", "reactions_pytfa_constrains": supplied,
            "copied_onto_strata": copied,
            "pytfa_only_not_added": skipped,
            "units": "pyTFA kcal/mol converted to kJ/mol",
            "note": ("means agree once units are reconciled; the uncertainties "
                     "do not, and that is what this overlay equalises")}


def run_cobra(case_id: str, workers: int, limit: int | None) -> dict:
    import cobra
    from cobra.flux_analysis import flux_variability_analysis

    t0 = time.monotonic()
    m = cobra.io.load_json_model(str(ROOT / REG[case_id]["canonical_path"]))
    med = apply_declared_medium(m, case_id)    # before the native model exists
    m.tolerance = LP_TOLERANCE                 # stated, not inherited
    m.slim_optimize()                          # force the native model to exist
    gm = m.solver.problem
    for k, v in LP_POLICY.items():
        gm.setParam(k, v)
    build_s = time.monotonic() - t0
    targets, sampling = sampled_targets([r.id for r in m.reactions], limit)

    t0 = time.monotonic()
    df = flux_variability_analysis(m, reaction_list=targets,
                                   fraction_of_optimum=1.0, processes=workers)
    analysis_s = time.monotonic() - t0
    widths = (df["maximum"] - df["minimum"]).tolist()
    return {"build_seconds": build_s, "analysis_seconds": analysis_s,
            "targets": sampling,
            # COBRApy solves every target: no preprocessing removes any, so for
            # this arm the count really is 2 per result row. STRATA's is NOT --
            # see solver_calls there.
            "internal_native_solves": 2 * len(df),
            "solver_calls": 2 * len(df),
            "endpoints_removed_by_preprocessing": 0,
            "n_results": len(df), "interval_widths": widths,
            "lp_policy": dict(LP_POLICY), "declared_medium": med,
            "lp_tolerance": LP_TOLERANCE, "width_summary": _summary(widths)}


def run_pytfa(case_id: str, workers: int, limit: int | None,
              policy: str = "strict", thermo: bool = True) -> dict:
    """pyTFA, at the thermodynamic level or with the thermodynamics removed.

    ``thermo=False`` is the FRAMEWORK comparison: the directionality binaries
    and nothing else. It is not simply "skip prepare/convert" -- pyTFA builds
    its integer structure inside convert(), so the no-thermo problem is built
    the same way and then emptied of thermodynamics:

      * the metabolite annotation loop is NOT run, so MetaboliteThermo finds
        no data and leaves deltaGf_std at its 1e3 sentinel. That sentinel
        fails the reaction gate (no Gibbs rows at all) while passing the
        metabolite gate (a LogConcentration column per metabolite anyway);
      * the build then REFUSES if any reaction still carries thermodynamics;
      * the orphan LC_ columns are stripped through pyTFA's own
        ``Model.remove_variable``, which keeps its ``_var_dict`` consistent
        with optlang's -- removing them from optlang alone kills the next
        solve with ``KeyError: 'LC_...'`` rather than at removal time.

    All of that already exists, gated and tested, in arch_registry; it is
    reused here rather than written a second time.
    """
    import csv

    import cobra
    import pytfa
    from pytfa.analysis.variability import _variability_analysis_element
    import strata_measure_tfa_pytfa as P

    pkg = P.CASE_PACKAGE[case_id]
    t0 = time.monotonic()
    if not thermo:
        import sys as _sys
        _arch = str(ROOT / "scripts/strata/benchmark")
        if _arch not in _sys.path:
            _sys.path.insert(0, _arch)
        import arch_registry as AR
        # applies the declared medium before prepare/convert, refuses if any
        # reaction is still thermodynamic, and strips the orphan LC columns
        tm, _ = AR._build_nothermo(case_id, "pytfa", strip_thermo=True)
        import arch_medium as MED
        # The same fingerprint the other arms record, so "both arms ran the
        # same medium" is a checkable claim rather than an assumption.
        med = {"medium": getattr(tm, "_arch_medium", None),
               "exchange_fingerprint": MED.exchange_fingerprint(tm),
               "max_abs_bound": MED.MAX_ABS_BOUND,
               "stripped_thermo_columns": getattr(tm, "_arch_stripped", None)}
    else:
        m = cobra.io.load_json_model(str(ROOT / REG[case_id]["canonical_path"]))
        med = apply_declared_medium(m, case_id)   # before prepare/convert
        db = P.read_thermo_db(Path(pkg["thermo"]))
        with open(pkg["lexicon"], newline="") as fh:
            lex = {row[0]: row[1] for row in csv.reader(fh)
                   if len(row) >= 2 and row[1] and row[1] != "seed_id"}
        for met in m.metabolites:
            sid = lex.get(met.id)
            if sid and sid in db["metabolites"]:
                met.annotation["seed_id"] = sid
        comp = (P.compartments_in_pytfa_convention(Path(pkg["compartments"]))
                if pkg.get("transpose")
                else json.loads(Path(pkg["compartments"]).read_text()))
        tm = pytfa.ThermoModel(db, m)
        tm.compartments = comp
        tm.prepare()
        tm.convert()

    # MATCH the integer arm's solver policy. Left alone, pyTFA runs at Gurobi's
    # defaults while STRATA runs the certified profile, and the bars then
    # compare two different amounts of work. Both knobs that matter here ARE
    # reachable through optlang's public Configuration -- presolve=False writes
    # Presolve=0, lp_method='primal' writes Method=0 -- so this is a matched
    # setting, not an escape hatch. Which of the two settings is used is
    # recorded on the record.
    pol = MILP_POLICIES[policy]
    gm = tm.solver.problem
    # optlang's public Configuration reaches two of these -- presolve and
    # lp_method -- and nothing else in the policy. The rest are set on the raw
    # Gurobi model. Which route each parameter took is recorded, because
    # "reachable through the framework's own API" is exactly the property this
    # chapter is about.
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
    build_s = time.monotonic() - t0

    # pyTFA's own ``variability_analysis`` takes no target list -- it varies
    # every reaction -- and its loop is sequential whatever ``proc_num`` says.
    # Calling it directly would compare a sampled STRATA run against a full
    # pyTFA one, which is not a comparison. Its per-element routine is public,
    # so the same deterministic targets go through pyTFA's own code.
    targets, sampling = sampled_targets([r.id for r in tm.reactions], limit)
    t0 = time.monotonic()
    lo, hi = {}, {}
    for rid in targets:
        var = tm.reactions.get_by_id(rid)
        lo[rid] = _variability_analysis_element(tm, var, "min")
        hi[rid] = _variability_analysis_element(tm, var, "max")
    analysis_s = time.monotonic() - t0
    widths = [hi[r] - lo[r] for r in targets]
    sampling["rule"] += ("; driven through pyTFA's own "
                         "_variability_analysis_element, because its top-level "
                         "entry point takes no target list and is sequential")
    return {"build_seconds": build_s, "analysis_seconds": analysis_s,
            "targets": sampling, "declared_medium": med,
            "carries_thermodynamics": thermo,
            # pyTFA varies every target it is given, twice; nothing is folded
            # out, which is the footing the STRATA arm is now held to as well.
            "solver_calls": 2 * len(targets),
            "endpoints_removed_by_preprocessing": 0,
            "fva_preprocessing": False,
            "internal_native_solves": 2 * len(targets), "n_results": len(targets),
            "solver_policy": applied, "milp_policy": policy,
            "milp_policy_values": dict(MILP_POLICIES[policy]),
            "interval_widths": widths, "width_summary": _summary(widths)}


def _summary(w: list[float]) -> dict:
    import statistics as st
    finite = [x for x in w if x == x and abs(x) < float("inf")]
    if not finite:
        return {"n": 0}
    finite_sorted = sorted(finite)
    q = lambda p: finite_sorted[min(len(finite_sorted) - 1,  # noqa: E731
                                    int(p * len(finite_sorted)))]
    return {"n": len(finite), "min": finite_sorted[0], "max": finite_sorted[-1],
            "median": st.median(finite), "mean": st.fmean(finite),
            "q25": q(0.25), "q75": q(0.75),
            "n_zero_width": sum(1 for x in finite if abs(x) < 1e-9)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--framework", required=True,
                    choices=("strata", "cobra", "pytfa", "native", "optlang"),
                    help="'native' and 'optlang' are the isolation arms: one "
                         "problem, two execution paths")
    ap.add_argument("--problem-source", default="strata",
                    choices=("strata", "pytfa"),
                    help="whose formulation the isolation arms both solve")
    ap.add_argument("--case", required=True)
    ap.add_argument("--level", default="lp",
                    choices=("lp", "milp", "milp_nothermo"),
                    help="milp carries thermodynamics; milp_nothermo carries "
                         "the directionality binaries and zero Gibbs rows")
    ap.add_argument("--variable", default="flux",
                    choices=("flux", "log_concentration", "dg_actual", "dg_std"))
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--limit", type=int, default=None,
                    help="deterministic target cap; omit for all targets")
    ap.add_argument("--policy", default="strict", choices=sorted(MILP_POLICIES),
                    help="integer solver policy, applied identically to both "
                         "frameworks")
    ap.add_argument("--fva-preprocessing", action="store_true",
                    help="STRATA only: enable kernel-based subset reduction. "
                         "OFF by default, because neither COBRApy nor pyTFA "
                         "has an equivalent and the like-for-like panels must "
                         "vary the interface, not the algorithm. Turn it on "
                         "for the figure that is ABOUT the reduction.")
    ap.add_argument("--rep", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    # Figures 4-6 are measured under their OWN phase. The follow-up
    # ledger spent 1,024 of its 1,200 calls and its binding cannot be
    # re-capped -- strata_ledger.bind refuses, which is what it is for.
    # See strata_ledger_figures for why this work supersedes rather
    # than continues the 14 September populations.
    import strata_ledger_figures as PL
    PL.start()
    if not PL.may_launch_numerical():
        raise SystemExit("the follow-up window is closed; renew it before measuring")

    aid = PL.reserve("measured", "lp" if a.level == "lp" else "milp",
                     framework=a.framework, case_id=a.case,
                     task="variability", operation=f"{a.level}:{a.variable}",
                     repetition=a.rep, run_id="strata_variability")
    PL.native_started(aid)

    rec = {"framework": a.framework, "case": a.case, "level": a.level,
           "variable": a.variable, "workers": a.workers, "rep": a.rep,
           "policy": a.policy, "problem_source": a.problem_source,
           "fva_preprocessing": bool(a.fva_preprocessing),
           "attempt_id": aid, "pid": os.getpid(),
           "canonical_sha256": REG[a.case]["canonical_sha256"]}
    try:
        if a.framework == "strata":
            rec.update(run_strata(a.case, a.level, a.variable, a.workers,
                                  a.limit, a.policy,
                                  preprocessing=a.fva_preprocessing))
        elif a.framework == "cobra":
            if a.level != "lp" or a.variable != "flux":
                raise SystemExit("COBRApy varies fluxes at the LP level only")
            rec.update(run_cobra(a.case, a.workers, a.limit))
        elif a.framework == "pytfa":
            # Two integer levels, and they answer different questions.
            # milp           -- the TFA comparison, both arms thermodynamic.
            # milp_nothermo  -- the FRAMEWORK comparison: directionality
            #                   binaries, zero Gibbs rows, no thermodynamic
            #                   columns on either side.
            if a.level not in ("milp", "milp_nothermo"):
                raise SystemExit("the pyTFA arm is the MILP comparator "
                                 "(--level milp or milp_nothermo)")
            if a.variable != "flux":
                raise SystemExit("pyTFA's entry point varies reactions only")
            rec.update(run_pytfa(a.case, a.workers, a.limit, a.policy,
                                 thermo=(a.level == "milp")))
        else:
            rec.update(run_identical(a.case, a.framework, a.workers, a.limit,
                                     a.policy, a.problem_source, a.level))
        rec["total_seconds"] = rec["build_seconds"] + rec["analysis_seconds"]
        PL.finish(aid, "completed", status="ok")
    except Exception as exc:                                   # noqa: BLE001
        rec["error"] = f"{type(exc).__name__}: {exc}"
        PL.finish(aid, "failed", status=type(exc).__name__)

    dest = Path(a.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    # the widths are the bulk of the record; keep them, but out of the summary
    dest.write_text(json.dumps(rec, indent=2) + "\n")
    print(json.dumps({k: v for k, v in rec.items()
                      if k not in ("interval_widths",)}, indent=2, default=str))
    return 0 if "error" not in rec else 1



# --------------------------------------------------------------------------
# The isolation arm: ONE problem, two execution paths.
#
# Everything above compares two PIPELINES -- each framework builds its own
# problem and then solves it. That conflates two different things: what the
# redesigned three-layer architecture buys, and what STRATA's formulation adds
# on top of pyTFA's (a net column, a directionality binary, a correlated
# Gibbs-uncertainty block pyTFA does not model at all, and wider thermodynamic
# coverage). A framework solving a bigger problem more slowly has not been shown
# to be slower.
#
# So this arm holds the problem EXACTLY fixed. One native model is built once
# and written to one file. Both arms read that same file, apply the same solver
# parameters, and drive the same endpoints -- one through optlang's objective
# API, the way pyTFA does, and one through the native interface, the way STRATA
# does. Same matrix, same rows, same columns, same solver, same settings. The
# only thing that differs is the path from "maximise this variable" to "the
# solver ran", which is the layer the chapter is about.
# --------------------------------------------------------------------------

def _write_reference_problem(case_id: str, source: str, policy: str,
                             limit: int | None,
                             level: str = "milp") -> tuple[str, list[str], dict]:
    """Build ONE problem from the named source and serialise it.

    Both levels are worth isolating. At ``milp`` each solve is expensive enough
    to swamp any per-endpoint framework cost; at ``lp`` a solve is a few
    milliseconds and the framework's own work is no longer negligible. Where the
    abstraction costs anything is as much the finding as how much.
    """
    import tempfile

    if source == "strata":
        thermo = level == "milp"
        tm = build_strata(case_id, thermo)
        from stoika.optim.problem_builder import ProblemBuilder
        from stoika.solvers import GurobiInterface
        from stoika.solvers.config import DEFAULT_MILP_CONFIG
        builder = ProblemBuilder()
        ap = (builder.build_tfba_problem(tm, representation="compact") if thermo
              else builder.build_fba_problem(tm, representation="signed_net"))
        si = GurobiInterface(model_name=f"identical_{case_id}")
        si.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
        gm = si._solver_problem
    else:
        # apply_medium=True, explicitly: the STRATA-sourced reference problem
        # gets the declared medium through build_strata, so the pyTFA-sourced
        # one must too. Left at its default the two reference problems would
        # differ in their bounds, and the isolation arms would be comparing
        # execution paths across two different feasible sets.
        ptm = _build_pytfa_model(case_id, apply_medium=True)
        gm = ptm.solver.problem
    gm.update()

    fh = tempfile.NamedTemporaryFile(suffix=".lp", delete=False)
    fh.close()
    gm.write(fh.name)
    names = sorted(v.VarName for v in gm.getVars())
    # targets are drawn from the WRITTEN model, so both arms address variables
    # that provably exist in the file they each read
    targets, sampling = sampled_targets(names, limit)
    structure = {"vars": gm.NumVars, "rows": gm.NumConstrs, "nnz": gm.NumNZs,
                 "binaries": gm.NumBinVars, "problem_source": source,
                 "lp_file_bytes": Path(fh.name).stat().st_size}
    return fh.name, targets, {"targets": sampling, "structure": structure}


def _build_pytfa_model(case_id: str, apply_medium: bool = False):
    """Build pyTFA's thermodynamic model.

    ``apply_medium`` is additive and defaults to False, so every existing
    caller is unaffected. When True the declared physiological medium is
    applied to the COBRApy model BEFORE prepare()/convert(), because those bake
    the bounds into the emitted problem -- applying it afterwards would leave
    the problem carrying whatever the file shipped with.
    """
    import csv as _csv

    import cobra
    import pytfa
    import strata_measure_tfa_pytfa as P

    pkg = P.CASE_PACKAGE[case_id]
    m = cobra.io.load_json_model(str(ROOT / REG[case_id]["canonical_path"]))
    medium_report = None
    if apply_medium:
        sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))
        import arch_medium as MED
        medium_report = MED.apply_medium(m, case_id)
    db = P.read_thermo_db(Path(pkg["thermo"]))
    with open(pkg["lexicon"], newline="") as fh:
        lex = {r[0]: r[1] for r in _csv.reader(fh)
               if len(r) >= 2 and r[1] and r[1] != "seed_id"}
    for met in m.metabolites:
        sid = lex.get(met.id)
        if sid and sid in db["metabolites"]:
            met.annotation["seed_id"] = sid
    comp = (P.compartments_in_pytfa_convention(Path(pkg["compartments"]))
            if pkg.get("transpose")
            else json.loads(Path(pkg["compartments"]).read_text()))
    tm = pytfa.ThermoModel(db, m)
    tm.compartments = comp
    tm.prepare()
    tm.convert()
    tm._arch_medium = medium_report
    return tm


def run_identical(case_id: str, path: str, workers: int, limit: int | None,
                  policy: str, source: str, level: str = "milp") -> dict:
    """Drive identical endpoints on an identical model through one of two paths.

    ``path`` is ``native`` (gurobipy directly, STRATA's route) or ``optlang``
    (through optlang's objective API, pyTFA's route).
    """
    import gurobipy as gp

    lp_path, targets, meta = _write_reference_problem(case_id, source, policy,
                                                     limit, level)
    pol = dict(MILP_POLICIES[policy])
    if level == "lp":
        # an LP has no integer knobs to match; keep the two that mean something
        pol = {"Presolve": pol["Presolve"], "Method": pol["Method"],
               "Threads": 1, "Seed": 0,
               "FeasibilityTol": LP_TOLERANCE, "OptimalityTol": LP_TOLERANCE}

    t0 = time.monotonic()
    if path == "native":
        gm = gp.read(lp_path)
        gm.setParam("OutputFlag", 0)
        for k, v in pol.items():
            gm.setParam(k, v)
        load_s = time.monotonic() - t0
        t0 = time.monotonic()
        lo, hi = {}, {}
        for name in targets:
            var = gm.getVarByName(name)
            for sense, store in ((gp.GRB.MAXIMIZE, hi), (gp.GRB.MINIMIZE, lo)):
                gm.setObjective(gp.LinExpr(var), sense)
                gm.optimize()
                store[name] = gm.ObjVal if gm.Status == gp.GRB.OPTIMAL else float("nan")
        analysis_s = time.monotonic() - t0
        effective = {k: gm.getParamInfo(k)[2] for k in pol}
    else:
        from optlang import gurobi_interface as OG
        raw = gp.read(lp_path)
        raw.setParam("OutputFlag", 0)
        model = OG.Model(problem=raw)
        # the same parameters, applied where they are reachable and on the raw
        # model where they are not -- optlang's Configuration writes only 7 of
        # them, which is itself part of what this panel is measuring
        for k, v in pol.items():
            model.problem.setParam(k, v)
        load_s = time.monotonic() - t0
        t0 = time.monotonic()
        by_name = {v.name: v for v in model.variables}
        lo, hi = {}, {}
        for name in targets:
            var = by_name.get(name)
            if var is None:
                lo[name] = hi[name] = float("nan")
                continue
            for direction, store in (("max", hi), ("min", lo)):
                model.objective = OG.Objective(var, direction=direction)
                model.optimize()
                store[name] = (model.objective.value
                               if model.status == "optimal" else float("nan"))
        analysis_s = time.monotonic() - t0
        effective = {k: model.problem.getParamInfo(k)[2] for k in pol}

    Path(lp_path).unlink(missing_ok=True)
    widths = [hi[n] - lo[n] for n in targets]
    return {"build_seconds": load_s, "analysis_seconds": analysis_s,
            "execution_path": path, "problem_source": source,
            "internal_native_solves": 2 * len(targets), "n_results": len(targets),
            "milp_policy": policy, "milp_policy_values": dict(pol),
            "effective_params": effective,
            "interval_widths": widths, "width_summary": _summary(widths),
            **meta}

if __name__ == "__main__":
    raise SystemExit(main())
