#!/usr/bin/env python
"""Budget calibration for the scale ladder — what one unit of work costs.

Nothing in Phase 4 is budgeted until this has run, and the reason is
arithmetic.  A seeder's block is ``2|J| + 8``, which is 4 770 native calls per
cell at the top scale_tier, and whether that is ten minutes or ten days depends on a
per-solve cost nobody has measured above ``|J| = 27``.  Every CENSUS instance
so far ran in under 17 s.

**This is not a benchmark.**  It compares no methods and ranks nothing.  It
measures three costs per cell and stops:

1. **build** — loading the model, applying the medium, and (on the tfba arm)
   attaching the curated thermodynamic data.  The fixed cost every arm pays,
   plus the problem's shape: variables, binaries, constraints.
2. **conditioning** — ``build_superset_context``, which replays Stages 1-3 and
   solves the cardinality master.  This yields ``z*`` and therefore the implied
   ``k*``, which is the number that decides whether a family exists to be
   enumerated at all.
3. **the marginal alternative** — three attempts of the family enumerator with
   the proof re-solve off.  One MILP at the cardinality optimum, then two more
   under accumulated no-good cuts.  That is the unit BOTH the seeders and the
   enumerator pay, so it is the one that multiplies.

The pool-prepass oracle the tractability rule will need is deliberately NOT
measured here.  It is a feature of Stage R, it costs a further 60 s per cell,
and it is worthless until we know the instance conditions at all.

THE LADDER IS SELF-TERMINATING.  Scale tiers run smallest first and each runs only if
the one below it stayed inside its caps.  "R4 did not condition within 900 s"
is a calibration RESULT -- it is the number that decides whether the top scale_tier
is a run or a reported boundary -- so the script records it and stops rather
than pressing on.

    python scripts/census/t10_scale_calibration.py --plan
    python scripts/census/t10_scale_calibration.py --run
    python scripts/census/t10_scale_calibration.py --run --scale-tiers R1 R2 --arms fba
"""

from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
import sys
import time

REPO = Path(__file__).resolve().parents[2]


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_engine_adapter import make_solver_config  # noqa: E402
from census_ledger import CensusLedger  # noqa: E402

PHASE_ID = "census_scale_20260927"
RES = REPO / "results" / "census" / census_folder(PHASE_ID)
DOC = REPO / "results" / "census" / census_folder(PHASE_ID)
LEDGER = RES / "phase_ledger.jsonl"

CALL_CAP = 600
WALL_CAP = 2 * 3600
PER_SOLVE_SEC = 300.0
PER_CELL_WALL_SEC = 900.0
MARGINAL_ATTEMPTS = 3
CONDITIONING_BLOCK = 24

#: The growth requirement, as a fraction of the arm's own attainable maximum.
#: 0.1 is the CENSUS convention, carried over from the carbon case so the new
#: scale_tiers stay comparable with the instances already measured.  It is a declared
#: parameter and not a constant of nature: if it leaves k* at 0 the instance is
#: vacuous and the fraction must be raised, which is a calibration outcome.
GROWTH_FRACTION = 0.1

MODEL = {
    "iML1515": {
        "path": "models/e_coli/iML1515/model.json",
        "medium": "data/media/e_coli/m9_glucose.json",
        "thermo": "models/e_coli/iML1515/thermo.json",
        "compartments": "models/e_coli/e_coli_core/compartments.json",
        "lexicon": "models/e_coli/iML1515/lexicon.csv",
        "biomass": "BIOMASS_Ec_iML1515_core_75p37M",
    },
}

#: The scale_tiers, as subsystem unions on the model's own annotation.  One model,
#: one medium, one organism, one curation -- only |J| moves.  That is the whole
#: design: the six-model ladder of the August plan confounds size with organism
#: and with thermo coverage, which is anti-correlated with size.
SCALE_TIERS: dict[str, dict] = {
    "R1": {"label": "Citric Acid Cycle",
           "subsystems": ["Citric Acid Cycle"]},
    "R2": {"label": "central carbon",
           "subsystems": ["Glycolysis/Gluconeogenesis", "Citric Acid Cycle",
                          "Pentose Phosphate Pathway", "Pyruvate Metabolism",
                          "Oxidative Phosphorylation",
                          "Anaplerotic Reactions"]},
    "R3": {"label": "alternate carbon",
           "subsystems": ["Alternate Carbon Metabolism"]},
    "R4": {"label": "all non-exchange", "subsystems": None},
}
SCALE_TIER_ORDER = ["R1", "R2", "R3", "R4"]
ARMS = ["fba", "tfba"]

log = logging.getLogger("census.t10")


# ---------------------------------------------------------------------------
def counted_for(model, scale_tier: str) -> list[str]:
    """The counted universe of one scale_tier, off the model's own subsystems.

    Exchanges are excluded at every scale_tier: they are the R0 shape the previous
    phases already measured, and mixing them in would change the KIND of
    question as well as its size.
    """
    spec = SCALE_TIERS[scale_tier]["subsystems"]
    out = []
    for r in model.reactions:
        if getattr(r, "is_exchange", False) or r.id.startswith("EX_"):
            continue
        if spec is None:
            out.append(r.id)
            continue
        if (getattr(r, "subsystem", None) or "") in spec:
            out.append(r.id)
    return sorted(out)


class InstanceRefused(RuntimeError):
    """A freeze assertion failed.  The instance is not run."""


def build_instance(arm: str, model_key: str = "iML1515",
                   growth_fraction: float = GROWTH_FRACTION):
    """Load, clamp, apply the medium and -- on the tfba arm -- attach thermo.

    The two arms are built DELIBERATELY different objects, not one object with
    a file omitted.  ``setup_thermo_model`` never raises on a missing database:
    it returns a model carrying every directionality binary and the whole
    log-concentration layer with zero dG rows, which has the same LP optimum
    and a different matrix.  Calling that "the FBA arm" would compare a TFBA
    matrix against a TFBA matrix and report the difference as thermodynamics.

    The freeze assertions REFUSE rather than record.  The first version of this
    function recorded ``medium_applied`` beside ``medium_entries`` and ran
    anyway; it read the wrong attribute off ``MediumSetupResult`` (the field is
    ``constraints_applied``) and reported 0 of 27 while the medium had in fact
    applied.  An assertion that does not stop the run is a log line.
    """
    from stoika.analysis.variability_analysis import flux_variability_analysis
    from stoika.solvers import GurobiInterface
    from stoika.io import load_model
    from stoika.model_setup.medium_setup import MediumSetupConfig, apply_medium
    from stoika.model_setup.thermo_setup import (
        ThermoSetupConfig,
        setup_thermo_model,
    )
    from stoika.utils.model_bounds import clamp_loaded_bounds

    spec = MODEL[model_key]
    t0 = time.time()
    model = load_model(str(REPO / spec["path"]))
    clamp_loaded_bounds(model, lower_clamp=-100.0, upper_clamp=100.0)

    if arm == "tfba":
        cfg = ThermoSetupConfig(
            thermo_data_filepath=REPO / spec["thermo"],
            compartment_data_filepath=REPO / spec["compartments"],
            lexicon_filepath=REPO / spec["lexicon"],
        )
    else:
        cfg = ThermoSetupConfig(allow_fba_as_tfba=True)
    res = setup_thermo_model(model, config=cfg)
    tm = res.thermo_model

    med = apply_medium(
        model=tm, medium_identifier=str(REPO / spec["medium"]),
        config=MediumSetupConfig(
            default_uptake_bound=-100.0, default_secretion_bound=100.0,
            close_initial_exchanges="all_exchanges",
            open_initial_exchanges="secretions_only",
            validate_carbon_source=False, validate_essential_nutrients=False),
    )
    if not med.success:
        raise SystemExit(f"medium application failed: {med.errors}")
    tm._thermo_data_loaded = True
    tm._thermo_problem_dirty = False

    # -- freeze assertions: these REFUSE, they do not merely record ---------
    n_applied = int(getattr(med, "constraints_applied", 0))
    entries = json.loads((REPO / spec["medium"]).read_text())
    n_entries = len(entries.get("exchange_constraints", entries))
    if n_applied == 0:
        raise InstanceRefused(
            f"the medium applied 0 of {n_entries} constraints while reporting "
            f"success; this is the wrong-entry-point failure mode")

    per_compartment: dict[str, int] = {}
    for m in tm.metabolites:
        c = getattr(m, "compartment", None)
        per_compartment[c] = per_compartment.get(c, 0) + 1
    empty = sorted(c for c, n in per_compartment.items() if n == 0)
    if empty:
        raise InstanceRefused(
            f"curated compartment(s) {empty} hold zero metabolites: the "
            f"compartment ids do not match the model's and the curated "
            f"conditions are attached to phantoms")

    # -- the growth requirement, without which k* = 0 and nothing is counted -
    cfg = make_solver_config(PER_SOLVE_SEC, seed=0)
    fva = flux_variability_analysis(
        tm, reaction_list=[spec["biomass"]], fraction_of_optimum=0.0,
        lp_relaxation_only=(arm == "fba"), auto_discover_variables=False,
        use_fva_preprocessing=False, processes=1,
        solver_interface_prototype=GurobiInterface(), solver_config=cfg)
    row = fva.loc[spec["biomass"]]
    mu_max = float(row.get("maximum", row.get("max", float("nan"))))
    if not (mu_max > 0):
        raise InstanceRefused(
            f"the {arm} arm attains mu_max = {mu_max} on this medium: the "
            f"instance cannot grow, so a growth requirement would make it "
            f"infeasible rather than harder")
    requirement = growth_fraction * mu_max
    tm.reactions.get_by_id(spec["biomass"]).lower_bound = requirement
    tm._thermo_problem_dirty = True

    return tm, {
        "arm": arm,
        "model": model_key,
        "build_wall_sec": round(time.time() - t0, 3),
        "n_reactions": len(tm.reactions),
        "n_metabolites": len(tm.metabolites),
        "medium_applied": n_applied,
        "medium_entries": n_entries,
        "metabolites_per_compartment": per_compartment,
        "biomass_reaction": spec["biomass"],
        "mu_max": round(mu_max, 6),
        "growth_fraction": growth_fraction,
        "growth_requirement": round(requirement, 6),
        "thermo_arm_is_deliberate": True,
    }


# ---------------------------------------------------------------------------
def plan(argv_scale_tiers, argv_arms) -> dict:
    cells = [{"scale_tier": r, "label": SCALE_TIERS[r]["label"], "arm": a,
              "per_solve_sec": PER_SOLVE_SEC,
              "cell_wall_cap_sec": PER_CELL_WALL_SEC,
              "call_block": CONDITIONING_BLOCK + MARGINAL_ATTEMPTS + 2}
             for r in SCALE_TIER_ORDER if r in argv_scale_tiers
             for a in ARMS if a in argv_arms]
    return {
        "phase_id": PHASE_ID,
        "n_cells": len(cells),
        "max_calls": sum(c["call_block"] for c in cells),
        "call_cap": CALL_CAP,
        "per_solve_sec": PER_SOLVE_SEC,
        "cell_wall_cap_sec": PER_CELL_WALL_SEC,
        "marginal_attempts": MARGINAL_ATTEMPTS,
        "growth_fraction": GROWTH_FRACTION,
        "cells": cells,
        "self_terminating": (
            "scale_tiers run smallest first; a scale_tier that exceeds its wall cap stops "
            "the ladder for that arm and is recorded as the boundary"),
        "not_measured_here": (
            "the 60 s pool-prepass oracle.  It is Stage R's feature, it costs "
            "a further minute per cell, and it is worthless until we know the "
            "instance conditions at all."),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--plan", action="store_true")
    g.add_argument("--run", action="store_true")
    ap.add_argument("--scale-tiers", nargs="*", default=SCALE_TIER_ORDER)
    ap.add_argument("--arms", nargs="*", default=ARMS)
    ap.add_argument("--growth-fraction", type=float, default=GROWTH_FRACTION,
                    help="growth requirement as a fraction of the arm's own "
                         "attainable maximum; 0 makes every support empty")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")

    p = plan(set(a.scale_tiers), set(a.arms))
    DOC.mkdir(parents=True, exist_ok=True)
    (DOC / "t10_plan.json").write_text(json.dumps(p, indent=2) + "\n")
    print(f"phase {PHASE_ID} | {p['n_cells']} cells | <= {p['max_calls']} "
          f"native calls (cap {CALL_CAP}) | per-solve {PER_SOLVE_SEC:.0f} s, "
          f"per-cell wall {PER_CELL_WALL_SEC:.0f} s")
    for c in p["cells"]:
        print(f"   {c['scale_tier']:3s} {c['label']:20s} {c['arm']:5s} "
              f"block {c['call_block']}")
    print("\nwrote", (DOC / "t10_plan.json").relative_to(REPO))
    if a.plan:
        print("\nPLAN ONLY. No solver was started.")
        return 0

    # ----------------------------------------------------------- execution
    from census_engine_adapter import SolveTrace, build_shared_context
    from census_family_enumerator import enumerate_family
    from census_resources import read_trace

    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"

    RES.mkdir(parents=True, exist_ok=True)
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    rows: list[dict] = []
    stopped: dict[str, str] = {}
    t_phase = time.time()
    try:
        for arm in [x for x in ARMS if x in set(a.arms)]:
            tm = None
            build_info = None
            for scale_tier in [r for r in SCALE_TIER_ORDER if r in set(a.scale_tiers)]:
                if arm in stopped:
                    log.warning("arm %s stopped at %s; skipping %s",
                                arm, stopped[arm], scale_tier)
                    break
                if tm is None:
                    log.info("building the %s instance", arm)
                    try:
                        tm, build_info = build_instance(
                            arm, growth_fraction=a.growth_fraction)
                    except InstanceRefused as exc:
                        log.error("  REFUSED: %s", exc)
                        rows.append({"arm": arm, "scale_tier": scale_tier,
                                     "state": "refused", "why": str(exc)})
                        stopped[arm] = f"{scale_tier} (instance refused)"
                        break
                    log.info("  %s: %d reactions, %d metabolites, %.1f s | "
                             "medium %d/%d | mu_max %.4f, requirement %.4f",
                             arm, build_info["n_reactions"],
                             build_info["n_metabolites"],
                             build_info["build_wall_sec"],
                             build_info["medium_applied"],
                             build_info["medium_entries"],
                             build_info["mu_max"],
                             build_info["growth_requirement"])
                counted = counted_for(tm, scale_tier)
                n_j = len(counted)
                block = CONDITIONING_BLOCK + MARGINAL_ATTEMPTS + 2
                if not led.block_headroom(block):
                    log.error("budget headroom exhausted before %s/%s", arm, scale_tier)
                    break
                root = RES / "_solve_traces" / f"t10_{arm}_{scale_tier}"
                cfg = make_solver_config(PER_SOLVE_SEC, seed=0)
                row = {**(build_info or {}), "scale_tier": scale_tier,
                       "label": SCALE_TIERS[scale_tier]["label"], "n_counted": n_j,
                       "seeder_block_2J_plus_8": 2 * n_j + 8}
                log.info("[%s/%s] %s: |J| = %d", arm, scale_tier,
                         SCALE_TIERS[scale_tier]["label"], n_j)

                # -- 2. conditioning ------------------------------------
                blk = led.reserve_block(CONDITIONING_BLOCK,
                                        stage=f"t10_condition:{arm}:{scale_tier}",
                                        kind="milp",
                                        detail={"n_counted": n_j})
                t0 = time.time()
                try:
                    ctx, cond_wall, _tr = build_shared_context(
                        tm, counted, time_limit_sec=PER_SOLVE_SEC,
                        gap=float("inf"), trace_root=root, seed=0)
                    cond_trace = read_trace(root / "shared_context")
                    led.settle_block(blk, event_ids=cond_trace["event_ids"])
                except Exception as exc:  # noqa: BLE001
                    led.settle_block(blk, event_ids=[])
                    row.update(state="error_conditioning",
                               why=f"{type(exc).__name__}: {exc}",
                               conditioning_wall_sec=round(time.time() - t0, 2))
                    rows.append(row)
                    stopped[arm] = f"{scale_tier} (conditioning raised)"
                    log.error("  conditioning raised: %s", exc)
                    continue
                z_star = getattr(ctx, "z_star", None)
                k_implied = (int(round(n_j - float(z_star)))
                             if z_star is not None and float(z_star) >= 0
                             else None)
                row.update(
                    conditioning_wall_sec=round(cond_wall, 2),
                    conditioning_solves=cond_trace["n_solves"],
                    conditioning_solver_sec=cond_trace["solver_seconds"],
                    z_star=z_star, k_star_implied=k_implied,
                    p_floor=getattr(ctx, "p_floor", None),
                )
                log.info("  conditioned in %.1f s, %d solves | z* = %s, "
                         "implied k* = %s", cond_wall,
                         cond_trace["n_solves"], z_star, k_implied)

                if cond_wall > PER_CELL_WALL_SEC:
                    row["state"] = "cap_exceeded_conditioning"
                    rows.append(row)
                    stopped[arm] = f"{scale_tier} (conditioning {cond_wall:.0f} s)"
                    log.warning("  BOUNDARY: %s/%s exceeded the %.0f s cell "
                                "cap; stopping this arm", arm, scale_tier,
                                PER_CELL_WALL_SEC)
                    continue

                # -- 3. the marginal alternative ------------------------
                blk = led.reserve_block(MARGINAL_ATTEMPTS + 2,
                                        stage=f"t10_marginal:{arm}:{scale_tier}",
                                        kind="milp",
                                        detail={"attempts": MARGINAL_ATTEMPTS})
                t0 = time.time()
                with SolveTrace(root, "marginal"):
                    fam = enumerate_family(
                        tm, counted, case_id=f"{arm}:{scale_tier}",
                        solver_config=cfg, max_attempts=MARGINAL_ATTEMPTS,
                        proof_resolve=False)
                mtr = read_trace(root / "marginal")
                led.settle_block(blk, event_ids=mtr["event_ids"])
                n_solves = mtr["n_solves"] or 0
                row.update(
                    marginal_state=fam.state,
                    marginal_wall_sec=round(fam.wall_sec, 2),
                    marginal_solves=n_solves,
                    marginal_solver_sec=mtr["solver_seconds"],
                    per_solve_sec=(round(mtr["solver_seconds"] / n_solves, 3)
                                   if n_solves else None),
                    n_supports_in_3=len(fam.supports),
                    support_sizes=sorted({s.size for s in fam.supports}),
                    completeness_state=fam.completeness_state,
                    terminal_state=fam.terminal_state,
                    engine_last_status=fam.engine_last_status,
                    defects=fam.defects,
                    state="ran",
                )
                # what the measured unit implies for the real grid
                if row["per_solve_sec"]:
                    row["projected_seeder_wall_sec"] = round(
                        row["per_solve_sec"] * (2 * n_j + 8), 1)
                rows.append(row)
                log.info("  marginal: %d solves in %.1f s (%.2f s/solve) | "
                         "%d supports of size %s | projected seeder wall "
                         "%.0f s", n_solves, fam.wall_sec,
                         row["per_solve_sec"] or -1, len(fam.supports),
                         row["support_sizes"],
                         row.get("projected_seeder_wall_sec", -1))
                if (time.time() - t0) > PER_CELL_WALL_SEC:
                    stopped[arm] = f"{scale_tier} (marginal exceeded the cell cap)"
    finally:
        summary = led.summary()
        led.close(note="t10_scale_calibration")

    payload = {"phase_id": PHASE_ID, "plan": p, "rows": rows,
               "stopped_at": stopped,
               "wall_sec": round(time.time() - t_phase, 2),
               "ledger_summary": summary,
               "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                              time.gmtime())}
    (DOC / "t10_calibration.json").write_text(
        json.dumps(payload, indent=2, default=str) + "\n")
    log.info("wrote %s", (DOC / "t10_calibration.json").relative_to(REPO))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
