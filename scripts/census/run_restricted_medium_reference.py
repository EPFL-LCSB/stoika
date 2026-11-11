#!/usr/bin/env python
"""CENSUS stage C2 -- the restricted iJN1462 nutrient case and its independent
subset reference.

    python scripts/census/run_restricted_medium_reference.py qualify
    python scripts/census/run_restricted_medium_reference.py run

``qualify`` loads the published model, verifies exchange sign conventions,
performs the source-defined growth check and a closed-nutrient energy-generation
sanity check, derives the counted universe J_ext from the *shipped* bounds by a
preregistered rule, computes mu_ref on the full restricted library and freezes
``case_manifest.json`` + ``policy.json``.  Nothing about the support family is
observed in this step.

``run`` executes the independent subset reference.  It is a separate command so
that no support outcome can influence the frozen case.

The counted universe rule, fixed before any support outcome was observed
-------------------------------------------------------------------------
J_ext = every exchange the published SBML ships with ``lower_bound < 0`` that is
NOT a mineral ion, water, proton, bicarbonate or CO2, and is not an internal
sink.  This is a property of the file, not a taste judgement: it selects exactly
the organic and gaseous inputs the authors left available.  The mineral set is
the mandatory background B and is identical in every arm.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))
sys.path.insert(0, str(REPO / "src"))

from census_ledger import CensusLedger  # noqa: E402
from census_reference import (  # noqa: E402
    Case, NumericalPolicy, SubsetReference, build_lp,
)

import gurobipy as gp  # noqa: E402
from gurobipy import GRB  # noqa: E402

OUT = REPO / "results" / "census" / "first_figures"
CFG = REPO / "configs" / "census" / "first_figures"
PHASE_ID = "census_first_figures_2026_09_11"
LEDGER = OUT / "phase_ledger.jsonl"
CALL_CAP, WALL_CAP = 12_000, 6 * 3600
MODEL = REPO / "data" / "census" / "working" / "iJN1462.working.xml"

#: mineral / solvent inputs that form the mandatory unselected background B.
BACKGROUND_PREFIXES = {
    "EX_ca2_e", "EX_cl_e", "EX_cobalt2_e", "EX_cu2_e", "EX_fe2_e",
    "EX_hco3_e", "EX_k_e", "EX_mg2_e", "EX_mn2_e", "EX_mobd_e", "EX_na1_e",
    "EX_ni2_e", "EX_pi_e", "EX_sel_e", "EX_so4_e", "EX_tungs_e", "EX_zn2_e",
    "EX_co2_e", "EX_h2o_e", "EX_h_e",
}
#: internal sinks the file ships open; they are not medium ingredients.
SINK_IDS = {"sink_PHAg", "sink_pqqA_kt_c"}

#: the design requirement: mu >= GROWTH_FRACTION * mu_ref.  An experimental
#: design choice for this phase, not a biological constant.
GROWTH_FRACTION = 0.10
MAX_COUNTED = 12

log = logging.getLogger("census.ijn1462")


# ---------------------------------------------------------------------------
def load_cobra():
    import cobra
    return cobra.io.read_sbml_model(str(MODEL)), cobra


def build_case_from_cobra(cm, counted: list[str], background: dict,
                          requirement_level: float,
                          objective_id: str,
                          uptake_only: bool) -> Case:
    """Translate the cobra model into the plain description the reference uses."""
    rxns: dict[str, tuple[dict[str, float], float, float]] = {}
    for r in cm.reactions:
        lb, ub = float(r.lower_bound), float(r.upper_bound)
        if uptake_only and r.id in counted:
            ub = 0.0
        rxns[r.id] = ({m.id: float(c) for m, c in r.metabolites.items()}, lb, ub)
    return Case(case_id=("iJN1462_restricted_uptake_only" if uptake_only
                         else "iJN1462_restricted"),
                reactions=rxns, counted=tuple(counted),
                requirement=(objective_id, requirement_level),
                counting_mode="uptake")


# ---------------------------------------------------------------------------
def cmd_qualify(a: argparse.Namespace) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    CFG.mkdir(parents=True, exist_ok=True)
    policy = NumericalPolicy()
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    cm, cobra = load_cobra()
    obj_id = str(list(cm.objective.expression.free_symbols)[0]).split("_reverse")[0]
    obj_id = next(r.id for r in cm.reactions
                  if r.objective_coefficient and r.objective_coefficient != 0)
    exchanges = [r for r in cm.reactions if len(r.metabolites) == 1]
    shipped_open = [r for r in exchanges if r.lower_bound < 0]

    # ---- exchange sign convention ---------------------------------------
    sign_ok, sign_ev = [], []
    for r in shipped_open[:400]:
        met, coef = next(iter(r.metabolites.items()))
        sign_ok.append(coef == -1.0)
        if coef != -1.0:
            sign_ev.append({"id": r.id, "coefficient": coef})
    convention = ("negative flux == uptake (every open exchange writes the "
                  "metabolite with coefficient -1)") if all(sign_ok) else \
                 "MIXED -- see exceptions"

    # ---- the preregistered counted-universe rule --------------------------
    background = {r.id: (float(r.lower_bound), float(r.upper_bound))
                  for r in shipped_open if r.id in BACKGROUND_PREFIXES}
    candidates = [r for r in shipped_open
                  if r.id not in BACKGROUND_PREFIXES and r.id not in SINK_IDS]
    candidates.sort(key=lambda r: r.id)          # stable, preregistered order
    excluded_sinks = {r.id: (float(r.lower_bound), float(r.upper_bound))
                      for r in shipped_open if r.id in SINK_IDS}
    if len(candidates) > MAX_COUNTED:
        log.error("the shipped basal set has %d counted inputs, above the cap "
                  "of %d; reporting the conflict rather than moving nutrients "
                  "into B after the fact", len(candidates), MAX_COUNTED)
    counted = [r.id for r in candidates][:MAX_COUNTED]

    counted_detail = []
    for r in candidates:
        met = next(iter(r.metabolites))
        counted_detail.append({
            "exchange_id": r.id, "metabolite": met.id,
            "name": r.name, "formula": met.formula,
            "shipped_lb": float(r.lower_bound), "shipped_ub": float(r.upper_bound),
            "counted": r.id in counted,
            "carbon": (met.formula or "").startswith("C") and
                      any(ch.isdigit() for ch in (met.formula or "")),
        })

    # ---- source-defined growth check --------------------------------------
    env = gp.Env(params={"OutputFlag": 0})
    checks: dict = {}
    try:
        full = build_case_from_cobra(cm, counted, background, 0.0, obj_id, False)
        with led.call(stage="c2_qualify", kind="lp",
                      detail={"check": "source_growth"}) as rec:
            m, v = build_lp(full, policy, env)
            m.setObjective(v[obj_id], GRB.MAXIMIZE)
            policy.apply(m, 120.0)
            m.optimize()
            mu_ref = float(m.ObjVal) if m.SolCount else None
            rec.done(status=str(m.Status), objective=mu_ref)
            readback = policy.read_back(m)
            m.dispose()
        checks["source_growth"] = {
            "objective_reaction": obj_id, "mu_ref": mu_ref,
            "note": "the full restricted library: background B plus every "
                    "counted candidate available at its shipped bound"}

        # closed-nutrient sanity: no growth and no ATP from nothing
        closed = {r.id: (s, 0.0 if lb < 0 else lb, ub)
                  for r.id, (s, lb, ub) in ()} if False else None
        rx = dict(full.reactions)
        for r in exchanges:
            s, lb, ub = rx[r.id]
            rx[r.id] = (s, 0.0, ub)
        for sid in SINK_IDS:
            if sid in rx:
                s, lb, ub = rx[sid]
                rx[sid] = (s, 0.0, ub)
        closed_case = Case(case_id="iJN1462_closed", reactions=rx,
                           counted=tuple(counted), requirement=(obj_id, 0.0),
                           counting_mode="uptake")
        # Both closed-medium probes RELAX the maintenance floor, otherwise the
        # model is trivially infeasible for a reason that has nothing to do
        # with free energy generation.  The maintenance floor is then probed on
        # its own, because "cannot pay maintenance from nothing" is itself the
        # check we want, stated as infeasibility rather than as a zero.
        for target, label in ((obj_id, "biomass_from_nothing"),
                              ("ATPM", "atp_maintenance_from_nothing")):
            if target not in rx:
                checks[label] = {"state": "absent"}
                continue
            with led.call(stage="c2_qualify", kind="lp",
                          detail={"check": label}) as rec:
                m, v = build_lp(closed_case, policy, env)
                if "ATPM" in v:
                    v["ATPM"].lb = 0.0          # relax the maintenance floor
                m.setObjective(v[target], GRB.MAXIMIZE)
                policy.apply(m, 120.0)
                m.optimize()
                st = str(m.Status)
                val = float(m.ObjVal) if m.SolCount else None
                rec.done(status=st, objective=val)
                m.dispose()
            checks[label] = {
                "max_with_every_exchange_closed": val, "solver_status": st,
                "passes": (val is not None and abs(val) < 1e-7),
                "note": "an energy-generating cycle would show as a positive "
                        "value here; this is a mass/energy sanity check, NOT a "
                        "thermodynamic validation"}
        # the maintenance floor, unrelaxed, on a closed medium
        with led.call(stage="c2_qualify", kind="lp",
                      detail={"check": "maintenance_floor_on_closed_medium"}) as rec:
            m, v = build_lp(closed_case, policy, env)
            m.setObjective(0.0, GRB.MINIMIZE)
            policy.apply(m, 120.0)
            m.optimize()
            st = str(m.Status)
            rec.done(status=st)
            m.dispose()
        checks["maintenance_floor_on_closed_medium"] = {
            "solver_status": st, "expected": "infeasible",
            "passes": st == str(GRB.INFEASIBLE),
            "note": "with every exchange shut the model cannot meet its own "
                    "ATPM floor of 0.92 mmol/gDW/h; infeasibility here confirms "
                    "the maintenance constraint is live and is preserved"}
    finally:
        env.dispose()

    requirement_level = (GROWTH_FRACTION * mu_ref) if mu_ref else None
    manifest = {
        "phase_id": PHASE_ID,
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "model": {
            "model_id": cm.id, "working_file": str(MODEL.relative_to(REPO)),
            "n_reactions": len(cm.reactions), "n_metabolites": len(cm.metabolites),
            "n_exchange_like": len(exchanges),
            "n_shipped_open_uptake": len(shipped_open),
            "objective_reaction": obj_id,
            "maintenance": ({"id": "ATPM",
                             "lb": float(cm.reactions.get_by_id("ATPM").lower_bound),
                             "ub": float(cm.reactions.get_by_id("ATPM").upper_bound)}
                            if "ATPM" in [r.id for r in cm.reactions] else None),
        },
        "exchange_sign_convention": convention,
        "exchange_sign_exceptions": sign_ev,
        "counted_universe_rule": (
            "every exchange with a shipped lower_bound < 0 that is not a "
            "mineral ion, water, proton, bicarbonate or CO2, and is not an "
            "internal sink; ordered by exchange id; capped at "
            f"{MAX_COUNTED}"),
        "background_B": background,
        "excluded_internal_sinks": excluded_sinks,
        "counted_universe": counted,
        "n_counted": len(counted),
        "counted_detail": counted_detail,
        "candidates_beyond_cap": [r.id for r in candidates][MAX_COUNTED:],
        "support_semantics": "uptake only: j is in the support iff v_EX_j < -activity_eps",
        "off_semantics": "uptake disabled (lb <- 0); the shipped secretion "
                         "capacity of the same channel is untouched",
        "growth_fraction": GROWTH_FRACTION,
        "growth_fraction_note": (
            "an experimental design choice for this phase, not a biological "
            "constant"),
        "mu_ref": mu_ref, "mu_ref_units": "1/h",
        "requirement": {"reaction": obj_id, "lower_bound": requirement_level},
        "qualification_checks": checks,
        "solver_param_readback": readback,
    }
    (CFG / "case_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (CFG / "policy.json").write_text(json.dumps(
        {"phase_id": PHASE_ID, "numerical_policy": policy.to_dict(),
         "call_cap": CALL_CAP, "wall_cap_sec": WALL_CAP,
         "ordinary_subsolve_cap_sec": 30.0,
         "marked_long_call_cap_sec": 120.0, "n_marked_long_calls_allowed": 24,
         "method_budget_sec": 300.0,
         "reference_wall_ceiling_sec": 90 * 60,
         "primary_comparison": "one solver thread, one method worker",
         "frozen_utc": manifest["frozen_utc"]}, indent=2) + "\n")
    led.close(note="c2_qualify")
    log.info("mu_ref = %s | requirement mu >= %s | J_ext = %d | B = %d",
             mu_ref, requirement_level, len(counted), len(background))
    for c in counted_detail:
        log.info("  %-22s %-14s %-12s lb=%-9g ub=%-9g %s",
                 c["exchange_id"], c["metabolite"], c["formula"] or "",
                 c["shipped_lb"], c["shipped_ub"],
                 "COUNTED" if c["counted"] else "beyond cap")
    for k, c in checks.items():
        log.info("  check %-32s %s", k, c)
    return 0


# ---------------------------------------------------------------------------
def cmd_run(a: argparse.Namespace) -> int:
    manifest = json.loads((CFG / "case_manifest.json").read_text())
    policy = NumericalPolicy()
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    cm, _ = load_cobra()
    counted = manifest["counted_universe"]
    obj = manifest["requirement"]["reaction"]
    level = manifest["requirement"]["lower_bound"]
    out: dict = {"phase_id": PHASE_ID, "case_manifest": str((CFG / "case_manifest.json").relative_to(REPO)),
                 "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                 "numerical_policy": policy.to_dict(), "variants": {}}
    t0 = time.time()
    try:
        for uptake_only in (False, True):
            key = "uptake_only" if uptake_only else "secretion_kept"
            case = build_case_from_cobra(cm, counted, manifest["background_B"],
                                         level, obj, uptake_only)
            log.info("--- subset reference, variant %s ---", key)
            ref = SubsetReference(
                case, policy, led, per_call_sec=a.per_call_sec,
                max_subset_tests=a.max_subset_tests,
                wall_sec=min(a.wall_sec, 90 * 60 - (time.time() - t0)),
                stage=f"c2_reference:{key}", reuse_model=True).run()
            out["variants"][key] = ref.to_json()
            log.info("  k*=%s | |F0|=%d | |A*|=%s | %d LPs | %.1f s | %s",
                     ref.k_star, len(ref.family),
                     len(ref.union) if ref.union is not None else None,
                     ref.calls, ref.wall_sec, ref.completeness_scope)
            if ref.union is not None:
                log.info("  A* = %s", sorted(ref.union))
    finally:
        summ = led.summary()
        led.close(note="c2_reference")
    # do the two variants agree?
    a_, b_ = out["variants"].get("secretion_kept"), out["variants"].get("uptake_only")
    if a_ and b_:
        out["variant_equivalence"] = {
            "k_star_agree": a_["k_star"] == b_["k_star"],
            "family_agree": sorted(map(sorted, a_["family"])) == sorted(map(sorted, b_["family"])),
            "union_agree": a_["union"] == b_["union"],
            "why_it_matters": (
                "the historical registry entries count activity in either "
                "direction, so their bits equal uptake only when secretion of a "
                "counted component is impossible.  Agreement here is what "
                "licenses comparing them against the uptake-counting reference."),
        }
        log.info("variant equivalence: %s", out["variant_equivalence"])
    out["ledger_summary"] = summ
    dst = OUT / "exact_reference" / "ijn1462_subset_reference.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(json.dumps(out, indent=2, default=str) + "\n")
    log.info("wrote %s", dst.relative_to(REPO))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["qualify", "run"])
    ap.add_argument("--per-call-sec", type=float, default=30.0)
    ap.add_argument("--max-subset-tests", type=int, default=4096)
    ap.add_argument("--wall-sec", type=float, default=90 * 60)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")
    return {"qualify": cmd_qualify, "run": cmd_run}[a.command](a)


if __name__ == "__main__":
    raise SystemExit(main())
