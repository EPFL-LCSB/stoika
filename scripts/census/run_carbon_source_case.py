#!/usr/bin/env python
"""CENSUS stage C2b -- a second, richer iJN1462 nutrient case: carbon choice.

The primary case (``run_restricted_medium_reference.py``) counts exactly the
inputs the published SBML ships open.  Its minimum-cardinality family turns out
to be a singleton, which is a legitimate but uninformative first control.  This
second case uses the *source study's own curated candidate registry* -- Table S2
of Nogales et al. 2020 -- to pose the question the paper itself asks: which
carbon sources can P. putida use?  It is expected to have a rich family, and it
is the case the Figure-1 biological panel is drawn from.

Preregistered rule, fixed before any support outcome was observed
-----------------------------------------------------------------
B2  = the mineral background of case 1, plus ammonium and oxygen at their
      shipped bounds, so nitrogen and oxygen are NOT a choice here.  The nine
      exchanges the shipped file leaves open at -1000 (decanones, nonanone,
      undecanone, phosphinothricin and methionine-sulfoximine derivatives) are
      CLOSED: they appear in neither the published iM9 nor the published iLB
      medium definition, so leaving them open would hand the model nine
      substrates the study never declared.
J2  = D-glucose, plus the first eleven entries -- in ASCENDING METABOLITE-ID
      ORDER, which is a property of the registry and not of any outcome -- of
      Table S2 sheet 'Carbon Sources Data' that the source lists with a
      non-zero normalised growth rate and that resolve to an exchange reaction
      in the model.
Bound: every counted carbon exchange is opened at -6.3 mmol/gDW/h, the source's
      own glucose uptake bound.  Table S2 gives NO uptake bound for any
      alternative substrate, and Appendix S1 never states the bound used when a
      candidate replaced glucose, so this is an EXPLICIT EQUAL-MOLAR SCENARIO,
      disclosed as a modelling choice and not a measured rate.  It favours
      substrates with more carbon per molecule; an equal-carbon variant is a
      stated alternative that this phase does not run.

    python scripts/census/run_carbon_source_case.py qualify
    python scripts/census/run_carbon_source_case.py run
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
from run_restricted_medium_reference import (  # noqa: E402
    BACKGROUND_PREFIXES, SINK_IDS, GROWTH_FRACTION, MAX_COUNTED, MODEL,
)

import gurobipy as gp  # noqa: E402
from gurobipy import GRB  # noqa: E402

OUT = REPO / "results" / "census" / "first_figures"
CFG = REPO / "configs" / "census" / "first_figures"
TABLE_S2 = REPO / "data" / "census" / "raw" / "iJN1462" / "EMI-22-255-s005.xlsx"
PHASE_ID = "census_first_figures_2026_09_11"
LEDGER = OUT / "phase_ledger.jsonl"
CALL_CAP, WALL_CAP = 12_000, 6 * 3600
CARBON_BOUND = -6.3

#: the nine exchanges the shipped file leaves open that no published medium
#: definition names.  Closed in this case, with the reason recorded.
UNDECLARED_OPEN = [
    "EX_acmtsoxin_e", "EX_acpptrn_e", "EX_d2one_e", "EX_d3one_e", "EX_d4one_e",
    "EX_mtsoxin_e", "EX_n2one_e", "EX_pptrn_e", "EX_und2one_e",
]
#: element sources the source study declares as the iM9 defaults; here they are
#: background, not a choice.
ELEMENT_BACKGROUND = ["EX_nh4_e", "EX_o2_e"]

log = logging.getLogger("census.carbon")


def read_table_s2_carbon() -> list[dict]:
    """Rows of 'Carbon Sources Data' with a non-zero normalised growth rate."""
    from openpyxl import load_workbook
    wb = load_workbook(TABLE_S2, read_only=True, data_only=True)
    ws = wb["Carbon Sources Data"]
    rows = []
    for i, r in enumerate(ws.iter_rows(values_only=True)):
        if i == 0 or r is None or r[0] is None:
            continue
        met, name = str(r[0]).strip(), (str(r[1]).strip() if r[1] else "")
        ncarb, rate = r[2], r[3]
        try:
            rate = float(rate)
        except (TypeError, ValueError):
            continue
        if rate <= 0:
            continue
        rows.append({"table_met_id": met, "table_name": name,
                     "n_carbons": ncarb, "normalised_growth_rate": rate,
                     "growth_in_vivo": (str(r[4]).strip() if len(r) > 4 and r[4]
                                        else "")})
    wb.close()
    return rows


def resolve_exchange(met_id: str, ex_ids: set[str]) -> str | None:
    """Table S2 uses the old single-underscore BiGG chirality convention."""
    cands = [f"EX_{met_id}_e", f"EX_{met_id}_e_"]
    for sep in ("_D", "_L", "_M", "_R", "_S"):
        if met_id.endswith(sep):
            cands.append(f"EX_{met_id[:-len(sep)]}_{sep}_e")
    for c in cands:
        if c in ex_ids:
            return c
    return None


def build_case(cm, counted: list[str], level: float, obj_id: str,
               closed: list[str], uptake_only: bool) -> Case:
    rxns: dict[str, tuple[dict[str, float], float, float]] = {}
    for r in cm.reactions:
        lb, ub = float(r.lower_bound), float(r.upper_bound)
        if r.id in closed:
            lb = 0.0
        if r.id in counted:
            lb = CARBON_BOUND if r.id != "EX_glc__D_e" else float(r.lower_bound)
            if uptake_only:
                ub = 0.0
        rxns[r.id] = ({m.id: float(c) for m, c in r.metabolites.items()}, lb, ub)
    return Case(case_id=("iJN1462_carbon_uptake_only" if uptake_only
                         else "iJN1462_carbon"),
                reactions=rxns, counted=tuple(counted),
                requirement=(obj_id, level), counting_mode="uptake")


def cmd_qualify(a) -> int:
    import cobra
    policy = NumericalPolicy()
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    cm = cobra.io.read_sbml_model(str(MODEL))
    obj_id = next(r.id for r in cm.reactions if r.objective_coefficient)
    ex_ids = {r.id for r in cm.reactions if len(r.metabolites) == 1}

    table = read_table_s2_carbon()
    table.sort(key=lambda d: d["table_met_id"])
    picked, unresolved = [], []
    for row in table:
        ex = resolve_exchange(row["table_met_id"], ex_ids)
        if ex is None:
            unresolved.append(row["table_met_id"])
            continue
        if ex in BACKGROUND_PREFIXES or ex in ELEMENT_BACKGROUND:
            continue
        if ex == "EX_glc__D_e":
            continue
        if any(p["exchange_id"] == ex for p in picked):
            continue
        picked.append({**row, "exchange_id": ex})
        if len(picked) >= MAX_COUNTED - 1:
            break
    counted = ["EX_glc__D_e"] + [p["exchange_id"] for p in picked]

    env = gp.Env(params={"OutputFlag": 0})
    try:
        case = build_case(cm, counted, 0.0, obj_id, UNDECLARED_OPEN, False)
        with led.call(stage="c2b_qualify", kind="lp",
                      detail={"check": "mu_ref_carbon"}) as rec:
            m, v = build_lp(case, policy, env)
            m.setObjective(v[obj_id], GRB.MAXIMIZE)
            policy.apply(m, 120.0)
            m.optimize()
            mu_ref = float(m.ObjVal) if m.SolCount else None
            readback = policy.read_back(m)
            rec.done(status=str(m.Status), objective=mu_ref)
            m.dispose()
        # per-candidate single-substrate check, for the record ONLY: candidates
        # are NOT dropped for failing it, because combinations can matter
        singles = {}
        for j in counted:
            with led.call(stage="c2b_qualify", kind="lp",
                          detail={"single": j}) as rec:
                m, v = build_lp(case, policy, env,
                                disabled=[x for x in counted if x != j])
                m.setObjective(v[obj_id], GRB.MAXIMIZE)
                policy.apply(m, 60.0)
                m.optimize()
                singles[j] = (float(m.ObjVal) if m.SolCount else None)
                rec.done(status=str(m.Status), objective=singles[j])
                m.dispose()
    finally:
        env.dispose()

    level = GROWTH_FRACTION * mu_ref if mu_ref else None
    manifest = {
        "phase_id": PHASE_ID, "case_id": "iJN1462_carbon",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "derivation_rule": __doc__.split("Preregistered rule")[1].strip(),
        "source_registry": {
            "file": str(TABLE_S2.relative_to(REPO)),
            "sheet": "Carbon Sources Data",
            "rows_with_nonzero_normalised_growth_rate": len(table),
            "unresolved_to_an_exchange": unresolved[:20],
            "n_unresolved": len(unresolved),
        },
        "counted_universe": counted, "n_counted": len(counted),
        "counted_detail": [{"exchange_id": "EX_glc__D_e",
                            "table_met_id": "glc_D",
                            "table_name": "D-Glucose",
                            "uptake_bound": float(
                                cm.reactions.get_by_id("EX_glc__D_e").lower_bound),
                            "bound_source": "the source's own shipped bound"}]
                          + [{"exchange_id": p["exchange_id"],
                              "table_met_id": p["table_met_id"],
                              "table_name": p["table_name"],
                              "n_carbons": p["n_carbons"],
                              "source_normalised_growth_rate":
                                  p["normalised_growth_rate"],
                              "source_growth_in_vivo": p["growth_in_vivo"],
                              "uptake_bound": CARBON_BOUND,
                              "bound_source": "EQUAL-MOLAR SCENARIO (declared)"}
                             for p in picked],
        "closed_undeclared_open_exchanges": UNDECLARED_OPEN,
        "closed_reason": ("open at -1000 in the shipped file but named in "
                          "neither the published iM9 (Appendix S1 section 7) "
                          "nor the published iLB (section 6) medium"),
        "element_background": ELEMENT_BACKGROUND,
        "uptake_bound_disclosure": (
            "Table S2 gives growth/no-growth and a normalised SIMULATED growth "
            "rate, and no uptake bound in mmol/gDW/h for any substrate; "
            "Appendix S1 never states the bound used when a candidate replaced "
            "glucose.  -6.3 is therefore a declared equal-molar scenario."),
        "mu_ref": mu_ref, "growth_fraction": GROWTH_FRACTION,
        "requirement": {"reaction": obj_id, "lower_bound": level},
        "single_substrate_growth": singles,
        "single_substrate_note": (
            "recorded for the record only; a candidate is NOT dropped for "
            "failing this test, because combinations can matter"),
        "solver_param_readback": readback,
    }
    (CFG / "case_manifest_carbon.json").write_text(
        json.dumps(manifest, indent=2) + "\n")
    led.close(note="c2b_qualify")
    log.info("mu_ref=%s | requirement mu>=%s | J=%d", mu_ref, level, len(counted))
    for d in manifest["counted_detail"]:
        log.info("  %-22s %-26s lb=%-7s single-substrate mu=%s",
                 d["exchange_id"], d.get("table_name", "")[:26],
                 d["uptake_bound"], singles.get(d["exchange_id"]))
    return 0


def cmd_run(a) -> int:
    import cobra
    man = json.loads((CFG / "case_manifest_carbon.json").read_text())
    policy = NumericalPolicy()
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    cm = cobra.io.read_sbml_model(str(MODEL))
    counted = man["counted_universe"]
    obj, level = man["requirement"]["reaction"], man["requirement"]["lower_bound"]
    out = {"phase_id": PHASE_ID, "case_id": "iJN1462_carbon",
           "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "numerical_policy": policy.to_dict(), "variants": {}}
    t0 = time.time()
    try:
        for uptake_only in (False, True):
            key = "uptake_only" if uptake_only else "secretion_kept"
            case = build_case(cm, counted, level, obj,
                              man["closed_undeclared_open_exchanges"],
                              uptake_only)
            log.info("--- carbon subset reference, %s ---", key)
            ref = SubsetReference(case, policy, led, per_call_sec=a.per_call_sec,
                                  max_subset_tests=4096,
                                  wall_sec=min(a.wall_sec, 90*60 - (time.time()-t0)),
                                  stage=f"c2b_reference:{key}",
                                  reuse_model=True).run()
            out["variants"][key] = ref.to_json()
            log.info("  k*=%s | |F0|=%d | |A*|=%s | %d LPs | %.1f s",
                     ref.k_star, len(ref.family),
                     len(ref.union) if ref.union is not None else None,
                     ref.calls, ref.wall_sec)
            if ref.union is not None:
                log.info("  A* = %s", sorted(ref.union))
                log.info("  F0 = %s", [sorted(s) for s in ref.family])
    finally:
        out["ledger_summary"] = led.summary()
        led.close(note="c2b_reference")
    a_, b_ = out["variants"].get("secretion_kept"), out["variants"].get("uptake_only")
    if a_ and b_:
        out["variant_equivalence"] = {
            "k_star_agree": a_["k_star"] == b_["k_star"],
            "family_agree": sorted(map(sorted, a_["family"])) ==
                            sorted(map(sorted, b_["family"])),
            "union_agree": a_["union"] == b_["union"]}
        log.info("variant equivalence: %s", out["variant_equivalence"])
    dst = OUT / "exact_reference" / "ijn1462_carbon_subset_reference.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(json.dumps(out, indent=2, default=str) + "\n")
    log.info("wrote %s", dst.relative_to(REPO))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["qualify", "run"])
    ap.add_argument("--per-call-sec", type=float, default=30.0)
    ap.add_argument("--wall-sec", type=float, default=45 * 60)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")
    return {"qualify": cmd_qualify, "run": cmd_run}[a.command](a)


if __name__ == "__main__":
    raise SystemExit(main())
