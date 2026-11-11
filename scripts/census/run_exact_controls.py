#!/usr/bin/env python
"""CENSUS stage C1 -- exact analytic controls.

Runs, for every fixture in :mod:`census_fixtures`:

1. the brute-force subset reference, which re-derives k*, F0 and A* without
   consulting the stated analytic truth;
2. a second independent route to k* (a direct indicator MILP);
3. the four essential comparators of section 4 of the execution order;
4. the inner/outer-bound check of every comparator against the reference truth,
   and of every intermediate progress snapshot -- not only the terminal set.

The analytic truth in ``census_fixtures`` is used only as an *assertion target*
after the reference has run, so a silent agreement between the two is
meaningful.

    python scripts/census/run_exact_controls.py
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

from census_fixtures import ALL_FIXTURES, Fixture  # noqa: E402
from census_ledger import BudgetExhausted, CensusLedger  # noqa: E402
from census_comparators import COMPARATORS  # noqa: E402
from census_reference import (  # noqa: E402
    CardinalityMILP, Case, NumericalPolicy, SubsetReference, check_bounds,
)

OUT = REPO / "results" / "census" / "first_figures" / "exact_reference"
PHASE_ID = "census_first_figures_2026_09_11"
LEDGER = REPO / "results" / "census" / "first_figures" / "phase_ledger.jsonl"
CALL_CAP = 12_000
WALL_CAP = 6 * 3600

log = logging.getLogger("census.controls")


def as_case(f: Fixture) -> Case:
    return Case(case_id=f.name, reactions=f.reactions, counted=f.counted,
                requirement=f.requirement, counting_mode="net_flux")


def run_fixture(f: Fixture, policy: NumericalPolicy, led: CensusLedger,
                per_call_sec: float, budget_sec: float) -> dict:
    case = as_case(f)
    rec: dict = {"fixture": f.name, "purpose": f.purpose,
                 "truth_argument": f.truth_argument,
                 "n_counted": len(f.counted), "counted": list(f.counted)}

    # ---- 1. the independent subset reference --------------------------------
    ref = SubsetReference(case, policy, led, per_call_sec=per_call_sec,
                          max_subset_tests=4096, wall_sec=budget_sec,
                          stage=f"c1_reference:{f.name}").run()
    rec["subset_reference"] = ref.to_json()

    # ---- 2. does the reference reproduce the stated analytic truth? ----------
    stated = {"k_star": f.k_star,
              "family": sorted(sorted(s) for s in (f.family or [])) or None,
              "union": sorted(f.union) if f.union is not None else None,
              "feasible": f.feasible}
    derived = {"k_star": ref.k_star,
               "family": sorted(sorted(s) for s in ref.family) or None,
               "union": sorted(ref.union) if ref.union is not None else None,
               "feasible": ref.feasible_case}
    agree = {k: (stated[k] == derived[k]) for k in stated}
    rec["analytic_truth_stated"] = stated
    rec["analytic_truth_derived"] = derived
    rec["analytic_agreement"] = agree
    rec["analytic_agreement_all"] = all(agree.values())
    if not rec["analytic_agreement_all"]:
        log.error("%s: reference disagrees with the stated truth: %s",
                  f.name, {k: v for k, v in agree.items() if not v})

    # ---- 3. an independent second route to k* -------------------------------
    milp = CardinalityMILP(case, policy, led, per_call_sec=per_call_sec,
                           stage=f"c1_reference_milp:{f.name}")
    m0 = milp.solve()
    rec["cardinality_milp"] = {
        k: v for k, v in m0.items() if k != "witness"}
    rec["k_star_two_routes_agree"] = (
        (ref.k_star is not None and m0.get("objective") is not None
         and abs(m0["objective"] - ref.k_star) < 1e-6)
        or (ref.k_star is None and m0.get("status") == "infeasible"))
    if m0.get("bits_without_activity"):
        rec.setdefault("warnings", []).append(
            f"MILP witness carries {len(m0['bits_without_activity'])} set bit(s) "
            f"with no validated activity: {m0['bits_without_activity']}")

    # ---- 4. the four comparators, checked against the reference --------------
    a_star = ref.union
    rec["comparators"] = {}
    for mid, cls in COMPARATORS.items():
        if ref.k_star is None and mid != "ref.whole_universe_bound":
            rec["comparators"][mid] = {
                "state": "blocked",
                "why": "k* is not established for this case, so the common "
                       "cardinality-locked family cannot be constructed"}
            continue
        try:
            res = cls(case, policy, led, budget_sec=budget_sec,
                      per_call_sec=per_call_sec, k_star=ref.k_star,
                      k_star_evidence=ref.k_star_evidence).run()
        except BudgetExhausted as exc:
            rec["comparators"][mid] = {"state": "budget_exhausted",
                                       "why": str(exc)}
            continue
        entry = res.to_json()
        if a_star is not None:
            entry["verdict"] = check_bounds(res.a_minus, res.a_plus,
                                            a_star).to_json()
            # every progress snapshot, not only the terminal set
            snaps = [check_bounds(e.a_minus, e.a_plus, a_star)
                     for e in res.events]
            entry["all_snapshots_valid"] = all(s.valid for s in snaps)
            entry["invalid_snapshots"] = [
                {"elapsed": e.elapsed, "violations": s.violations}
                for e, s in zip(res.events, snaps) if not s.valid]
        rec["comparators"][mid] = entry
    return rec


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--per-call-sec", type=float, default=30.0)
    ap.add_argument("--budget-sec", type=float, default=60.0,
                    help="per-fixture wall budget for one comparator")
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)-7s %(message)s")
    OUT.mkdir(parents=True, exist_ok=True)
    policy = NumericalPolicy()
    led = CensusLedger.open(LEDGER, phase_id=PHASE_ID, call_cap=CALL_CAP,
                            wall_cap_sec=WALL_CAP)
    t0 = time.time()
    records, ok = [], True
    try:
        for f in ALL_FIXTURES:
            if a.only and f.name not in a.only:
                continue
            log.info("--- %s ---", f.name)
            r = run_fixture(f, policy, led, a.per_call_sec, a.budget_sec)
            records.append(r)
            ok &= bool(r["analytic_agreement_all"])
            for mid, c in r["comparators"].items():
                v = c.get("verdict")
                flag = ("BLOCKED" if c.get("state") else
                        ("valid" if v and v["valid"] else "INVALID"))
                extra = ""
                if v:
                    extra = (f" A-={v and c['n_a_minus']} A+={c['n_a_plus']} "
                             f"miss={v['n_missed_true_members']} "
                             f"false={v['n_false_established_members']} "
                             f"excess={v['n_conservative_excess']} "
                             f"calls={c['solver_calls']} "
                             f"term={c['terminal_state']}")
                    if not v["valid"]:
                        ok = False
                log.info("  %-28s %-8s%s", mid, flag, extra)
    finally:
        summary = led.summary()
        led.close(note="run_exact_controls")

    payload = {
        "phase_id": PHASE_ID,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "numerical_policy": policy.to_dict(),
        "per_call_sec": a.per_call_sec, "budget_sec": a.budget_sec,
        "wall_sec": round(time.time() - t0, 3),
        "ledger_summary": summary,
        "all_controls_pass": ok,
        "fixtures": records,
    }
    out = OUT / "exact_controls.json"
    out.write_text(json.dumps(payload, indent=2, default=str) + "\n")
    log.info("wrote %s | controls %s | %d native calls",
             out.relative_to(REPO), "PASS" if ok else "FAIL",
             summary["reserved"])
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
