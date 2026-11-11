#!/usr/bin/env python
"""Run a bounded direct-union qualification in canonical CENSUS locations.

python scripts/census/run_union_qualification.py --stage smoke
python scripts/census/run_union_qualification.py --stage controls
python scripts/census/run_union_qualification.py --stage pilot

Completed stage outputs are never overwritten. All native calls, including
smoke checks, use this phase's ledger. Frozen historical phases are not used.
"""
from __future__ import annotations

import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import time

import gurobipy as gp

from census_fixtures import ALL_FIXTURES, matched_family
from census_ledger import CensusLedger
from census_reference import Case, NumericalPolicy
from census_union import case_record, prepare_family, run_union

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "configs/census/union_direct.json"
OUTPUT = REPO / "results/census/union_direct"
SOURCES = ["scripts/census/census_union.py", "scripts/census/run_union_qualification.py",
           "scripts/census/census_fixtures.py", "scripts/census/census_reference.py",
           "scripts/census/census_ledger.py", "configs/census/union_direct.json",
           "src/stoika/analysis/parsimony/reaction_activity/coverage_proof.py"]


def save(path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(path)


def controls(stage, config):
    for fx in ALL_FIXTURES:
        if stage == "smoke" and not fx.name.startswith(("f1_", "f2_", "f5")):
            continue
        truths = {0: {"union": sorted(fx.union) if fx.feasible else None,
                      "family_size": len(fx.family) if fx.family is not None else None,
                      "argument": fx.truth_argument}}
        if fx.feasible:
            # For each small fixture every non-structural counted reaction
            # belongs to a support within one extra component. F2 admits {b,c};
            # F4 admits the recycle q; F5 admits background plus either a or b.
            # Fixture.never means absent at m=0, NOT structurally blocked.
            # Only the named d decoys in this small catalogue stay blocked.
            truths[1] = {"union": sorted(set(fx.counted) - {j for j in fx.never if j.startswith("d")}),
                         "family_size": None, "argument": "One-extra-component construction; full-support checks retained."}
        yield Case(fx.name, fx.reactions, fx.counted, fx.requirement), truths, fx.k_star, {}
    if stage == "smoke":
        return
    for q in config["matched_widths"]:
        for coupled in (True, False):
            fx = matched_family(q, coupled=coupled, materialize_family=False)
            truths = {0: {"union": sorted(fx.union), "family_size": 2 if coupled else 2**q,
                          "argument": fx.truth_argument}}
            if q == 4:
                truths[1] = {"union": sorted(j for j in fx.counted if not j.startswith("d")),
                             "family_size": None, "argument": "c-route participants enter at k*+1; decoys stay blocked."}
            yield Case(fx.name, fx.reactions, fx.counted, fx.requirement), truths, q, {"q": q, "coupled": coupled}


def pilot_cases(config):
    path = REPO / "models/e_coli/e_coli_core/model.json"
    data = json.loads(path.read_text())
    inorganics = {"EX_co2_e", "EX_h_e", "EX_h2o_e", "EX_nh4_e", "EX_pi_e", "EX_o2_e"}
    for carbon, uptake in (("glucose", ("EX_glc__D_e", -10.)), ("acetate", ("EX_ac_e", -30.))):
        for oxygen in ("aerobic", "anaerobic"):
            reactions = {}
            counted = []
            for r in data["reactions"]:
                j, stoich = r["id"], r["metabolites"]
                lb, ub = float(r["lower_bound"]), float(r["upper_bound"])
                if len(stoich) == 1:
                    if j not in inorganics:
                        lb = max(0., lb)
                    if j == uptake[0]:
                        lb = uptake[1]
                    if j == "EX_o2_e" and oxygen == "anaerobic":
                        lb = 0.
                else:
                    counted.append(j)
                reactions[j] = (stoich, lb, ub)
            case = Case(f"ecoli_core_{carbon}_{oxygen}", reactions, tuple(sorted(counted)),
                        ("BIOMASS_Ecoli_core_w_GAM", config["pilot_growth_floor"]))
            yield case, {m: {"union": None, "family_size": None, "argument": "No analytical truth; compare independent query algorithms."}
                         for m in config["pilot_slacks"]}, None, {
                             "model": str(path.relative_to(REPO)), "model_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                             "carbon": carbon, "oxygen": oxygen}


def compact(result):
    return {k: v for k, v in result.items() if k not in {"witnesses", "queries"}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("smoke", "controls", "pilot"), required=True)
    args = parser.parse_args()
    config = json.loads(CONFIG.read_text())
    OUTPUT.mkdir(parents=True, exist_ok=True)
    destination = OUTPUT / f"{args.stage}.json"
    if destination.exists() or (OUTPUT / f"{args.stage}.progress.json").exists():
        raise SystemExit("Stage already has evidence. Preserve it; use a new declared phase for a retry.")
    policy = NumericalPolicy(activity_eps=config["activity_epsilon"], presolve=config["presolve"],
                             threads=config["threads"], feasibility_tol=config["feasibility_tolerance"])
    ledger = CensusLedger.open(OUTPUT / "native_calls.jsonl", phase_id=config["phase_id"],
                              call_cap=config["call_cap"], wall_cap_sec=config["wall_cap_sec"])
    seeds = config["pilot_seeds"] if args.stage == "pilot" else ([0] if args.stage == "smoke" else config["control_seeds"])
    stream = pilot_cases(config) if args.stage == "pilot" else controls(args.stage, config)
    result = {"stage": args.stage, "phase_id": config["phase_id"], "config": config,
              "utc_started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "python": platform.python_version(), "gurobi": list(gp.gurobi.version()),
              "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip(),
              "source_sha256": {p: hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in SOURCES},
              "policy": policy.to_dict(), "cases": [], "preparations": [], "runs": []}
    try:
        for case, truths, expected_k, annotations in stream:
            result["cases"].append({**case_record(case), "truths": truths, **annotations})
            for seed in seeds:
                p = replace(policy, seed=seed)
                prep = prepare_family(case, p, ledger, limit=config["minimum_time_limit_sec"])
                prep.update(case_id=case.case_id, seed=seed, expected_k=expected_k)
                result["preparations"].append(prep)
                print(f"{case.case_id} seed={seed} k={prep['k_star']} status={prep['status']} certified={prep['certified']}", flush=True)
                if prep["certified"]:
                    if expected_k is not None and prep["k_star"] != expected_k:
                        raise RuntimeError("certified cardinality disagrees with analytical truth")
                    for slack, truth in truths.items():
                        for method in config["methods"]:
                            run = run_union(case, p, ledger, prep, method=method, slack=slack,
                                            budget_sec=config["method_wall_budget_sec"],
                                            per_call_sec=config["per_call_time_limit_sec"],
                                            call_cap=config["method_call_cap"], hybrid_batches=config["hybrid_batches"])
                            if truth["union"] is not None:
                                target = set(truth["union"])
                                run["truth_check"] = {"false_possible": sorted(set(run["a_minus"])-target),
                                                      "false_excluded": sorted(target-set(run["a_plus"])),
                                                      "correct_closed_union": run["union_closed"] and set(run["a_minus"]) == target}
                            result["runs"].append(run)
                            print(f"  m={slack} {method}: {run['terminal']} union={len(run['a_minus'])} unknown={len(run['unresolved'])} calls={run['solver_calls']} time={run['wall_sec']:.3f}s", flush=True)
                            save(OUTPUT / f"{args.stage}.progress.json", result)
                else:
                    save(OUTPUT / f"{args.stage}.progress.json", result)
        result["native_calls_cumulative"] = ledger.used
        result["utc_finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        save(destination, result)
        summary = {**result, "runs": [compact(r) for r in result["runs"]],
                   "preparations": [{k: v for k, v in p.items() if k != "witness"} for p in result["preparations"]]}
        summary["raw_file_sha256"] = hashlib.sha256(destination.read_bytes()).hexdigest()
        save(OUTPUT / f"{args.stage}_summary.json", summary)
        print(f"Saved {destination}; cumulative native calls={ledger.used}", flush=True)
    finally:
        ledger.close()


if __name__ == "__main__":
    main()
