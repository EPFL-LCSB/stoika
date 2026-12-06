#!/usr/bin/env python
"""Independent direct-union study of a literature-motivated cofactor sensitivity."""
from __future__ import annotations

import argparse
from copy import deepcopy
from dataclasses import asdict, replace
import hashlib
from pathlib import Path
import sys

import gurobipy as gp

from census_evidence_policy import qualify_absence
from census_ledger import CensusLedger
from census_linear_activity import LinearActivityBackend, LinearNumericalPolicy
from census_union import solve_logged
from census_union_thermo import FrozenUnionBackend, digest
from qualify_publication_numerics import RootPolicy
from run_publication_study import REPO, case_from_record, stamp
from run_union_thermo_qualification import load, save

OUT = REPO / "results/census/cofactor_union"
CONFIG = REPO / "configs/census/cofactor_union.json"


def freeze(plan):
    task = load(REPO / plan["source_task"])
    original = load(REPO / task["frozen_file"])
    paths = []
    for context in plan["contexts"]:
        path = OUT / "frozen" / (context + ".json.gz")
        data = deepcopy(original)
        data["case"]["case_id"] = "iML1515_glucose_atp_fba_" + context
        if context == "glcd_unavailable":
            reaction = plan["cofactor_variant"]["reaction"]
            bounds = plan["cofactor_variant"]["bounds"]
            data["case"]["reactions"][reaction][1:] = bounds
            variable = next(v for v in data["problem"]["variables"] if v["name"] == reaction)
            variable["lb"], variable["ub"] = bounds
            data["problem"]["sha256"] = digest({k: v for k, v in data["problem"].items() if k != "sha256"})
        data["case"].pop("sha256", None)
        data["case"]["sha256"] = digest(data["case"])
        data["variant"] = context
        if path.exists():
            if load(path) != data:
                raise RuntimeError("changed frozen cofactor input")
        else:
            save(path, data)
        paths.append(path)
    sources = [CONFIG, Path(__file__).resolve(), REPO / plan["source_task"], REPO / task["frozen_file"], *paths]
    sources += [REPO / ("scripts/census/" + name + ".py") for name in
                ["census_evidence_policy", "census_linear_activity", "census_activity_numerics",
                 "census_union_thermo", "census_union", "census_scip_linear", "census_reference",
                 "census_ledger", "qualify_publication_numerics"]]
    hashes = {str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest() for path in sources}
    manifest = OUT / "protocol.json"
    if manifest.exists():
        if load(manifest)["source_sha256"] != hashes:
            raise RuntimeError("frozen cofactor study sources changed")
    else:
        save(manifest, {"plan": plan, "source_sha256": hashes, "frozen_utc": stamp()})
    return task, hashes


def lp_seed(b, case, policy, ledger, limit):
    """Continuous absolute-flux minimization supplies a seed, never a minimum."""
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.start()
        model, flux, _ = FrozenUnionBackend(b["problem"], arm="fba").build(replace(case, counted=()), policy, env)
        absolute = model.addVars(case.reactions, lb=0., name="seed_abs_flux")
        for j in flux:
            model.addConstr(absolute[j] >= flux[j])
            model.addConstr(absolute[j] >= -flux[j])
        model.setObjective(gp.quicksum(absolute.values()))
        with ledger.call(stage="cofactor_continuous_seed", kind="lp", detail={"case": case.case_id}) as rec:
            policy.apply(model, limit)
            model.optimize()
            rec.done(status=str(model.Status), runtime_sec=model.Runtime,
                     objective=model.ObjVal if model.SolCount else None, native_settings=policy.read_back(model))
        witness = None
        if model.SolCount:
            values = {j: float(variable.X) for j, variable in flux.items()}
            support = sorted(j for j in case.counted if abs(values[j]) >= policy.activity_eps)
            witness = {"flux": values, "activity": {j: float(j in support) for j in case.counted},
                       "support": support, "base_problem_sha256": b["problem"]["sha256"],
                       "base_primals": {v["name"]: model.getVarByName(v["name"]).X for v in b["problem"]["variables"]},
                       "activity_directions": {j: {"f": float(j in support and values[j] > 0),
                                                    "b": float(j in support and values[j] < 0)} for j in case.counted},
                       "qualified_minimum_lower": None}
            witness["audit"] = LinearActivityBackend(b["problem"], arm="fba").audit(case, policy, witness)
        save(OUT / "raw" / (b["variant"] + "_seed.json.gz"), {"witness": witness})
        model.dispose()
    return witness if witness and witness["audit"]["valid"] else None


def query_signature(b, case, policy, ceiling, unseen):
    return digest({"base_problem_sha256": b["problem"]["sha256"], "case_sha256": b["case"]["sha256"],
                   "activity_eps": policy.activity_eps, "absolute_ceiling": ceiling,
                   "unseen": None if unseen is None else sorted(unseen), "query": "cardinality_feasibility"})


def gurobi_query(b, case, policy, ledger, limit, ceiling, unseen):
    backend = LinearActivityBackend(b["problem"], arm="fba")
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.start()
        model, flux, active = backend.build(case, policy, env, k_star=0, slack=ceiling)
        if unseen is not None:
            model.addConstr(gp.quicksum(active[j] for j in unseen) >= 1)
        model.setObjective(0.)
        result = solve_logged(model, policy, ledger, stage="cofactor_independent_negative_check",
                              case_id=case.case_id, limit=limit,
                              detail={"absolute_ceiling": ceiling, "unseen": unseen})
        witness = backend.harvest(case, policy, model, flux, active, k_star=0, slack=ceiling) if model.SolCount else None
        result.update(solver="Gurobi", query_sha256=query_signature(b, case, policy, ceiling, unseen), witness=witness,
                      valid_membership=bool(witness and witness["audit"]["valid"] and
                                            (unseen is None or set(unseen) & set(witness["support"]))))
        model.dispose()
    return result


def compact(result, raw):
    return {**{k: v for k, v in result.items() if k != "witness"}, "raw_file": str(raw.relative_to(REPO)),
            "audit_valid": result["witness"]["audit"]["valid"] if result.get("witness") else None,
            "support": result["witness"]["support"] if result.get("witness") else None}


def minimum(b, plan, ledger, solve_scip_linear):
    context = b["variant"]
    done = OUT / (context + "_minimum.json")
    if done.exists():
        return load(done)
    case = case_from_record(b["case"])
    policy = RootPolicy(**b["policy"], method=0)
    seed = lp_seed(b, case, policy, ledger, plan["seed_lp_sec"])
    result = solve_scip_linear(b["problem"], case, policy, ledger, limit=plan["minimum_sec"], initial=seed)
    raw = OUT / "raw" / (context + "_minimum.json.gz")
    save(raw, result)
    upper = len(result["witness"]["support"]) if result["witness"] and result["witness"]["audit"]["valid"] else None
    independent = None
    qualified = False
    if result["certified_minimum"]:
        independent = gurobi_query(b, case, policy, ledger, plan["confirmation_sec"], upper - 1, None)
        independent_raw = OUT / "raw" / (context + "_minimum_confirmation.json.gz")
        save(independent_raw, independent)
        independent = compact(independent, independent_raw)
        qualified = independent["status"] == "infeasible" and not independent["valid_membership"]
        if independent["valid_membership"]:
            upper = len(independent["support"])
    record = {"context": context, "policy": asdict(policy), "scip": compact(result, raw),
              "independent_confirmation": independent, "minimum_lower": upper if qualified else 0,
              "minimum_upper": upper, "qualified_minimum": qualified,
              "scope": "Equal minimum only after audited SCIP optimum and independent Gurobi C=k-1 infeasibility"}
    save(done, record)
    print(f"{context} minimum [{record['minimum_lower']},{upper}] two-engine={qualified}", flush=True)
    return record


def union(b, prep, plan, slack, ledger, solve_scip_linear):
    context = b["variant"]
    done = OUT / f"{context}_union_m{slack}.json"
    if done.exists():
        return
    if not prep["qualified_minimum"]:
        save(done, {"context": context, "slack": slack, "executed": False,
                    "reason": "minimum not independently qualified; relative union remains unresolved"})
        return
    case = case_from_record(b["case"])
    policy = RootPolicy(**b["policy"], method=0)
    ceiling = prep["minimum_upper"] + slack
    initial = load(REPO / prep["scip"]["raw_file"])["witness"]
    seen = set(initial["support"])
    queries = []
    closed = False
    conflict = False
    for index in range(plan["max_expansion_queries"]):
        unseen = sorted(set(case.counted) - seen)
        if not unseen:
            closed = True
            break
        result = solve_scip_linear(b["problem"], case, policy, ledger, limit=plan["query_sec"],
                                   ceiling=ceiling, unseen=unseen)
        result["query_sha256"] = query_signature(b, case, policy, ceiling, unseen)
        raw = OUT / "raw" / f"{context}_m{slack}_q{index}.json.gz"
        save(raw, result)
        query = compact(result, raw)
        if result["valid_membership"]:
            gain = set(result["witness"]["support"]) - seen
            seen |= gain
            query["gain"] = sorted(gain)
        elif result["excluded"]:
            second = gurobi_query(b, case, policy, ledger, plan["confirmation_sec"], ceiling, unseen)
            second_raw = OUT / "raw" / f"{context}_m{slack}_q{index}_confirmation.json.gz"
            save(second_raw, second)
            query["confirmation"] = compact(second, second_raw)
            decision = qualify_absence(result, second)
            query["negative_decision"] = decision
            if decision["qualified"]:
                closed = True
            if second["valid_membership"]:
                seen |= set(second["witness"]["support"])
            conflict |= decision["conflict"]
        queries.append(query)
        save(done.with_suffix(".progress.json"), {"queries": queries, "a_minus": sorted(seen)})
        print(f"{context} m={slack} q={index} {result['status']} union>={len(seen)} closed={closed}", flush=True)
        if closed or not result["valid_membership"] and not (query.get("confirmation") or {}).get("valid_membership"):
            break
    save(done, {"context": context, "executed": True, "absolute_ceiling": ceiling, "slack": slack,
                "a_minus": sorted(seen), "a_plus": sorted(seen if closed else case.counted),
                "union_closed": closed, "negative_conflict": conflict, "queries": queries,
                "scope": "Direct expansion; no support enumeration; closure requires two independent numerical negatives"})
    if done.with_suffix(".progress.json").exists():
        done.with_suffix(".progress.json").unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=["minimum", "union"])
    from census_toolchain import scip_deps  # docs/census/TOOLCHAIN.md
    parser.add_argument("--scip-path", type=Path, default=scip_deps())
    args = parser.parse_args()
    sys.path.insert(0, str(args.scip_path))
    from census_scip_linear import solve_scip_linear
    import pyscipopt
    plan = load(CONFIG)
    OUT.mkdir(parents=True, exist_ok=True)
    _, hashes = freeze(plan)
    save(OUT / "environment.json", {"gurobi_version": gp.gurobi.version(), "pyscipopt_version": pyscipopt.__version__,
                                    "threads": 1, "source_sha256": hashes})
    ledger = CensusLedger.open(OUT / "native_calls.jsonl", phase_id=plan["phase_id"],
                              call_cap=plan["call_cap"], wall_cap_sec=plan["wall_cap_sec"])
    try:
        for context in plan["contexts"]:
            b = load(OUT / "frozen" / (context + ".json.gz"))
            if args.stage == "minimum":
                minimum(b, plan, ledger, solve_scip_linear)
            else:
                prep = load(OUT / (context + "_minimum.json"))
                for slack in plan["slacks"]:
                    union(b, prep, plan, slack, ledger, solve_scip_linear)
    finally:
        ledger.close()


if __name__ == "__main__":
    main()
