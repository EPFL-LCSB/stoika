#!/usr/bin/env python
"""Reaudit the October follow-up without starting a native optimization."""
from __future__ import annotations

from collections import Counter
from copy import deepcopy
import csv
import hashlib
import json
import statistics

import gurobipy as gp

from census_evidence_policy import qualify_absence
from census_exact_point import verify_exact_point
from census_linear_activity import LinearActivityBackend
from census_linear_certificate import audit_linear_point, native_linear_data
from qualify_publication_numerics import RootPolicy
from run_cofactor_union_study import query_signature
from run_publication_study import REPO, case_from_record


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

from run_union_thermo_qualification import load, save

OUT = REPO / "results/census/participation_followup"
PHASES = ["numerical_qualification_20261004", "cofactor_union_20261004",
          "brave_comparison_20261004", "cofactor_absolute_20261004", "floor_qualification_20261004"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ledger_record(phase):
    path = REPO / "results/census" / census_folder(phase) / "native_calls.jsonl"
    records = [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
    counts = Counter(r["event"] for r in records)
    finished = counts["reserved"] == counts["started"] == counts["completed"]
    finished &= counts["phase_open"] == counts["phase_close"]
    return {"phase": phase, "events": dict(counts), "complete": finished,
            "calls": counts["reserved"],
            "native_sec": sum(r.get("runtime_sec", 0.) for r in records if r["event"] == "completed")}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    errors = []
    rejected = []
    source_changes = []
    for phase in PHASES + ["exact_counterexample_20261004", "exact_counterexample/refined"]:
        protocol = load(REPO / "results/census" / census_folder(phase) / "protocol.json")
        for name, expected in protocol["source_sha256"].items():
            if not (REPO / name).exists() or sha(REPO / name) != expected:
                source_changes.append(name)
    ledgers = [ledger_record(phase) for phase in PHASES]
    summary = {"parent_summary": "results/census/participation_study/summary.json",
               "parent_summary_sha256": sha(REPO / "results/census/participation_study/summary.json"),
               "ledgers": ledgers, "native_calls": sum(r["calls"] for r in ledgers),
               "source_changes": sorted(set(source_changes)), "errors": errors,
               "native_optimization_started_by_analysis": False}
    folder = REPO / "results/census/exact_counterexample"
    native = load(folder / "native_model.json.gz")
    exact = load(folder / "refined/rational_point.json.gz")["point"]
    exact_audit = verify_exact_point(native["rows"], native["variables"], exact)
    summary["exact_counterexample"] = {**load(folder / "refined/verification.json"), "repeated_exact_audit": exact_audit}
    if not exact_audit["valid"]:
        errors.append("rational counterexample fails native rows")
    point_path = REPO / "results/census/participation_study/counterexample/feasible_counterexample.sol"
    known = {line.split()[0]: float(line.split()[1]) for line in point_path.read_text().splitlines()
             if line.strip() and not line.startswith("#")}
    numerical = REPO / "results/census/numerical_qualification"
    profiles = load(numerical / "protocol.json")["plan"]["profiles"]
    diagnostics = []
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.start()
        model = gp.read(str(REPO / "results/census/participation_study/counterexample/acetate_lysine_C39_expansion.lp"), env=env)
        rows, variables = native_linear_data(model)
        exported_audit = verify_exact_point(rows, variables, exact)
        summary["exact_counterexample"]["repeated_exported_audit"] = exported_audit
        if not exported_audit["valid"]:
            errors.append("rational counterexample fails exported rows")
        for profile in profiles:
            record = load(numerical / (profile["id"] + ".json"))
            primals = load(numerical / "raw" / (profile["id"] + ".json.gz"))["point"]
            audit = audit_linear_point(rows, variables, primals, integer=not profile["relax"]) if primals else None
            if not audit_linear_point(rows, variables, known, integer=True)["valid"]:
                errors.append("known floating point fails archived model")
            if audit and not audit["valid"]:
                errors.append(profile["id"] + " positive fails audit")
            diagnostics.append({"id": profile["id"], "relax": profile["relax"], "status": record["status"],
                                "native_sec": record["native_sec"], "audit": audit})
        model.dispose()
    summary["numerical_diagnostics"] = diagnostics
    summary["archived_false_negative"] = load(REPO / "results/census/participation_study/counterexample/reload_default.json")
    comparison = REPO / "results/census/brave_comparison"
    targets = [load(path) for path in sorted(comparison.glob("q*.json"))]
    methods = {}
    comparison_table = []
    witness_count = 0
    for target in targets:
        raw = load(REPO / target["raw_file"])
        case = case_from_record(raw["case"])
        backend = LinearActivityBackend(raw["problem"], arm="fba")
        policy = RootPolicy(**target["policy"])
        for witness in raw["census"]["witnesses"]:
            audit = backend.audit(case, policy, witness, k_star=0, slack=target["absolute_ceiling"])
            witness_count += 1
            if not audit["valid"]:
                errors.append(target["key"] + " witness failed audit")
        for record in target["runs"]:
            truth = set(target["truth"])
            valid = set(record["a_minus"]) <= truth <= set(record["a_plus"])
            valid &= not record["union_closed"] or set(record["a_minus"]) == truth
            if not valid or record["invalid"]:
                errors.append(target["key"] + "/" + record["method"] + " incorrect bounds")
            comparison_table.append({"target": target["key"], "q": target["q"], "coupled": target["coupled"],
                                     "ceiling_offset": target["ceiling_offset"], "seed": target["seed"],
                                     **{k: record[k] for k in ["method", "union_closed", "wall_sec", "native_api_calls", "consequence_updates"]}})
    for method in ["asp_brave", "census_expansion"]:
        records = [row for row in comparison_table if row["method"] == method]
        methods[method] = {"targets": len(records), "closed": sum(r["union_closed"] for r in records),
                           "median_wall_sec": statistics.median(r["wall_sec"] for r in records),
                           "total_wall_sec": sum(r["wall_sec"] for r in records),
                           "open_targets": [r["target"] for r in records if not r["union_closed"]]}
    summary["brave_comparison"] = {"methods": methods, "target_count": len(targets),
                                    "scope": load(comparison / "protocol.json")["plan"]["scope"],
                                    "all_bounds_contain_analytical_truth": not any("incorrect bounds" in e for e in errors)}
    with (OUT / "brave_comparison.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, delimiter="\t", fieldnames=list(comparison_table[0]))
        writer.writeheader()
        writer.writerows(comparison_table)
    cofactor = REPO / "results/census/cofactor_union"
    absolute = REPO / "results/census/cofactor_absolute"
    task_bounds = []
    respirations = [load(path) for path in sorted(absolute.glob("respiratory_*.json"))]
    for context in ["native", "glcd_unavailable"]:
        b = load(cofactor / "frozen" / (context + ".json.gz"))
        case = case_from_record(b["case"])
        policy = RootPolicy(**b["policy"], method=0)
        backend = LinearActivityBackend(b["problem"], arm="fba")
        prep = load(cofactor / (context + "_minimum.json"))
        points = []
        for raw in sorted((cofactor / "raw").glob(context + "_*.json.gz")):
            result = load(raw)
            if result.get("witness"):
                witness = result["witness"]
                audit = backend.audit(case, policy, witness)
                witness_count += 1
                if audit["valid"]:
                    points.append(witness)
                elif (result.get("accepted") or result.get("valid_membership") or result.get("certified_minimum")):
                    errors.append(str(raw) + " accepted witness failed audit")
        if context == "native":
            for record in respirations:
                result = load(REPO / record["raw_file"])
                if result["witness"]:
                    audit = backend.audit(case, policy, result["witness"])
                    witness_count += 1
                    if record["accepted"] and not audit["valid"]:
                        errors.append(record["raw_file"] + " respiratory witness failed audit")
                    if record["accepted"]:
                        points.append(result["witness"])
        target_records = [load(path) for path in sorted(absolute.glob(context + "_C*.json")) if not path.name.endswith(".progress.json")]
        for target in target_records:
            for query in target["queries"]:
                for record in [query] + ([query["confirmation"]] if query.get("confirmation") else []):
                    result = load(REPO / record["raw_file"])
                    expected = query_signature(b, case, policy, target["absolute_ceiling"], query["unseen"])
                    if record["query_sha256"] != expected:
                        errors.append(record["raw_file"] + " query identity changed")
                    if result.get("witness"):
                        audit = backend.audit(case, policy, result["witness"], k_star=0, slack=target["absolute_ceiling"])
                        witness_count += 1
                        if not audit["valid"]:
                            rejected.append({"raw_file": record["raw_file"], "failures": audit["failures"]})
                        if record["valid_membership"] and not audit["valid"]:
                            errors.append(record["raw_file"] + " query witness failed audit")
                        if record["valid_membership"]:
                            points.append(result["witness"])
                if query.get("confirmation") and qualify_absence(query, query["confirmation"]) != query["negative_decision"]:
                    errors.append("negative promotion changed")
        for target in target_records:
            ceiling = target["absolute_ceiling"]
            known_union = set().union(*(set(w["support"]) for w in points if len(w["support"]) <= ceiling))
            low, high = set(target["a_minus"]), set(target["a_plus"])
            if not low <= known_union <= high or target["union_closed"] != (low == high):
                errors.append(context + "/" + str(ceiling) + " union invariant")
            task_bounds.append({"context": context, "absolute_ceiling": ceiling,
                                "inner_size": len(known_union), "outer_size": len(high),
                                "a_minus": sorted(known_union), "a_plus": sorted(high),
                                "union_closed": known_union == high,
                                "minimum_bracket": [prep["minimum_lower"], prep["minimum_upper"]],
                                "scip_minimum_status": prep["scip"]["status"], "queries": target["queries"]})
    summary["cofactor_targets"] = task_bounds
    summary["respiratory_fixed_supports"] = respirations
    summary["cofactor_minima"] = [load(cofactor / (context + "_minimum.json")) for context in ["native", "glcd_unavailable"]]
    higher = REPO / "results/census/floor_qualification"
    summary["higher_floor"] = {"counterexample": load(higher / "counterexample.json"), "contexts": []}
    for path in sorted(higher.glob("*.json")):
        record = load(path)
        if "context" not in record:
            continue
        b = load(REPO / record["frozen_input"])
        case = case_from_record(b["case"])
        policy = RootPolicy(**record["policy"])
        backend = LinearActivityBackend(b["problem"], arm="fba")
        for key in ["gurobi_minimum", "scip_minimum"]:
            result = load(REPO / record[key]["raw_file"])
            if result.get("witness"):
                audit = backend.audit(case, policy, result["witness"])
                witness_count += 1
                if record[key]["audit_valid"] and not audit["valid"]:
                    errors.append(record[key]["raw_file"] + " higher-floor witness failed audit")
        summary["higher_floor"]["contexts"].append(record)
    native_b = load(cofactor / "frozen/native.json.gz")
    unavailable_b = load(cofactor / "frozen/glcd_unavailable.json.gz")
    summary["cofactor_counted_universe"] = len(native_b["case"]["counted"])
    if native_b["problem"]["constraints"] != unavailable_b["problem"]["constraints"] or native_b["problem"]["indicators"] != unavailable_b["problem"]["indicators"]:
        errors.append("cofactor variant changes base rows")
    if any(a != b for a, b in zip(native_b["problem"]["variables"], unavailable_b["problem"]["variables"])
           if a["name"] != "GLCDpp"):
        errors.append("cofactor variant changes another variable")
    examples = []
    supports = []
    for context in ["native", "glcd_unavailable"]:
        b = native_b if context == "native" else unavailable_b
        case = case_from_record(b["case"])
        policy = RootPolicy(**b["policy"], method=0)
        result = load(cofactor / "raw" / (context + "_minimum.json.gz"))
        witness = deepcopy(result["witness"])
        factor = case.requirement[1] / witness["flux"]["ATPM"]
        witness["flux"] = {j: value * factor for j, value in witness["flux"].items()}
        if any(v["type"] != "continuous" for v in b["problem"]["variables"]):
            raise RuntimeError("normalization requires a continuous FBA base")
        witness["base_primals"] = {j: value * factor for j, value in witness["base_primals"].items()}
        audit = LinearActivityBackend(b["problem"], arm="fba").audit(case, policy, witness)
        witness_count += 1
        if not audit["valid"]:
            errors.append(context + " normalized point fails full audit")
        examples.append({"context": context, "support_size": len(witness["support"]), "support": witness["support"],
                         "atp": witness["flux"]["ATPM"], "glucose": -witness["flux"]["EX_glc__D_e"],
                         "oxygen": -witness["flux"]["EX_o2_e"], "gluconate": witness["flux"]["EX_glcn_e"],
                         "lactate": witness["flux"]["EX_lac__D_e"], "audit_valid": audit["valid"],
                         "atp_per_glucose": witness["flux"]["ATPM"] / -witness["flux"]["EX_glc__D_e"],
                         "scope": "Reaudited feasible witness normalized to the common ATP requirement; no global yield or cardinality optimum claim"})
        if context == "glcd_unavailable":
            witness["base_problem_sha256"] = native_b["problem"]["sha256"]
            lift = LinearActivityBackend(native_b["problem"], arm="fba").audit(case_from_record(native_b["case"]), policy, witness)
            if not lift["valid"]:
                errors.append("cofactor-restricted point fails native-family lift")
        supports.append(set(witness["support"]))
    common = supports[0] | supports[1]
    # The already accepted second glucose-transporter witness also fits C=15.
    for record in respirations:
        if record["accepted"]:
            common |= set(record["support"])
    summary["cofactor_common_ceiling"] = {"absolute_ceiling": 15, "native_inner": sorted(common),
                                         "unavailable_inner": examples[1]["support"],
                                         "scope": "Positive witnesses under the same ceiling; no subtraction of open unions"}
    summary["task_flux_examples"] = examples
    summary["audit_rejections"] = rejected
    summary["witness_records_reaudited"] = witness_count
    summary["qualification_passed"] = not errors and not source_changes and all(r["complete"] for r in ledgers)
    save(OUT / "summary.json", summary)
    save(OUT / "verification.json", {"qualification_passed": summary["qualification_passed"],
                                     "errors": errors, "source_changes": summary["source_changes"],
                                     "native_optimization_started": False,
                                     "exact_counterexample_reverified": exact_audit["valid"] and exported_audit["valid"],
                                     "complete_ledgers": all(r["complete"] for r in ledgers)})
    print({"qualified": summary["qualification_passed"], "errors": errors, "source_changes": source_changes,
           "native_calls": summary["native_calls"], "brave_comparison": methods,
           "cofactor_targets": [(r["context"], r["absolute_ceiling"], r["inner_size"], r["outer_size"]) for r in task_bounds]})
    if not summary["qualification_passed"]:
        raise RuntimeError("follow-up evidence qualification failed")


if __name__ == "__main__":
    main()
