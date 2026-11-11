#!/usr/bin/env python3
"""Replay every saved full flux and audit paired budget/strategy outcome grids."""
from __future__ import annotations
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import statistics
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_pilot as Q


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


def source_witness_errors(S, lower, upper, flux, objective, claimed_objective, growth, floor):
    import numpy as np
    return {"row_residual": float(np.max(np.abs(S @ flux), initial=0)),
            "bound_violation": float(max(0, np.max(lower - flux, initial=0), np.max(flux - upper, initial=0))),
            "objective_error": abs(float(objective @ flux) - claimed_objective),
            "growth_floor_violation": 0.0 if floor is None else max(0.0, floor - float(growth @ flux))}


def audit_trial(path, policy, models, matrices, entries, expected_models, phase):
    import numpy as np
    Q.validate_states(path)
    data = json.loads(path.read_text())
    assert data["policy_sha256"] == Q.sha(Q.CFG / "pilot_policy.json")
    assert data["solver_profile"] == Q.R.PROFILE
    assert data["phase"] == phase
    schedule = policy["execution_blocks"][phase][data["block"]]
    assert data["condition_order"] == schedule["condition_order"]
    assert data["model_order"] == [name for name in schedule["model_order"] if name in expected_models]
    budget = data["requested_queries_per_member_condition"]
    assert budget in policy["budgets"]
    expected_grid = {(name, c["id"]) for name in expected_models for c in policy["conditions"]}
    record_grid = {(r["model_id"], r["condition"]) for r in data["records"]}
    assert len(data["records"]) == len(record_grid) == len(expected_grid) and record_grid == expected_grid
    expected_sequence = [(pass_id, condition, name)
                         for pass_id, condition in enumerate(schedule["condition_order"])
                         for name in data["model_order"]]
    assert [(r["pass_id"], r["condition"], r["model_id"]) for r in data["records"]] == expected_sequence
    for field in ["imports_seconds", "common_input_and_audit_setup_seconds", "setup_seconds", "cohort_total_seconds", "cleanup_and_witness_close_seconds"]:
        assert math.isfinite(data[field]) and data[field] >= 0, (path, field)
    assert data["cohort_total_seconds"] > 0
    if data["framework"] == "native":
        apath = path.parent / f"artifacts_b{data['block']}" / "members_preparation.json"
        assert Q.sha(apath) == data["artifact_manifest_sha256"]
        preparation = json.loads(apath.read_text())
        assert preparation["state"] == "completed" and preparation["policy_sha256"] == data["policy_sha256"]
        assert preparation["preparation_total_seconds"] == data["artifact_preparation_internal_seconds"]
        assert set(preparation["members"]) == expected_models
    witness_answers = {}
    outcomes = {}
    counts = {"requested_answers": len(expected_grid) * budget, "accepted_answers": 0,
              "executed_solves": 0, "unavailable_answers": 0, "nonpositive_growth_skips": 0,
              "memoized_answers": 0, "zero_optima": 0, "box_capped_optima": 0}
    records = {(r["model_id"], r["condition"]): r for r in data["records"]}
    for record in data["records"]:
        name, condition = record["model_id"], record["condition"]
        queries = entries[name]["queries"][:budget]
        answers = record["answers"]
        assert [a["query"] for a in answers] == [q["name"] for q in queries]
        assert len(answers) == budget
        growth = answers[0]
        assert growth["state"] == "accepted_optimal"
        positive = growth["objective"] > policy["positive_growth_threshold"]
        if record["memoized"]:
            earlier = record["reused_from_condition"]
            assert earlier != condition
            assert policy["condition_mapping"][name][earlier]["final_bound_sha256"] == policy["condition_mapping"][name][condition]["final_bound_sha256"]
            assert not records[(name, earlier)]["memoized"]
        else:
            assert record["switch_gate"] == "passed_exact_all_columns_and_floor"
            assert record["input_gate"]["solver_profile_readback"] == Q.R.PROFILE
            if data["framework"] == "native":
                gate = record["input_gate"]
                assert gate["state"] == "passed_source_split_lp_artifact_tolerance"
                assert gate["variables"] == 2 * len(models[name]["reactions"])
                assert gate["rows"] == len(models[name]["metabolites"])
                for field in ["matrix_max_absolute_error", "bound_max_absolute_error", "objective_max_absolute_error"]:
                    assert gate[field] <= policy["artifact_control"]["matrix_roundtrip_absolute_tolerance"]
        for field in ["build_seconds", "construction_seconds", "input_gate_seconds", "switch_seconds", "witness_write_seconds", "model_total_seconds"]:
            assert math.isfinite(record[field]) and record[field] >= 0, (path, name, condition, field)
        for query, answer in zip(queries, answers):
            key = (name, condition, query["name"])
            outcome = {"state": answer["state"], "status": answer.get("status"),
                       "reason": answer.get("reason"), "objective": answer.get("objective")}
            outcomes[key] = outcome
            if query["state"] == "unavailable":
                assert answer["state"] == "unavailable" and answer["reason"] == query["reason"]
                counts["unavailable_answers"] += 1
            elif query["name"] != "growth" and not positive:
                assert answer["state"] == "not_run" and answer["reason"] == "qualified_nonpositive_growth"
                counts["nonpositive_growth_skips"] += 1
            else:
                assert answer["state"] == "accepted_optimal" and answer["status"] == 2
                counts["accepted_answers"] += 1
                if abs(answer["objective"]) <= policy["comparison_absolute_tolerance"]:
                    counts["zero_optima"] += 1
                if answer["objective_at_box_ceiling"]:
                    counts["box_capped_optima"] += 1
                floor = None if query["name"] == "growth" else max(0.0, policy["growth_fraction"] * growth["objective"] - policy["growth_floor_allowance"])
                assert answer["floor"] == floor
                assert answer["returned_flux_count"] == len(models[name]["reactions"])
                witness_answers.setdefault(answer["witness_index"], []).append((key, answer, query, floor))
            counts["executed_solves"] += int(bool(answer.get("executed")))
            counts["memoized_answers"] += int(bool(answer.get("memoized")))
    assert counts["accepted_answers"] + counts["unavailable_answers"] + counts["nonpositive_growth_skips"] == counts["requested_answers"]
    archive = data["witness_archive"]
    wpath = Q._in_archive(ROOT, archive["path"])
    assert Q.sha(wpath) == archive["sha256"] and wpath.stat().st_size == archive["bytes"]
    max_errors = {key: 0.0 for key in ["row_residual", "bound_violation", "objective_error", "growth_floor_violation"]}
    seen = set()
    with gzip.open(wpath, "rt", encoding="utf-8") as stream:
        for line in stream:
            witness = json.loads(line)
            index = witness["index"]
            assert index not in seen and index in witness_answers
            seen.add(index)
            vector = np.asarray(witness["net_flux_source_reaction_order"], dtype=float)
            assert np.isfinite(vector).all()
            for (name, condition, query_name), answer, query, floor in witness_answers[index]:
                assert witness["model_id"] == name and witness["query"] == query_name
                assert policy["condition_mapping"][name][witness["condition"]]["final_bound_sha256"] == policy["condition_mapping"][name][condition]["final_bound_sha256"]
                source = models[name]
                assert vector.shape == (len(source["reactions"]),)
                coefficients = np.asarray([query["coefficients"].get(r["id"], 0) for r in source["reactions"]], dtype=float)
                growth = np.asarray([entries[name]["queries"][0]["coefficients"].get(r["id"], 0) for r in source["reactions"]], dtype=float)
                S, lower, upper = matrices[(name, condition)]
                errors = source_witness_errors(S, lower, upper, vector, coefficients, answer["objective"], growth, floor)
                assert max(errors.values()) <= policy["audit_absolute_tolerance"], (path, name, condition, query_name, errors)
                assert abs(float(growth @ vector) - answer["biomass_value"]) <= policy["audit_absolute_tolerance"]
                box = float(np.where(coefficients >= 0, coefficients * upper, coefficients * lower).sum())
                assert abs(box - answer["objective_box_ceiling"]) <= policy["audit_absolute_tolerance"]
                for key, value in errors.items():
                    max_errors[key] = max(max_errors[key], value)
    assert len(seen) == archive["unique_flux_vectors"] == counts["executed_solves"]
    assert seen == set(witness_answers), "Every returned solution has a complete stored witness"
    memory = data["execution_local_memory_before_final_write"]
    assert memory["VmHWM_bytes"] >= memory["VmRSS_bytes"] > 0
    return data, outcomes, counts, max_errors


def compare_outcomes(reference, candidate, tolerance):
    assert set(reference) == set(candidate), "Outcome identities differ"
    maximum = 0.0
    for key, left in reference.items():
        right = candidate[key]
        for field in ["state", "status", "reason"]:
            assert left[field] == right[field], (key, field, left, right)
        if left["objective"] is not None:
            error = abs(left["objective"] - right["objective"])
            maximum = max(maximum, error)
            assert error <= tolerance, (key, error)
    return maximum


def analyze(phase):
    policy = Q.verify(True)
    manifest_path = Q.OUT / phase / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    assert manifest["state"] == "completed" and manifest["policy_sha256"] == Q.sha(Q.CFG / "pilot_policy.json")
    p = dict(policy)
    if phase == "smoke":
        p["models"] = p["models"][:p["smoke_first_members"]]
    models, _, matrices, _ = Q.R.load_inputs(p)
    entries = {e["model_id"]: e for e in p["models"]}
    expected_trials = len(p["execution_blocks"][phase]) * len(p["budgets"]) * len(p["arms"])
    assert len(manifest["trials"]) == expected_trials
    expected_trial_identities = {(schedule["block"], budget, arm["framework"], arm["strategy"])
                                 for schedule in p["execution_blocks"][phase]
                                 for budget in p["budgets"] for arm in p["arms"]}
    expected_manifest_sequence = [(schedule["block"], budget, arm["framework"], arm["strategy"])
                                  for schedule in p["execution_blocks"][phase]
                                  for budget in schedule["budgets"] for arm in schedule["arms"]]
    assert [(e["block"], e["budget"], e["framework"], e["strategy"]) for e in manifest["trials"]] == expected_manifest_sequence
    preparation_events = {event["block"]: event for event in manifest["artifact_preparations"]}
    assert len(preparation_events) == len(manifest["artifact_preparations"]) == len(p["execution_blocks"][phase])
    assert set(preparation_events) == {s["block"] for s in p["execution_blocks"][phase]}
    for block, event in preparation_events.items():
        assert event["exit_code"] == 0 and math.isfinite(event["preparation_subprocess_seconds"]) and event["preparation_subprocess_seconds"] > 0
        apath = manifest_path.parent / f"artifacts_b{block}" / "members_preparation.json"
        artifacts = json.loads(apath.read_text())
        assert artifacts["state"] == "completed" and artifacts["policy_sha256"] == manifest["policy_sha256"]
        assert set(artifacts["members"]) == set(models)
        assert event["preparation_subprocess_seconds"] >= artifacts["preparation_total_seconds"] > 0
        memory = artifacts["execution_local_memory_before_final_write"]
        assert memory["VmHWM_bytes"] >= memory["VmRSS_bytes"] > 0
        for name, artifact in artifacts["members"].items():
            mpath, spath = Q._in_archive(ROOT, artifact["mps_path"]), Q._in_archive(ROOT, artifact["sidecar_path"])
            assert Q.sha(mpath) == artifact["mps_sha256"] and Q.sha(spath) == artifact["sidecar_sha256"]
            assert mpath.stat().st_size == artifact["mps_bytes"] and spath.stat().st_size == artifact["sidecar_bytes"]
            side = json.loads(spath.read_text())
            assert side["source_sha256"] == Q.R.digest_object(models[name])
            assert side["reaction_ids"] == [r["id"] for r in models[name]["reactions"]]
            assert len(side["forward_names"]) == len(side["reverse_names"]) == len(side["reaction_ids"])
            gate = artifact["input_gate"]
            assert gate["solver_profile_readback"] == Q.R.PROFILE
            for field in ["matrix_max_absolute_error", "bound_max_absolute_error", "objective_max_absolute_error"]:
                assert gate[field] == 0.0, "Direct native preparation must exactly reproduce source mathematics"
    outcomes = {}
    rows = []
    source_errors = []
    counts_by_budget = {}
    for event in manifest["trials"]:
        assert event["exit_code"] == 0
        path = Q._in_archive(ROOT, event["output"])
        data, answer_grid, counts, errors = audit_trial(path, p, models, matrices, entries, set(entries), phase)
        for field in ["worker_subprocess_seconds", "preparation_inclusive_derived_seconds"]:
            assert math.isfinite(event[field]) and event[field] > 0
        assert event["worker_subprocess_seconds"] >= data["cohort_total_seconds"]
        expected_preparation = preparation_events[event["block"]]["preparation_subprocess_seconds"] if event["framework"] == "native" else 0.0
        assert event["preparation_subprocess_seconds"] == expected_preparation
        assert event["preparation_inclusive_derived_seconds"] == event["worker_subprocess_seconds"] + expected_preparation
        identity = (event["block"], event["budget"], event["framework"], event["strategy"])
        assert identity not in outcomes
        assert data["block"] == event["block"] and data["requested_queries_per_member_condition"] == event["budget"]
        assert data["framework"] == event["framework"] and data["strategy"] == event["strategy"]
        outcomes[identity] = answer_grid
        counts_by_budget.setdefault(event["budget"], counts)
        assert counts == counts_by_budget[event["budget"]], "Query execution/state counts differ across paired jobs"
        hwm = data["execution_local_memory_before_final_write"]["VmHWM_bytes"]
        if data["framework"] == "native":
            hwm = max(hwm, data["artifact_preparation_peak_rss_bytes"])
        construction = data.get("union_construction_seconds", 0.0) + sum(r["construction_seconds"] for r in data["records"])
        row = dict(event, budget=event["budget"], arm=f"{event['framework']}__{event['strategy']}",
                   firstuse_s=event["preparation_inclusive_derived_seconds"],
                   preparedonly_s=event["worker_subprocess_seconds"] if data["framework"] == "native" else None,
                   worker_s=event["worker_subprocess_seconds"], internal_job_s=data["cohort_total_seconds"],
                   construction_s=construction, construction_fraction_of_firstuse=construction / event["preparation_inclusive_derived_seconds"],
                   peak_rss_mib=hwm / 2**20, witness_bytes=data["witness_archive"]["bytes"],
                   native_solver_wall_s=sum(a.get("solve_wall_seconds", 0) for r in data["records"] for a in r["answers"]),
                   source_extraction_audit_s=sum(a.get("extraction_and_audit_seconds", 0) for r in data["records"] for a in r["answers"]),
                   witness_write_s=sum(r.get("witness_write_seconds", 0) for r in data["records"] if not r["memoized"]),
                   **counts)
        rows.append(row)
        source_errors.append(errors)
    assert set(outcomes) == expected_trial_identities, "Complete fixed trial grid, no missing or substituted strategy/budget/block"
    max_scalar = 0.0
    cross_arm_comparisons = 0
    cross_budget_comparisons = 0
    cross_block_comparisons = 0
    for schedule in p["execution_blocks"][phase]:
        block = schedule["block"]
        for budget in p["budgets"]:
            reference = outcomes[(block, budget, "strata", "cache")]
            for arm in p["arms"]:
                if arm["framework"] == "strata":
                    continue
                candidate = outcomes[(block, budget, arm["framework"], arm["strategy"])]
                max_scalar = max(max_scalar, compare_outcomes(reference, candidate, p["comparison_absolute_tolerance"]))
                cross_arm_comparisons += len(reference)
        for arm in p["arms"]:
            full = outcomes[(block, 30, arm["framework"], arm["strategy"])]
            for budget in [1, 3, 10]:
                smaller = outcomes[(block, budget, arm["framework"], arm["strategy"])]
                subset = {key: full[key] for key in smaller}
                max_scalar = max(max_scalar, compare_outcomes(smaller, subset, p["comparison_absolute_tolerance"]))
                cross_budget_comparisons += len(smaller)
    reference_block = p["execution_blocks"][phase][0]["block"]
    for schedule in p["execution_blocks"][phase][1:]:
        for budget in p["budgets"]:
            for arm in p["arms"]:
                reference = outcomes[(reference_block, budget, arm["framework"], arm["strategy"])]
                candidate = outcomes[(schedule["block"], budget, arm["framework"], arm["strategy"])]
                max_scalar = max(max_scalar, compare_outcomes(reference, candidate, p["comparison_absolute_tolerance"]))
                cross_block_comparisons += len(reference)
    by_arm = {}
    ratios = []
    ratios_of_medians = []
    for budget in p["budgets"]:
        by_arm[str(budget)] = {}
        for arm in p["arms"]:
            label = f"{arm['framework']}__{arm['strategy']}"
            selected = [r for r in rows if r["budget"] == budget and r["arm"] == label]
            by_arm[str(budget)][label] = {key: {"median": statistics.median(r[key] for r in selected),
                                              "minimum": min(r[key] for r in selected),
                                              "maximum": max(r[key] for r in selected)}
                                        for key in ["firstuse_s", "worker_s", "internal_job_s", "construction_s", "construction_fraction_of_firstuse", "peak_rss_mib", "native_solver_wall_s", "witness_write_s"]}
        cobra_labels = ["cobra__cache", "cobra__union"]
        best_label = min(cobra_labels, key=lambda label: by_arm[str(budget)][label]["firstuse_s"]["median"])
        strata_median = by_arm[str(budget)]["strata__cache"]["firstuse_s"]["median"]
        best_median = by_arm[str(budget)][best_label]["firstuse_s"]["median"]
        ratios_of_medians.append({"budget": budget, "best_cobra_arm_by_median": best_label,
                                  "best_cobra_over_strata_ratio_of_medians": best_median / strata_median,
                                  "strata_reduction_vs_best_cobra_ratio_of_medians": 1 - strata_median / best_median})
        for schedule in p["execution_blocks"][phase]:
            block = schedule["block"]
            matching = [r for r in rows if r["budget"] == budget and r["block"] == block]
            strata = next(r for r in matching if r["arm"] == "strata__cache")
            best = next(r for r in matching if r["arm"] == best_label)
            native = next(r for r in matching if r["framework"] == "native")
            ratios.append({"budget": budget, "block": block, "best_cobra_arm": best["arm"],
                           "comparator_selection": "One fixed COBRA strategy per budget, selected by median across all paired blocks",
                           "best_cobra_over_strata": best["firstuse_s"] / strata["firstuse_s"],
                           "strata_reduction_vs_best_cobra": 1 - strata["firstuse_s"] / best["firstuse_s"],
                           "native_preparation_inclusive_over_strata": native["firstuse_s"] / strata["firstuse_s"],
                           "native_prepared_over_strata": native["worker_s"] / strata["firstuse_s"]})
    parity = {"state": "passed", "campaign": p["campaign"], "phase": phase,
              "policy_sha256": Q.sha(Q.CFG / "pilot_policy.json"), "manifest_sha256": Q.sha(manifest_path),
              "models": len(models), "conditions": 3, "technical_blocks": len(p["execution_blocks"][phase]),
              "trials": expected_trials, "cross_arm_answer_comparisons": cross_arm_comparisons,
              "cross_budget_prefix_comparisons": cross_budget_comparisons,
              "cross_block_answer_comparisons": cross_block_comparisons,
              "maximum_scalar_absolute_difference": max_scalar,
              "source_witness_maximum_errors": {key: max(x[key] for x in source_errors) for key in source_errors[0]},
              "audited_unique_full_flux_vectors": sum(r["executed_solves"] for r in rows),
              "all_requested_states_retained": True, "counts_per_budget": counts_by_budget,
              "raw_results": [{"path": e["output"], "sha256": Q.sha(Q._in_archive(ROOT, e["output"]))} for e in manifest["trials"]]}
    target = Q.OUT / phase
    Q.write_json(target / "parity.json", parity)
    summary = {"state": "passed", "campaign": p["campaign"], "phase": phase, "policy_sha256": parity["policy_sha256"],
               "parity": parity, "budgets": p["budgets"], "technical_blocks": len(p["execution_blocks"][phase]),
               "rows": rows, "by_budget_arm": by_arm, "paired_ratios": ratios,
               "ratios_of_medians": ratios_of_medians,
               "timing_boundaries": {key: p[key] for key in ["timing_boundary", "external_timing", "memory_primary", "budget_scope", "technical_scope"]},
               "artifact_control": p["artifact_control"], "software_source_version": p["software_source_version"],
               "environment": data["environment"], "panel_endpoint_availability_models": json.loads((Q.OUT / "preflight.json").read_text())["endpoint_availability_models"],
               "interpretation_scope": "Descriptive three-block technical workload characterization. Query budget is requested slots including growth, not a claim that every model has30executed objectives. Source singleton supplies and capacity bounds remain unchanged; no validated biological predictions."}
    Q.write_json(target / "summary.json", summary)
    labels = {"strata__cache": "strata_cache", "cobra__cache": "cobra_cache",
              "cobra__union": "cobra_union", "native__artifact_members": "native_files"}
    paper_payload = {"state": "passed", "campaign": p["campaign"], "phase": phase,
                     "summary_path": Q.relative(target / "summary.json"), "summary_sha256": Q.sha(target / "summary.json"),
                     "policy_sha256": parity["policy_sha256"], "technical_blocks": summary["technical_blocks"],
                     "rows": [{"budget": r["budget"], "block": r["block"], "strategy": labels[r["arm"]],
                               "first_use_s": r["firstuse_s"], "worker_s": r["worker_s"],
                               "native_prepared_only_s": r["preparedonly_s"], "construction_s": r["construction_s"],
                               "preparation_s": r["preparation_subprocess_seconds"],
                               "executed_solves": r["executed_solves"], "requested_answers": r["requested_answers"],
                               "unavailable_answers": r["unavailable_answers"], "nonpositive_growth_skips": r["nonpositive_growth_skips"],
                               "memoized_answers": r["memoized_answers"], "zero_optima": r["zero_optima"],
                               "box_capped_optima": r["box_capped_optima"], "peak_rss_mib": r["peak_rss_mib"],
                               "witness_write_s": r["witness_write_s"], "native_solver_wall_s": r["native_solver_wall_s"],
                               "timing_scope": r["timing_scope"]} for r in rows],
                     "paired_ratios": ratios, "ratios_of_medians": ratios_of_medians,
                     "timing_boundaries": summary["timing_boundaries"], "parity": parity,
                     "software_source_version": summary["software_source_version"], "environment": summary["environment"]}
    Q.write_json(target / "paper_payload.json", paper_payload)
    with (target / "timings.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({"state": "passed", "phase": phase, "trials": expected_trials,
                      "audited_unique_full_flux_vectors": parity["audited_unique_full_flux_vectors"],
                      "maximum_scalar_absolute_difference": max_scalar}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=["smoke", "confirm"], required=True)
    analyze(parser.parse_args().phase)
