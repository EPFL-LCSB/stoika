#!/usr/bin/env python3
"""Independently replay the registered query-budget experiment without a solver.

This reviewer imports none of the experiment's producers or analysis helpers.
It reconstructs the source matrices and nutrient bounds, reads every full flux
witness, and checks the raw result grid before comparing published summaries.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics
import zlib

import numpy as np
from scipy.io import loadmat
from scipy.sparse import coo_matrix, csc_matrix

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


CFG = ROOT / "configs/strata/cohort/query_budget"
OUT = ROOT / "results/strata/cohort/query_budget"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    def invalid(value):
        raise ValueError(f"Nonfinite JSON number: {value}")
    return json.loads(Path(path).read_text(), parse_constant=invalid)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def near(actual, expected, tolerance=1e-6):
    assert math.isfinite(float(actual)) and math.isfinite(float(expected))
    assert abs(actual - expected) <= tolerance, (actual, expected, tolerance)


def source_problem(entry, policy, registry):
    path = _in_archive(ROOT, entry["canonical_path"])
    assert sha(path) == entry["canonical_sha256"]
    data = read(path)
    reactions = data["reactions"]
    mids = {m["id"]: i for i, m in enumerate(data["metabolites"])}
    rids = [r["id"] for r in reactions]
    assert len(mids) == len(data["metabolites"]) and len(rids) == len(set(rids))
    row, column, coefficients = [], [], []
    for j, reaction in enumerate(reactions):
        for mid, coefficient in reaction["metabolites"].items():
            row.append(mids[mid]); column.append(j); coefficients.append(coefficient)
    matrix = coo_matrix((coefficients, (row, column)), shape=(len(mids), len(reactions))).tocsr()
    growth = np.asarray([r.get("objective_coefficient", 0.0) for r in reactions], dtype=float)
    lower = np.asarray([r["lower_bound"] for r in reactions], dtype=float)
    upper = np.asarray([r["upper_bound"] for r in reactions], dtype=float)
    raw_entry = registry[entry["model_id"]]
    raw_path = _in_archive(ROOT, raw_entry["original_path"])
    assert sha(raw_path) == raw_entry["sha256"]
    assert zlib.crc32(raw_path.read_bytes()) & 0xffffffff == raw_entry["archive_entry"]["crc32"]
    mat = loadmat(raw_path, simplify_cells=True)
    candidates = [v for k, v in mat.items() if not k.startswith("__") and isinstance(v, dict) and "S" in v and "rxns" in v]
    assert len(candidates) == 1
    original = candidates[0]
    assert list(np.asarray(original["rxns"]).reshape(-1).astype(str)) == rids
    assert list(np.asarray(original["mets"]).reshape(-1).astype(str)) == list(mids)
    difference = csc_matrix(original["S"]) - matrix
    difference.eliminate_zeros()
    assert difference.nnz == 0
    for field, expected in [("lb", lower), ("ub", upper), ("c", growth)]:
        assert np.array_equal(np.asarray(original[field]).reshape(-1), expected)
    assert np.all(np.asarray(original["b"]).reshape(-1) == 0)
    if "csense" in original:
        assert set("".join(np.asarray(original["csense"]).reshape(-1).astype(str))) <= {"E"}
    declared = {rid: float(value) for rid, value in zip(rids, growth) if value}
    assert declared == entry["queries"][0]["coefficients"]
    assert entry["queries"][0]["name"] == "growth"
    selected_vectors = [digest(declared)]
    for specification, query in zip(policy["endpoint_panel"], entry["queries"][1:]):
        assert specification["name"] == query["name"]
        matches = [r for r in reactions if r["id"] in specification["aliases"]]
        if len(matches) != 1:
            assert query["state"] == "unavailable" and query["reason"] == "no_unique_prespecified_exchange"
        elif len(matches[0]["metabolites"]) != 1 or next(iter(matches[0]["metabolites"].values())) != -1:
            assert query["state"] == "unavailable" and query["reason"] == "unsupported_prespecified_singleton_exchange_orientation"
        else:
            assert query["state"] == "selected" and query["coefficients"] == {matches[0]["id"]: 1.0}
            selected_vectors.append(digest(query["coefficients"]))
    assert len(entry["queries"]) == 30 and len(selected_vectors) == len(set(selected_vectors))
    conditions = {}
    for condition in policy["conditions"]:
        diet = {}
        for line in (ROOT / "data/media/diets" / condition["source_filename"]).read_text().splitlines():
            if not line.strip():
                continue
            rid, value = line.split()
            assert rid.startswith("EX_") and float(value) <= 0
            if rid in diet:
                assert diet[rid] == float(value)
            diet[rid] = float(value)
        lo = lower.copy()
        for j, reaction in enumerate(reactions):
            if reaction["id"].startswith("EX_"):
                assert len(reaction["metabolites"]) == 1 and next(iter(reaction["metabolites"].values())) == -1
                lo[j] = diet.get(reaction["id"], 0.0)
        if condition["oxygen_lower_bound"] is not None and "EX_o2(e)" in rids:
            lo[rids.index("EX_o2(e)")] = condition["oxygen_lower_bound"]
        assert np.all(lo <= upper)
        bound_digest = digest(np.column_stack([lo, upper]).tolist())
        assert bound_digest == policy["condition_mapping"][entry["model_id"]][condition["id"]]["final_bound_sha256"]
        conditions[condition["id"]] = (lo, upper, bound_digest)
    query_vectors = {q["name"]: np.asarray([q["coefficients"].get(rid, 0.0) for rid in rids])
                     for q in entry["queries"] if q["state"] == "selected"}
    return dict(data=data, matrix=matrix, growth=growth, conditions=conditions, query_vectors=query_vectors)


def review(phase):
    policy_path = CFG / "pilot_policy.json"
    policy = read(policy_path)
    policy_hash = sha(policy_path)
    for path, expected in policy["script_sha256"].items():
        assert sha(_in_archive(ROOT, path)) == expected, path
    for source in policy["source_files"]:
        assert sha(_in_archive(ROOT, source["path"])) == source["sha256"], source["path"]
    assert read(CFG / "review_gate.json")["policy_sha256"] == policy_hash
    registry = {e["model_id"]: e for e in read(_in_archive(ROOT, policy["source_registry"]))["models"]}
    entries = policy["models"][:policy["smoke_first_members"]] if phase == "smoke" else policy["models"]
    entry_map = {e["model_id"]: e for e in entries}
    problems = {e["model_id"]: source_problem(e, policy, registry) for e in entries}
    manifest_path = OUT / phase / "manifest.json"
    manifest = read(manifest_path)
    assert manifest["state"] == "completed" and manifest["policy_sha256"] == policy_hash
    schedules = policy["execution_blocks"][phase]
    expected_sequence = [(s["block"], budget, arm["framework"], arm["strategy"])
                         for s in schedules for budget in s["budgets"] for arm in s["arms"]]
    assert [(e["block"], e["budget"], e["framework"], e["strategy"]) for e in manifest["trials"]] == expected_sequence
    preparation = {e["block"]: e for e in manifest["artifact_preparations"]}
    assert len(preparation) == len(manifest["artifact_preparations"]) == len(schedules)
    prep_hashes = {}
    for block, event in preparation.items():
        assert event["exit_code"] == 0 and event["preparation_subprocess_seconds"] > 0
        path = manifest_path.parent / f"artifacts_b{block}" / "members_preparation.json"
        package = read(path)
        assert package["state"] == "completed" and package["policy_sha256"] == policy_hash
        assert set(package["members"]) == set(entry_map)
        prep_hashes[block] = sha(path)
        for name, artifact in package["members"].items():
            assert sha(_in_archive(ROOT, artifact["mps_path"])) == artifact["mps_sha256"]
            assert sha(_in_archive(ROOT, artifact["sidecar_path"])) == artifact["sidecar_sha256"]
            side = read(_in_archive(ROOT, artifact["sidecar_path"]))
            assert side["source_sha256"] == digest(problems[name]["data"])
            assert side["reaction_ids"] == [r["id"] for r in problems[name]["data"]["reactions"]]
            assert artifact["input_gate"]["solver_profile_readback"] == policy["solver_profile"]
            for field in ["matrix_max_absolute_error", "bound_max_absolute_error", "objective_max_absolute_error"]:
                assert artifact["input_gate"][field] == 0.0
    global_outcomes = {}
    maxima = Counter()
    counts_by_budget = {}
    raw_hashes, rows = [], []
    for event in manifest["trials"]:
        assert event["exit_code"] == 0
        path = _in_archive(ROOT, event["output"])
        data = read(path)
        assert data["state"] == "completed" and data["policy_sha256"] == policy_hash
        assert (data["block"], data["requested_queries_per_member_condition"], data["framework"], data["strategy"]) == (event["block"], event["budget"], event["framework"], event["strategy"])
        assert data["solver_profile"] == policy["solver_profile"]
        schedule = next(s for s in schedules if s["block"] == event["block"])
        names = [name for name in schedule["model_order"] if name in entry_map]
        assert data["model_order"] == names and data["condition_order"] == schedule["condition_order"]
        assert [(r["pass_id"], r["condition"], r["model_id"]) for r in data["records"]] == [(i, condition, name) for i, condition in enumerate(schedule["condition_order"]) for name in names]
        extra = preparation[event["block"]]["preparation_subprocess_seconds"] if event["framework"] == "native" else 0.0
        assert event["preparation_subprocess_seconds"] == extra
        assert event["preparation_inclusive_derived_seconds"] == event["worker_subprocess_seconds"] + extra
        assert math.isfinite(event["worker_subprocess_seconds"]) and event["worker_subprocess_seconds"] >= data["cohort_total_seconds"] > 0
        if event["framework"] == "native":
            assert data["artifact_manifest_sha256"] == prep_hashes[event["block"]]
        references = defaultdict(list)
        counts = Counter({key: 0 for key in ["requested_answers", "accepted_answers", "executed_solves",
                                           "unavailable_answers", "nonpositive_growth_skips", "memoized_answers",
                                           "zero_optima", "box_capped_optima"]})
        prior_bounds = set()
        for record in data["records"]:
            name, condition = record["model_id"], record["condition"]
            problem, entry = problems[name], entry_map[name]
            lower, upper, bound_hash = problem["conditions"][condition]
            identity = (name, bound_hash)
            assert record["memoized"] == (identity in prior_bounds)
            prior_bounds.add(identity)
            if not record["memoized"]:
                assert record["switch_gate"] == "passed_exact_all_columns_and_floor"
                assert record["input_gate"]["solver_profile_readback"] == policy["solver_profile"]
                if event["framework"] == "native":
                    assert record["input_gate"]["state"] == "passed_source_split_lp_artifact_tolerance"
                    for field in ["matrix_max_absolute_error", "bound_max_absolute_error", "objective_max_absolute_error"]:
                        assert record["input_gate"][field] <= policy["artifact_control"]["matrix_roundtrip_absolute_tolerance"]
            assert [a["query"] for a in record["answers"]] == [q["name"] for q in entry["queries"][:event["budget"]]]
            growth = record["answers"][0]
            assert growth["state"] == "accepted_optimal"
            for query, answer in zip(entry["queries"], record["answers"]):
                assert bool(answer.get("memoized")) == record["memoized"]
                counts["requested_answers"] += 1
                key = (name, condition, query["name"])
                identity_fields = (answer["state"], answer.get("status"), answer.get("reason"))
                if key in global_outcomes:
                    previous = global_outcomes[key]
                    assert previous["identity"] == identity_fields
                    if answer.get("objective") is not None:
                        previous["minimum"] = min(previous["minimum"], answer["objective"])
                        previous["maximum"] = max(previous["maximum"], answer["objective"])
                        span = previous["maximum"] - previous["minimum"]
                        assert span <= policy["comparison_absolute_tolerance"], (key, span)
                        maxima["global_scalar_range"] = max(maxima["global_scalar_range"], span)
                else:
                    global_outcomes[key] = {"identity": identity_fields, "minimum": answer.get("objective"), "maximum": answer.get("objective")}
                if query["state"] == "unavailable":
                    assert answer["state"] == "unavailable" and answer["reason"] == query["reason"] and not answer.get("executed")
                    counts["unavailable_answers"] += 1
                elif query["name"] != "growth" and growth["objective"] <= policy["positive_growth_threshold"]:
                    assert answer["state"] == "not_run" and answer["reason"] == "qualified_nonpositive_growth" and not answer.get("executed")
                    counts["nonpositive_growth_skips"] += 1
                else:
                    assert answer["state"] == "accepted_optimal" and answer["status"] == 2
                    assert math.isfinite(answer["objective"])
                    assert answer["returned_flux_count"] == len(problem["data"]["reactions"])
                    assert bool(answer["executed"]) == (not record["memoized"])
                    assert max(answer["audit"].values()) <= policy["audit_absolute_tolerance"]
                    floor = None if query["name"] == "growth" else max(0.0, policy["growth_fraction"] * growth["objective"] - policy["growth_floor_allowance"])
                    assert answer["floor"] == floor
                    references[answer["witness_index"]].append((record, query, answer, floor))
                    counts["accepted_answers"] += 1
                    counts["zero_optima"] += abs(answer["objective"]) <= policy["comparison_absolute_tolerance"]
                    counts["box_capped_optima"] += bool(answer["objective_at_box_ceiling"])
                counts["executed_solves"] += bool(answer.get("executed"))
                counts["memoized_answers"] += record["memoized"]
        archive = data["witness_archive"]
        witness_path = _in_archive(ROOT, archive["path"])
        assert sha(witness_path) == archive["sha256"] and witness_path.stat().st_size == archive["bytes"]
        seen = set()
        with gzip.open(witness_path, "rt") as stream:
            for line in stream:
                witness = json.loads(line)
                index = witness["index"]
                assert index not in seen and index in references
                seen.add(index)
                flux = np.asarray(witness["net_flux_source_reaction_order"], dtype=float)
                assert np.isfinite(flux).all()
                for record, query, answer, floor in references[index]:
                    name, condition = record["model_id"], record["condition"]
                    problem = problems[name]
                    assert witness["model_id"] == name and witness["query"] == query["name"]
                    lower, upper, bounds_hash = problem["conditions"][condition]
                    assert problem["conditions"][witness["condition"]][2] == bounds_hash
                    assert flux.shape == (len(problem["data"]["reactions"]),)
                    objective = problem["query_vectors"][query["name"]]
                    errors = {"row_residual": float(np.max(np.abs(problem["matrix"] @ flux), initial=0.0)),
                              "bound_violation": float(max(0.0, np.max(lower - flux, initial=0.0), np.max(flux - upper, initial=0.0))),
                              "objective_error": abs(float(objective @ flux) - answer["objective"]),
                              "growth_floor_violation": 0.0 if floor is None else max(0.0, floor - float(problem["growth"] @ flux))}
                    assert max(errors.values()) <= policy["audit_absolute_tolerance"], (path, name, condition, query["name"], errors)
                    near(float(problem["growth"] @ flux), answer["biomass_value"], policy["audit_absolute_tolerance"])
                    box = float(np.where(objective >= 0, objective * upper, objective * lower).sum())
                    near(box, answer["objective_box_ceiling"], policy["audit_absolute_tolerance"])
                    assert bool(answer["objective_at_box_ceiling"]) == (abs(box - answer["objective"]) <= policy["cap_absolute_tolerance"])
                    for field, value in errors.items():
                        maxima[field] = max(maxima[field], value)
        assert seen == set(references) == set(range(archive["unique_flux_vectors"]))
        assert len(seen) == counts["executed_solves"]
        assert counts["requested_answers"] == len(entry_map) * len(policy["conditions"]) * event["budget"]
        assert counts["accepted_answers"] + counts["unavailable_answers"] + counts["nonpositive_growth_skips"] == counts["requested_answers"]
        if event["budget"] in counts_by_budget:
            assert counts == counts_by_budget[event["budget"]]
        else:
            counts_by_budget[event["budget"]] = counts
        raw_hashes.append({"path": str(path.relative_to(ROOT)), "sha256": sha(path),
                           "witness_path": archive["path"], "witness_sha256": archive["sha256"]})
        construction = sum(r["construction_seconds"] for r in data["records"]) + data.get("union_construction_seconds", 0.0)
        hwm = data["execution_local_memory_before_final_write"]["VmHWM_bytes"]
        assert hwm >= data["execution_local_memory_before_final_write"]["VmRSS_bytes"] > 0
        if event["framework"] == "native":
            package = read(manifest_path.parent / f"artifacts_b{event['block']}" / "members_preparation.json")
            assert data["artifact_preparation_peak_rss_bytes"] == package["execution_local_memory_before_final_write"]["VmHWM_bytes"]
            hwm = max(hwm, data["artifact_preparation_peak_rss_bytes"])
        rows.append(dict(budget=event["budget"], block=event["block"], arm=f"{event['framework']}__{event['strategy']}",
                         firstuse_s=event["preparation_inclusive_derived_seconds"], worker_s=event["worker_subprocess_seconds"],
                         internal_job_s=data["cohort_total_seconds"], construction_s=construction,
                         construction_fraction_of_firstuse=construction / event["preparation_inclusive_derived_seconds"],
                         peak_rss_mib=hwm / 2**20,
                         native_solver_wall_s=sum(a.get("solve_wall_seconds", 0.0) for r in data["records"] for a in r["answers"]),
                         source_extraction_audit_s=sum(a.get("extraction_and_audit_seconds", 0.0) for r in data["records"] for a in r["answers"]),
                         witness_write_s=sum(r["witness_write_seconds"] for r in data["records"] if not r["memoized"]),
                         counts=dict(counts)))
    published = read(OUT / phase / "summary.json")
    assert published["state"] == "passed" and published["policy_sha256"] == policy_hash
    assert len(published["rows"]) == len(rows)
    parity = read(OUT / phase / "parity.json")
    assert parity["state"] == "passed" and parity["policy_sha256"] == policy_hash
    assert parity["manifest_sha256"] == sha(manifest_path)
    assert parity["raw_results"] == [{"path": r["path"], "sha256": r["sha256"]} for r in raw_hashes]
    assert parity["audited_unique_full_flux_vectors"] == sum(r["counts"]["executed_solves"] for r in rows)
    assert published["parity"] == parity
    for row in rows:
        match = [r for r in published["rows"] if (r["budget"], r["block"], r["arm"]) == (row["budget"], row["block"], row["arm"])]
        assert len(match) == 1
        for field in ["firstuse_s", "worker_s", "internal_job_s", "construction_s", "construction_fraction_of_firstuse",
                      "peak_rss_mib", "native_solver_wall_s", "source_extraction_audit_s", "witness_write_s"]:
            near(match[0][field], row[field], 0)
        for field, value in row["counts"].items():
            assert match[0][field] == value
    ratios = []
    for budget in policy["budgets"]:
        for arm in ["strata__cache", "cobra__cache", "cobra__union", "native__artifact_members"]:
            group = [r for r in rows if r["budget"] == budget and r["arm"] == arm]
            for field in ["firstuse_s", "worker_s", "internal_job_s", "construction_s", "construction_fraction_of_firstuse",
                          "peak_rss_mib", "native_solver_wall_s", "witness_write_s"]:
                values = [r[field] for r in group]
                for statistic, value in [("median", statistics.median(values)), ("minimum", min(values)), ("maximum", max(values))]:
                    near(published["by_budget_arm"][str(budget)][arm][field][statistic], value, 0)
        medians = {arm: statistics.median(r["firstuse_s"] for r in rows if r["budget"] == budget and r["arm"] == arm)
                   for arm in ["strata__cache", "cobra__cache", "cobra__union", "native__artifact_members"]}
        best = min(["cobra__cache", "cobra__union"], key=medians.get)
        actual = medians[best] / medians["strata__cache"]
        given = next(r for r in published["ratios_of_medians"] if r["budget"] == budget)
        assert given["best_cobra_arm_by_median"] == best
        near(given["best_cobra_over_strata_ratio_of_medians"], actual, 1e-12)
        near(given["strata_reduction_vs_best_cobra_ratio_of_medians"], 1 - 1 / actual, 1e-12)
        for block in [s["block"] for s in schedules]:
            comparator = next(r for r in rows if r["budget"] == budget and r["block"] == block and r["arm"] == best)
            strata = next(r for r in rows if r["budget"] == budget and r["block"] == block and r["arm"] == "strata__cache")
            paired = next(r for r in published["paired_ratios"] if r["budget"] == budget and r["block"] == block)
            native = next(r for r in rows if r["budget"] == budget and r["block"] == block and r["arm"] == "native__artifact_members")
            assert paired["best_cobra_arm"] == best
            near(paired["best_cobra_over_strata"], comparator["firstuse_s"] / strata["firstuse_s"], 1e-12)
            near(paired["strata_reduction_vs_best_cobra"], 1 - strata["firstuse_s"] / comparator["firstuse_s"], 1e-12)
            near(paired["native_preparation_inclusive_over_strata"], native["firstuse_s"] / strata["firstuse_s"], 1e-12)
            near(paired["native_prepared_over_strata"], native["worker_s"] / strata["firstuse_s"], 1e-12)
        ratios.append({"budget": budget, "best_cobra_arm_by_median": best, "best_cobra_over_strata_ratio_of_medians": actual,
                       "strata_reduction_vs_best_cobra": 1 - medians["strata__cache"] / medians[best], "median_firstuse_seconds": medians})
    receipt = dict(state="passed", campaign=policy["campaign"], phase=phase,
                   created_utc=datetime.now(timezone.utc).isoformat(), reviewer_sha256=sha(__file__),
                   policy_sha256=policy_hash, manifest_sha256=sha(manifest_path), summary_sha256=sha(OUT / phase / "summary.json"),
                   parity_sha256=sha(OUT / phase / "parity.json"),
                   method="Separate implementation; no producer/analyzer imports. Original MAT/CRC and canonical matrices, literal diet and oxygen bounds, every stored full witness, global scalar ranges across all budgets/blocks/arms, and summary timing/count/median comparisons.",
                   native_solver_calls=0, source_models=len(entry_map), trials=len(rows),
                   unique_source_member_conditions=sum(len({value[2] for value in p["conditions"].values()}) for p in problems.values()),
                   replayed_unique_flux_vectors=sum(r["counts"]["executed_solves"] for r in rows),
                   maximum_errors=dict(maxima), counts_per_budget={str(b): dict(c) for b, c in counts_by_budget.items()},
                   ratios_of_medians=ratios, raw_results=raw_hashes)
    target = OUT / phase / "independent_review.json"
    assert not target.exists(), "Preserve independent audit receipts"
    target.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: receipt[k] for k in ["state", "phase", "source_models", "trials", "replayed_unique_flux_vectors", "maximum_errors"]}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=["smoke", "confirm"], required=True)
    review(parser.parse_args().phase)
