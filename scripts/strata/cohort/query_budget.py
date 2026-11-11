#!/usr/bin/env python3
"""Registered, distinct-query extension of the original 100-member LP cohort.

Preparation and verification are solver-free. Native execution is explicit and
centrally serialized. Historical scripts, sources and results are read-only.
"""
from __future__ import annotations

import argparse
import contextlib
import copy
from datetime import datetime, timezone
import fcntl
import gzip
import importlib.util
import itertools
import json
import logging
import os
from pathlib import Path
import random
import subprocess
import sys
import time
import traceback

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


HERE = Path(__file__).resolve().parent
CFG = ROOT / "configs/strata/cohort/query_budget"
OUT = ROOT / "results/strata/cohort/query_budget"
DOC = ROOT / "docs/strata/evidence/cohort_query_budget_v1"
C4_POLICY = ROOT / "configs/strata/cohort/confirmation/pilot_policy.json"


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    sys.modules[name] = obj
    spec.loader.exec_module(obj)
    return obj


R = module("query_budget_frozen_c2", ROOT / "scripts/strata/cohort/amortization.py")
previous = sys.modules.get("run_pilot")
sys.modules["run_pilot"] = R
A = module("query_budget_frozen_artifacts", ROOT / "scripts/strata/cohort/native_artifacts.py")
if previous is None:
    del sys.modules["run_pilot"]
else:
    sys.modules["run_pilot"] = previous
MEM = module("query_budget_frozen_memory", ROOT / "scripts/strata/cohort/process_memory.py")
R.CFG, R.OUT = CFG, OUT
sha, write_json, relative = R.sha, R.write_json, R.relative
BUDGETS = [1, 3, 10, 30]
ARMS = [{"framework": "strata", "strategy": "cache"},
        {"framework": "cobra", "strategy": "cache"},
        {"framework": "cobra", "strategy": "union"},
        {"framework": "native", "strategy": "artifact_members"}]
ENDPOINTS = [
    ("acetate", "ac"), ("butyrate", "but"),
    ("propionate", "ppa"), ("L_lactate", "lac_L"),
    ("D_lactate", "lac_D"), ("ethanol", "etoh"),
    ("succinate", "succ"), ("formate", "for"), ("hydrogen", "h2"),
    ("carbon_dioxide", "co2"), ("methane", "ch4"),
    ("isobutyrate", "isobut"), ("pyruvate", "pyr"),
    ("L_alanine", "ala_L"), ("D_alanine", "ala_D"),
    ("glycine", "gly"), ("L_glutamate", "glu_L"),
    ("L_lysine", "lys_L"), ("ornithine", "orn"), ("L_methionine", "met_L"),
    ("L_tryptophan", "trp_L"), ("L_phenylalanine", "phe_L"),
    ("L_tyrosine", "tyr_L"), ("L_leucine", "leu_L"),
    ("L_isoleucine", "ile_L"), ("L_valine", "val_L"),
    ("L_serine", "ser_L"), ("L_threonine", "thr_L"),
    ("L_histidine", "his_L")]
assert len(ENDPOINTS) == 29


def aliases(stem):
    return [f"EX_{stem}(e)", f"EX_{stem}_e", f"EX_{stem}[e]", f"EX_{stem}_e_"]


def select_queries(data):
    """Identity-only selection, with no feasibility, solution or timing lookup."""
    objective = {r["id"]: float(r.get("objective_coefficient", 0))
                 for r in data["reactions"] if r.get("objective_coefficient", 0)}
    assert objective, "Missing declared source growth objective"
    queries = [{"name": "growth", "state": "selected", "coefficients": objective}]
    for name, stem in ENDPOINTS:
        ids = aliases(stem)
        matches = [r for r in data["reactions"] if r["id"] in ids]
        if len(matches) != 1:
            queries.append({"name": name, "state": "unavailable",
                            "reason": "no_unique_prespecified_exchange", "candidate_ids": ids})
            continue
        reaction = matches[0]
        if len(reaction["metabolites"]) != 1 or next(iter(reaction["metabolites"].values())) != -1.0:
            queries.append({"name": name, "state": "unavailable", "candidate_ids": ids,
                            "reason": "unsupported_prespecified_singleton_exchange_orientation"})
            continue
        queries.append({"name": name, "state": "selected", "coefficients": {reaction["id"]: 1.0},
                        "reaction": reaction["id"], "exchange_coefficient": -1.0})
    vectors = [R.digest_object(q["coefficients"]) for q in queries if q["state"] == "selected"]
    assert len(vectors) == len(set(vectors)), "Distinct names cannot hide duplicate objective vectors"
    return queries


def verify(review=False):
    path = CFG / "pilot_policy.json"
    policy = json.loads(path.read_text())
    R.verify_policy(policy)
    assert sha(OUT / "preflight.json") == policy["preflight_sha256"]
    registered = {p for p in policy["script_sha256"] if p.startswith("src/stoika/")}
    actual = {relative(p) for p in (ROOT / "src/stoika").rglob("*.py")}
    assert registered == actual, "Changed production file set"
    if review:
        gate = json.loads((CFG / "review_gate.json").read_text())
        assert gate["state"] == "passed" and gate["policy_sha256"] == sha(path)
    return policy


def prepare():
    """Freeze fresh source qualifications and all choices before native work."""
    assert not (CFG / "pilot_policy.json").exists(), "Preserve frozen campaign"
    old = json.loads(C4_POLICY.read_text())
    assert len(old["models"]) == 100 and old["requested_member_conditions"] == 300
    assert old["novel_member_conditions"] == 298 and not old["exclusions"]
    for item in old["source_files"]:
        assert sha(_in_archive(ROOT, item["path"])) == item["sha256"]
    production_changes = {}
    packaging_changes = {}
    dependencies = {}
    for path, digest in old["script_sha256"].items():
        if path.startswith("src/stoika/"):
            current = sha(_in_archive(ROOT, path)) if (_in_archive(ROOT, path)).exists() else None
            if current != digest:
                production_changes[path] = {"historical_sha256": digest, "current_sha256": current}
        elif path in {"pyproject.toml", "poetry.lock"}:
            current = sha(_in_archive(ROOT, path))
            if current != digest:
                packaging_changes[path] = {"historical_sha256": digest, "current_sha256": current,
                                           "scope": "Packaging metadata/dependency provenance, registered separately from immutable historical numerical producers"}
            dependencies[path] = current
        else:
            assert sha(_in_archive(ROOT, path)) == digest, f"Historical numerical/source dependency changed: {path}"
            dependencies[path] = digest
    for path in (ROOT / "src/stoika").rglob("*.py"):
        name = relative(path)
        if name not in old["script_sha256"]:
            production_changes[name] = {"historical_sha256": None, "current_sha256": sha(path)}
    S = module("query_budget_frozen_scaling", ROOT / "scripts/strata/cohort/scaling.py")
    registry = json.loads((_in_archive(ROOT, old["source_registry"])).read_text())
    entries = {e["model_id"]: e for e in registry["models"]}
    models = []
    raw = {}
    for entry in old["models"]:
        data = json.loads((_in_archive(ROOT, entry["canonical_path"])).read_text())
        assert sha(_in_archive(ROOT, entry["canonical_path"])) == entry["canonical_sha256"]
        raw[entry["model_id"]] = S.raw_source_gate(entries[entry["model_id"]], data)
        selected = select_queries(data)
        for a, b in zip(selected[:3], entry["queries"]):
            assert a["name"] == b["name"] and a["state"] == b["state"]
            if a["state"] == "selected":
                assert a["coefficients"] == b["coefficients"]
        models.append(dict(entry, queries=selected))
    dependencies.update({relative(p): sha(p) for p in (ROOT / "src/stoika").rglob("*.py")})
    for path in [Path(__file__), HERE / "query_budget_analysis.py", HERE / "query_budget_check.py", DOC / "PROTOCOL.md",
                 ROOT / "pyproject.toml", ROOT / "poetry.lock", ROOT / "scripts/strata/cohort/scaling.py"]:
        dependencies[relative(path)] = sha(path)
    source_files = {item["path"]: item["sha256"] for item in old["source_files"]}
    source_files[relative(C4_POLICY)] = sha(C4_POLICY)
    offline = json.loads((OUT / "offline_checks.json").read_text())
    assert offline["state"] == "passed_solver_free" and offline["producer_sha256"] == sha(HERE / "query_budget_check.py")
    source_files[relative(OUT / "offline_checks.json")] = sha(OUT / "offline_checks.json")
    for attempt in sorted(OUT.glob("preflight_attempt_*.json")):
        source_files[relative(attempt)] = sha(attempt)
    names = [e["model_id"] for e in models]
    schedules = {}
    condition_orders = list(itertools.permutations([c["id"] for c in old["conditions"]]))
    random.Random(1012400).shuffle(condition_orders)
    for phase, blocks in [("smoke", 1), ("confirm", 3)]:
        schedules[phase] = []
        for block in range(blocks):
            order = names.copy()
            random.Random(1012500 + block).shuffle(order)
            budgets = BUDGETS.copy()
            random.Random(1012600 + block).shuffle(budgets)
            arms = copy.deepcopy(ARMS[block:] + ARMS[:block])
            schedules[phase].append({"block": block, "model_order": order,
                                     "condition_order": list(condition_orders[block]),
                                     "budgets": budgets, "arms": arms})
    policy = copy.deepcopy(old)
    import tomllib
    current_source_version = tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"]["poetry"]["version"]
    policy.update({"schema_version": 2, "campaign": "cohort_query_budget_v1",
                   "created_utc": datetime.now(timezone.utc).isoformat(),
                   "state": "frozen_before_native_execution", "models": models, "arms": ARMS,
                   "query_budget": 30, "budgets": BUDGETS, "technical_blocks": 3,
                   "execution_blocks": schedules, "smoke_first_members": 4,
                   "historical_policy": relative(C4_POLICY), "historical_policy_sha256": sha(C4_POLICY),
                   "historical_production_changes": production_changes,
                   "historical_packaging_changes": packaging_changes,
                   "software_source_version": current_source_version,
                   "endpoint_panel": [{"slot": i + 2, "name": name, "aliases": aliases(stem)}
                                      for i, (name, stem) in enumerate(ENDPOINTS)],
                   "endpoint_design_note": "Before freezing or native solving, a source-identity inventory found no citrulline exchange in any member; slot21 was prospectively assigned L-methionine instead. Sparse methane/isobutyrate identities and all later unavailable states remain retained. No numerical outcomes or timings informed this design choice.",
                   "budget_scope": "Independent fresh-process jobs per budget; exactly three existing conditions, no future-budget construction or queries. Source endpoint selection is frozen solver-free.",
                   "technical_scope": "Exploratory workload characterization, three paired blocks, 48 full workers; no significance or biological replicate claims. Historical C4 remains a separate five-block campaign.",
                   "order_scope": "Same member and condition order for all arms/budgets in a block; seeded budget order; three arm-position rotations and three distinct condition permutations, partial counterbalancing.",
                   "return_contract": "Status/scalar optimum/full member flux; source matrix, all native bounds, objective and growth floor checked; lossless gzip witnesses charged inside every job.",
                   "witness_storage": "One JSON line per independently audited executed solution, gzip level1; memoized identity answers reference their original witness. No flux vector dropped from the archive.",
                   "timing_boundary": "Internal job: after imports/frozen verification, canonical reads, three-condition source matrices, own construction or native artifact readback, switches, solves, full flux extraction/audit, gzip witness serialization/compression/close, memoization and native cleanup; final metadata JSON write excluded.",
                   "external_timing": "Measured worker subprocess launch-to-exit includes imports, frozen verification and final metadata write. Native prepared use is this measured worker wall; preparation-inclusive native use is a DERIVED sum of one independently measured common package preparation wall plus this budget's measured worker wall, not a contiguous first-use timer.",
                   "memory_primary": "Execution-local /proc VmHWM through native cleanup and witness close, before final metadata serialization; imports and verification included. Native sequential peak=max(preparation,worker), excludes coordinator/OS.",
                   "artifact_control": dict(old["artifact_control"],
                       artifact_preparation="One model-source member MPS package per block (not per budget/condition); full exact input gate, serialization and cleanup charged once for a standalone first-use workload, package reused across the four independent budget jobs.",
                       first_use="Derived external preparation wall plus independent budget worker wall; this is not a contiguous timer and is not pooled with historical C4.",
                       memory="Sequential process peak is maximum of execution-local producer and worker VmHWM."),
                   "stopping_rule": "Stop on source/profile/native failure, unqualified solution, or independent source-witness/scalar parity failure. Retain all scheduled outcomes, unavailable/zero/capped/skipped states and every failed attempt; no selective replacements.",
                   "script_sha256": dependencies,
                   "source_files": [{"path": p, "sha256": h} for p, h in sorted(source_files.items())]})
    # Reproduce all frozen condition maps and matrices with no solver calls.
    R.load_inputs(policy)
    available = {q["name"]: sum(e["queries"][i]["state"] == "selected" for e in models)
                 for i, q in enumerate(models[0]["queries"])}
    preflight = {"state": "passed_solver_free", "models": 100, "conditions": 3,
                 "requested_member_conditions": 300, "distinct_member_conditions": 298,
                 "raw_source_gates": raw, "endpoint_availability_models": available,
                 "requested_budgets": BUDGETS, "solver_calls": 0, "native_models": 0,
                 "packaging_provenance_changes_since_C4": packaging_changes,
                 "script_production_changes_since_C4": production_changes}
    write_json(OUT / "preflight.json", preflight)
    policy["preflight_sha256"] = sha(OUT / "preflight.json")
    write_json(CFG / "pilot_policy.json", policy)
    print(json.dumps({"state": preflight["state"], "policy_sha256": sha(CFG / "pilot_policy.json"),
                      "planned_full_workers": 48, "endpoint_availability_models": available}, indent=2))


@contextlib.contextmanager
def compute_lock(already_held=False):
    if already_held:
        assert os.environ.get("STRATA_QUERY_BUDGET_LOCK_OWNER") == str(os.getppid()), "Only the live locking coordinator can supply --lock-held"
        yield
    else:
        with open("/tmp/strata_pilot_compute.lock", "a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            yield


def prepare_members(destination, limit, already_held):
    policy = verify(True)
    assert not destination.exists(), "Preserve all artifact attempts"
    destination.mkdir(parents=True)
    original_write = R.write_json

    def captured(path, data):
        if Path(path).name == "members_preparation.json":
            data["execution_local_memory_before_final_write"] = MEM.snapshot()
            data["policy_sha256"] = sha(CFG / "pilot_policy.json")
        return original_write(path, data)

    R.write_json = captured
    try:
        with compute_lock(already_held):
            A.prepare_one("members", destination, limit)
    finally:
        R.write_json = original_write


def worker(framework, strategy, phase, block, budget, destination, already_held=False):
    logging.basicConfig(level=logging.ERROR)
    ti = time.perf_counter()
    R.import_numerics(framework)
    imports = time.perf_counter() - ti
    import numpy as np
    import psutil
    policy = verify(True)
    assert {"framework": framework, "strategy": strategy} in ARMS and budget in BUDGETS
    assert not destination.exists(), "Preserve previous worker result"
    policy = copy.deepcopy(policy)
    if phase == "smoke":
        policy["models"] = policy["models"][:policy["smoke_first_members"]]
    for entry in policy["models"]:
        entry["queries"] = entry["queries"][:budget]
    schedule = policy["execution_blocks"][phase][block]
    entries = {e["model_id"]: e for e in policy["models"]}
    order = [n for n in schedule["model_order"] if n in entries]
    witness_path = destination.with_suffix(".witnesses.jsonl.gz")
    assert not witness_path.exists(), "Preserve previous full-witness archive"
    out = {"campaign": policy["campaign"], "state": "running", "phase": phase, "block": block,
           "framework": framework, "strategy": strategy, "requested_queries_per_member_condition": budget,
           "model_order": order, "condition_order": schedule["condition_order"],
           "policy_sha256": sha(CFG / "pilot_policy.json"), "solver_profile": R.PROFILE,
           "imports_seconds": imports, "environment": R.shared.environment(), "records": []}
    with compute_lock(already_held):
        start = time.perf_counter()
        cache, memo = {}, {}
        union_lp = None
        witness_count = 0
        witness_stream = None
        try:
            models, condition_models, matrices, bounds = R.load_inputs(policy)
            out["common_input_and_audit_setup_seconds"] = time.perf_counter() - start
            artifacts = None
            if framework == "native":
                artifact_path = destination.parent / f"artifacts_b{block}" / "members_preparation.json"
                artifacts = json.loads(artifact_path.read_text())
                assert artifacts["state"] == "completed" and artifacts["policy_sha256"] == out["policy_sha256"]
                assert set(artifacts["members"]) == set(models)
                out["artifact_manifest_sha256"] = sha(artifact_path)
                out["artifact_preparation_internal_seconds"] = artifacts["preparation_total_seconds"]
                out["artifact_preparation_peak_rss_bytes"] = artifacts["execution_local_memory_before_final_write"]["VmHWM_bytes"]
            union = None
            if strategy == "union":
                tu = time.perf_counter()
                union = R.union_shared.build_union(models)
                union_path = destination.with_suffix(".union.json")
                write_json(union_path, union["union_model"])
                out["union_coordinates_and_serialization_seconds"] = time.perf_counter() - tu
                union_lp = R.NativeLP(framework, union_path, union["union_model"])
                out["union_build_seconds"] = union_lp.build_seconds
                out["union_construction_seconds"] = union_lp.construction_seconds
                out["union_input_gate"] = union_lp.input_gate
            out["setup_seconds"] = time.perf_counter() - start
            out["rss_after_setup_bytes"] = psutil.Process().memory_info().rss
            witness_stream = gzip.open(witness_path, "wt", encoding="utf-8", compresslevel=1)
            for pass_id, condition in enumerate(schedule["condition_order"]):
                tp = time.perf_counter()
                for name in order:
                    tm = time.perf_counter()
                    entry, data = entries[name], models[name]
                    memo_key = (name, policy["condition_mapping"][name][condition]["final_bound_sha256"])
                    if memo_key in memo:
                        record = copy.deepcopy(memo[memo_key])
                        record.update(condition=condition, pass_id=pass_id, memoized=True,
                                      reused_from_condition=memo[memo_key]["condition"],
                                      build_seconds=0.0, construction_seconds=0.0,
                                      input_gate_seconds=0.0, switch_seconds=0.0, witness_write_seconds=0.0,
                                      switch_gate="not_needed_memoized_exact_problem")
                        for answer in record["answers"]:
                            answer.update(executed=False, memoized=True)
                            for field in ["solver_seconds", "solve_wall_seconds", "checked_answer_seconds", "extraction_and_audit_seconds"]:
                                if field in answer:
                                    answer[field] = 0.0
                        record["model_total_seconds"] = time.perf_counter() - tm
                        out["records"].append(record)
                        continue
                    build = construction = gate = 0.0
                    if union is not None:
                        lp = union_lp
                        member = union["members"][name]
                        mapping = member["reaction_map"]
                        active_bounds = np.zeros((len(lp.ids), 2))
                        for reaction, bound in zip(data["reactions"], bounds[(name, condition)]):
                            active_bounds[lp.rindex[mapping[reaction["id"]]]] = bound
                        growth = member["objective"]
                    else:
                        mapping = {r["id"]: r["id"] for r in data["reactions"]}
                        active_bounds = bounds[(name, condition)]
                        growth = [r.get("objective_coefficient", 0) for r in data["reactions"]]
                        if name not in cache:
                            cache[name] = (A.ArtifactLP(artifacts["members"][name], data, policy)
                                           if artifacts else R.NativeLP(framework, _in_archive(ROOT, entry["canonical_path"]), data))
                            build = cache[name].build_seconds
                            construction = cache[name].construction_seconds
                            gate = cache[name].input_gate_seconds
                        lp = cache[name]
                    ts = time.perf_counter()
                    lp.switch(active_bounds, growth)
                    switch = time.perf_counter() - ts
                    answers = R.c1.evaluate(lp, entry, condition_models[(name, condition)], mapping,
                                            policy, matrices[(name, condition)])
                    tw = time.perf_counter()
                    for answer in answers:
                        if "net_flux_source_reaction_order" in answer:
                            flux = answer.pop("net_flux_source_reaction_order")
                            witness_stream.write(json.dumps({"index": witness_count, "model_id": name,
                                "condition": condition, "query": answer["query"],
                                "net_flux_source_reaction_order": flux}, separators=(",", ":"), allow_nan=False) + "\n")
                            answer["witness_index"] = witness_count
                            witness_count += 1
                    record = {"pass_id": pass_id, "condition": condition, "model_id": name,
                              "build_seconds": build, "construction_seconds": construction,
                              "input_gate_seconds": gate, "switch_seconds": switch,
                              "input_gate": lp.input_gate, "switch_gate": lp.switch_gate,
                              "memoized": False, "answers": answers,
                              "witness_write_seconds": time.perf_counter() - tw,
                              "model_total_seconds": time.perf_counter() - tm}
                    out["records"].append(record)
                    memo[memo_key] = record
                out.setdefault("pass_seconds", []).append(time.perf_counter() - tp)
                out.setdefault("rss_after_pass_bytes", []).append(psutil.Process().memory_info().rss)
            out["state"] = "completed"
        except Exception as exc:
            out.update(state="failed", error=f"{type(exc).__name__}: {exc}", traceback=traceback.format_exc())
        finally:
            tc = time.perf_counter()
            for lp in cache.values():
                with contextlib.suppress(Exception):
                    lp.close()
            if union_lp is not None:
                with contextlib.suppress(Exception):
                    union_lp.close()
            if witness_stream is not None:
                witness_stream.close()
            out["cleanup_and_witness_close_seconds"] = time.perf_counter() - tc
            out["cohort_total_seconds"] = time.perf_counter() - start
            out["execution_local_memory_before_final_write"] = MEM.snapshot()
    out["witness_archive"] = ({"path": relative(witness_path), "sha256": sha(witness_path),
                               "bytes": witness_path.stat().st_size, "unique_flux_vectors": witness_count}
                              if witness_path.exists() else {"state": "not_created_before_failure", "path": relative(witness_path)})
    write_json(destination, out)
    if out["state"] != "completed":
        raise RuntimeError(out["error"])
    validate_states(destination)


def validate_states(path):
    data = json.loads(path.read_text())
    assert data["state"] == "completed"
    for record in data["records"]:
        for answer in record["answers"]:
            if answer["state"] == "accepted_optimal":
                assert answer["status"] == 2 and max(answer["audit"].values()) <= 1e-6
                assert "witness_index" in answer
            elif answer["state"] == "unavailable":
                assert not answer.get("executed")
            elif answer["state"] == "not_run":
                assert not answer.get("executed") and answer["reason"] == "qualified_nonpositive_growth"
            else:
                raise AssertionError(f"Unqualified returned state: {path}: {answer['state']}")


def run(phase):
    policy = verify(True)
    if phase == "confirm":
        gate = json.loads((OUT / "smoke/parity.json").read_text())
        assert gate["state"] == "passed" and gate["policy_sha256"] == sha(CFG / "pilot_policy.json")
    with open("/tmp/strata_cohort_query_budget.lock", "a") as coordinator:
        fcntl.flock(coordinator, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with compute_lock():
            target = OUT / phase
            manifest_path = target / "manifest.json"
            assert not manifest_path.exists(), "Preserve every campaign attempt; no automatic overwrite/resume"
            target.mkdir(parents=True, exist_ok=True)
            manifest = {"state": "running", "phase": phase, "policy_sha256": sha(CFG / "pilot_policy.json"),
                        "trials": [], "artifact_preparations": []}
            write_json(manifest_path, manifest)
            child_environment = dict(os.environ, STRATA_QUERY_BUDGET_LOCK_OWNER=str(os.getpid()))
            try:
                for schedule in policy["execution_blocks"][phase]:
                    block = schedule["block"]
                    artifacts = target / f"artifacts_b{block}"
                    command = [sys.executable, str(Path(__file__)), "prepare-members", "--destination", str(artifacts), "--lock-held"]
                    if phase == "smoke":
                        command.extend(["--limit", str(policy["smoke_first_members"])])
                    log = target / f"artifacts_b{block}.log"
                    before = machine_snapshot()
                    ti = time.perf_counter()
                    with log.open("w") as stream:
                        result = subprocess.run(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, env=child_environment)
                    prep = {"block": block, "exit_code": result.returncode, "log": relative(log),
                            "preparation_subprocess_seconds": time.perf_counter() - ti,
                            "machine_before": before, "machine_after": machine_snapshot()}
                    manifest["artifact_preparations"].append(prep)
                    write_json(manifest_path, manifest)
                    assert result.returncode == 0, f"Artifact preparation failed: {log}"
                    for budget in schedule["budgets"]:
                        for arm in schedule["arms"]:
                            verify(True)
                            stem = f"{arm['framework']}__{arm['strategy']}__q{budget}__b{block}"
                            destination = target / f"{stem}.json"
                            log = target / f"{stem}.log"
                            command = [sys.executable, str(Path(__file__)), "worker", "--phase", phase,
                                       "--framework", arm["framework"], "--strategy", arm["strategy"],
                                       "--block", str(block), "--budget", str(budget),
                                       "--destination", str(destination), "--lock-held"]
                            before = machine_snapshot()
                            ti = time.perf_counter()
                            with log.open("w") as stream:
                                result = subprocess.run(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, env=child_environment)
                            wall = time.perf_counter() - ti
                            native = arm["framework"] == "native"
                            event = dict(arm, block=block, budget=budget, exit_code=result.returncode,
                                         output=relative(destination), log=relative(log), worker_subprocess_seconds=wall,
                                         preparation_subprocess_seconds=prep["preparation_subprocess_seconds"] if native else 0.0,
                                         preparation_inclusive_derived_seconds=wall + (prep["preparation_subprocess_seconds"] if native else 0.0),
                                         machine_before=before, machine_after=machine_snapshot(),
                                         timing_scope="derived preparation plus independent worker" if native else "measured worker subprocess")
                            manifest["trials"].append(event)
                            write_json(manifest_path, manifest)
                            print(json.dumps({k: v for k, v in event.items() if not k.startswith("machine_")}), flush=True)
                            assert result.returncode == 0, f"Worker failed: {log}"
                manifest["state"] = "completed"
                write_json(manifest_path, manifest)
            except BaseException as exc:
                manifest.update(state="interrupted" if isinstance(exc, KeyboardInterrupt) else "failed",
                                error=f"{type(exc).__name__}: {exc}")
                write_json(manifest_path, manifest)
                raise


def machine_snapshot():
    """Record execution context outside timers without excluding observations."""
    import psutil
    return {"utc": datetime.now(timezone.utc).isoformat(), "load_average": list(os.getloadavg()),
            "available_memory_bytes": psutil.virtual_memory().available,
            "system_cpu_times": psutil.cpu_times()._asdict(),
            "scope": "Nonfiltering context outside worker timer; no trial exclusions or retries."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "verify", "run", "worker", "prepare-members", "check-states"])
    parser.add_argument("--phase", choices=["smoke", "confirm"], default="smoke")
    parser.add_argument("--framework", choices=["cobra", "strata", "native"])
    parser.add_argument("--strategy", choices=["cache", "union", "artifact_members"])
    parser.add_argument("--block", type=int, default=0)
    parser.add_argument("--budget", type=int, choices=BUDGETS)
    parser.add_argument("--destination", type=Path)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--lock-held", action="store_true", help="Only the campaign coordinator supplies this after obtaining the shared compute lock")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare()
    elif args.action == "verify":
        verify()
        print(json.dumps({"state": "all_frozen_sources_verified", "policy_sha256": sha(CFG / "pilot_policy.json")}))
    elif args.action == "run":
        run(args.phase)
    elif args.action == "prepare-members":
        prepare_members(args.destination, args.limit, args.lock_held)
    elif args.action == "check-states":
        validate_states(args.destination)
    else:
        worker(args.framework, args.strategy, args.phase, args.block, args.budget, args.destination, args.lock_held)
