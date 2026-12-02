#!/usr/bin/env python
"""Freeze the final targeted diagnostic batch (debris0) BEFORE execution: write MANIFEST.json.

Resolves the six seed-0 positions named in REPORT_debris0.md section 11 to canonical support identities
(sorted counted reactions, '+'-joined, and the sha256 of that string), checks them against the certified
FBA enumeration (primary C36_s0_A, level Q) and the primary seed-0 B order, determines skips from existing
validated evidence, and records the query fingerprint of each existential fixed-support query on the
frozen debris0 family. Also checks that the query builder reproduces arm B's recorded query fingerprints.

Usage (from the repository root): python <batch>/code/fd_prepare.py
"""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys

CODE = Path(__file__).resolve().parent
OUT = CODE.parent
REPO = CODE.parents[4]
SENS = REPO / "scripts" / "census" / "benchmark" / "fba_tfa_sensitivity"
sys.path.insert(0, str(SENS))
import sens_family as sf  # noqa: E402
import bench_common as bc  # noqa: E402
from bench_engine import ensure_proof_tools  # noqa: E402
from bench_family import build_spec  # noqa: E402

EXP = bc.EXPERIMENT
POSITIONS = [399, 407, 298, 394, 454, 455]          # run order: the two size-34 supports first
TARGETS = ("AKGDH", "FRD7", "SUCDi", "SUCOAS")
CEILING, SEED, THREADS = 36, 0, 1
TFA_SHA = "31b944077304c3e8cc09349c4f74b5a97c8b60db4c8fa73c6322d5cb809c8fc4"
FBA_SHA = "ad6d7e9e6418ed916fe3a6c6d89e45393e60ca7dcb226b49a513239b270d8c13"
SRC = {
    "debris0_C36_s0_B": EXP / "sensitivity_debris0/main/runs/C36_s0_B/events.jsonl",
    "primary_C36_s0_B": EXP / "main/runs/C36_s0_B/events.jsonl",
    "primary_C36_s0_A": EXP / "main/runs/C36_s0_A/events.jsonl",
    "identity_debris0": EXP / "sensitivity_debris0/analysis/identity_debris0.json",
    "witness_markers_debris0": EXP / "sensitivity_debris0/analysis/witness_markers_debris0.json",
    "report_debris0": EXP / "sensitivity_debris0/report/REPORT_debris0.md",
    "manifest_debris0": EXP / "sensitivity_debris0/manifest_debris0.json",
}
FBA_ROLES = {"enumerate_fba", "B_enumerate_fba"}


def rel(p: Path) -> str:
    return str(Path(p).resolve().relative_to(REPO))


def b_order(path: Path) -> dict:
    return {e["index"]: e for e in bc.read_jsonl(path) if e["event"] == "support" and e["stage"] == "B_enumerate_fba"}


def tfa_witness_records():
    """Every TFA (δ = 0) witness record of both campaigns (FBA-stage and FBA-arm records excluded)."""
    out = []
    for camp, root in (("primary", EXP / "main/runs"), ("debris0", EXP / "sensitivity_debris0/main/runs")):
        for f in sorted(root.glob("*/witnesses.jsonl")):
            arm = f.parent.name.split("_")[-1]
            if arm in {"A", "E"}:
                continue
            for w in bc.read_jsonl(f):
                if w.get("role") not in FBA_ROLES:
                    out.append((camp, f.parent.name, w.get("role"), w.get("support_id")))
    return out


def filter_records():
    out = []
    for camp, root in (("primary", EXP / "main/runs"), ("debris0", EXP / "sensitivity_debris0/main/runs")):
        for f in sorted(root.glob("*_B/events.jsonl")):
            for e in bc.read_jsonl(f):
                if e["event"] in {"filter", "filter_qualification"} and e.get("support_id"):
                    out.append((camp, f.parent.name, e["event"], e["support_id"], e.get("result") or e.get("label")))
    return out


def main() -> int:
    if (OUT / "MANIFEST.json").exists():
        raise SystemExit("MANIFEST.json exists: the batch is frozen")
    d0, pb = b_order(SRC["debris0_C36_s0_B"]), b_order(SRC["primary_C36_s0_B"])
    a_ev = bc.read_jsonl(SRC["primary_C36_s0_A"])
    a_set = {e["support_id"]: e for e in a_ev if e["event"] == "support"}
    a_certified = any(e["event"] == "enumeration_complete" for e in a_ev) and any(
        e["event"] == "qualification" and e.get("label") == "qualified_negative" for e in a_ev)
    assert a_certified and len(a_set) == 508, "primary A C = 36 is not the certified 508-support enumeration"
    sizes = sorted(len(e["members"]) for e in a_set.values())
    size34 = sorted(s for s, e in a_set.items() if len(e["members"]) == 34)
    containing = {r: sorted(s for s, e in a_set.items() if r in e["members"]) for r in TARGETS}

    # Existing validated evidence.
    ident = bc.load(SRC["identity_debris0"])["by_C"]["36"]
    confirmed_debris0_c36 = set(ident["debris0_pooled"]["inner_union"])
    combined_unconfirmed = set(ident["combined_pooled"]["fba_union_not_confirmed"])
    markers = bc.load(SRC["witness_markers_debris0"])
    tfa_w = tfa_witness_records()
    filt = filter_records()
    # The per-support search below must see exactly the W records the debris0 analysis counted.
    n_d0 = sum(1 for c, *_ in tfa_w if c == "debris0")
    n_d0_distinct = len({s for c, _r, _o, s in tfa_w if c == "debris0"})
    assert (n_d0, n_d0_distinct) == (markers["debris0"]["ALL_RECORDS"]["n_records"],
                                     markers["debris0"]["DISTINCT_SUPPORTS"]["n"]), (n_d0, n_d0_distinct)

    fba, tfa, info = sf.load_core_variant("debris0", rebuild=False, check_declared=True)
    assert (fba.family_sha256, tfa.family_sha256) == (FBA_SHA, TFA_SHA), "family fingerprints differ"

    # The query builder is arm B's: reproduce its recorded fixed-pattern fingerprints (first 3 supports).
    repro = []
    for e in [e for e in bc.read_jsonl(SRC["debris0_C36_s0_B"]) if e["event"] == "filter_query"][:3]:
        members = next(v["members"] for v in d0.values() if v["support_id"] == e["support_id"])
        got = build_spec(tfa, CEILING, pattern=sorted(members))["sha256"]
        repro.append({"support_sha256": bc.sha256_bytes(e["support_id"].encode()), "recorded": e["query_sha256"],
                      "rebuilt": got, "match": got == e["query_sha256"]})
    assert all(r["match"] for r in repro), "query builder does not reproduce arm B's fingerprints"

    supports = []
    for pos in POSITIONS:
        e = d0[pos]
        sid, members = e["support_id"], sorted(e["members"])
        assert bc.support_id(members) == sid and pb[pos]["support_id"] == sid and sid in a_set
        sha = bc.sha256_bytes(sid.encode())
        targets = [r for r in TARGETS if r in members]
        is34 = len(members) == 34
        selected = (["size-34 certified FBA support (H7, size 34)"] if is34 else []) + \
            [f"one of the 2 certified FBA supports at C = 36 containing {r}" for r in targets]
        spec = build_spec(tfa, CEILING, pattern=members)
        w_exact = sorted({(c, run, role) for c, run, role, s in tfa_w if s == sid})
        f_exact = sorted({(c, run, ev, res) for c, run, ev, s, res in filt if s == sid})
        open_targets = [r for r in targets if r not in confirmed_debris0_c36 or r in combined_unconfirmed]
        skip = None
        if w_exact:
            skip = "a validated TFA W witness for this exact support exists: " + json.dumps(w_exact)
        elif not is34 and targets and not open_targets:
            skip = "every target reaction is already confirmed (W) under debris0 at C = 36"
        supports.append({
            "run_id": f"P{pos}_{sha[:12]}", "position_seed0": pos, "position_seed0_base": 1,
            "support_id": sid, "support_sha256": sha, "support_sha256_of": "utf-8 of the '+'-joined sorted counted reactions",
            "members": members, "size": len(members), "size_34": is34, "target_reactions": targets,
            "selected_for": selected, "query_sha256": spec["sha256"], "query_assertions": len(spec["assertions"]),
            "query_exact_pattern_len": len(spec["query"]["exact_pattern"]),
            "existing_evidence": {
                "tfa_W_witness_for_this_support": w_exact,
                "filter_records_for_this_support": f_exact,
                "debris0_W_records_searched": n_d0, "debris0_W_distinct_supports_searched": n_d0_distinct,
                "all_tfa_W_records_searched_both_families": len(tfa_w),
                "targets_confirmed_W_debris0_C36": [r for r in targets if r in confirmed_debris0_c36],
                "targets_unconfirmed_combined_pool_C36": [r for r in targets if r in combined_unconfirmed]},
            "skip_at_freeze": skip})
    assert size34 == sorted(s["support_id"] for s in supports if s["size_34"])
    for r in TARGETS:
        assert len(containing[r]) == 2 and set(containing[r]) <= {s["support_id"] for s in supports}

    git = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True, check=True)
    dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--", "scripts"],
                           capture_output=True, text=True, check=True).stdout.strip()
    reused = sorted((REPO / "scripts/census/benchmark/fba_tfa").glob("*.py")) + sorted(SENS.glob("*.py")) + \
        [REPO / "scripts/census" / n for n in ("census_validation_worker.py", "census_rational_smt.py",
                                               "census_boolean_cardinality.py", "census_mixed_exact.py",
                                               "census_rational_smt_reduced.py")]
    deps = sorted(p.name for p in bc.EXACT_DEPS.glob("*.dist-info"))
    m = {
        "experiment": bc.EXPERIMENT_TAG, "batch": "final_diagnostic_debris0",
        "status": "frozen before execution (owner instruction 2026-11-27: one final targeted diagnostic batch)",
        "label": "post hoc, separately declared check outside both campaigns; never a primary or campaign result",
        "family": {"name": "core_debris0", "label": sf.VARIANTS["debris0"]["label"],
                   "tfa_family_sha256": tfa.family_sha256, "fba_family_sha256": fba.family_sha256,
                   "declaration": rel(SRC["manifest_debris0"]),
                   "declaration_sha256": bc.sha256_file(SRC["manifest_debris0"]),
                   "frozen_bundles_sha256": {a: bc.sha256_file(bc.FROZEN / f"core_{a}.json.gz") for a in ("fba", "tfa")},
                   "change_set": "H2Ot ΔG′° and ΔG′ (−2^−49) and ACALDt ΔG′° (−9/2^48) set to exact 0, jointly; "
                                 "the primary family is not used here"},
        "query": {"kind": "existential fixed-support TFA (δ = 0) query of arm B (bench_arms.arm_filter step 2)",
                  "builder": "bench_family.build_spec(debris0 tfa, C, pattern=S) via bench_arms._spec",
                  "ceiling": CEILING, "seed": SEED, "threads": THREADS,
                  "fixed": "every counted indicator fixed to the pattern of S (a_j for j in S, not a_j for j in J\\S)",
                  "free": "flux magnitudes, admissible directions, concentrations, thermodynamic variables and "
                          "uncounted reactions, under the original constraints",
                  "not_run": "B step 1 (extension of B's own FBA witness with every FBA flux fixed)",
                  "solver": "archived exact z3 worker (census_validation_worker, threads=1, random_seed=0)",
                  "sat": "bench_validate.validate_point(pattern=S, nesting=FBA) -> W",
                  "unsat": "bench_engine.qualify (z3 leg reused; cvc5 + CPC proof + Ethos) -> Q only if "
                           "negative_qualified, else U",
                  "builder_reproduces_arm_B_fingerprints": repro},
        "budgets": {"per_support_s": 1800.0, "batch_s": 10800.0, "memory_gib": 8,
                    "scope": "end to end, incl. construction, solving, witness validation, proof production, export "
                             "and independent checking; enforced on each support's process group (primary "
                             "driver.execute); support budget = min(1800, batch budget left); a support is not "
                             "started with < 60 s of batch budget left",
                    "retries": 0, "extra_seeds_variants_sweeps": "none"},
        "skip_rules": {"at_freeze": "skip a support with a validated TFA W witness for that exact support (either "
                                    "family), or, for a reaction-selected support, when every target reaction is "
                                    "already W-confirmed under debris0 at C = 36",
                       "dynamic": "a support selected only for target reactions is skipped at its turn when every "
                                  "target reaction already has a W witness from an earlier support of this batch; "
                                  "size-34 supports are never skipped this way; a skipped test is never replaced"},
        "selection_checks": {"certified_fba_enumeration": rel(SRC["primary_C36_s0_A"]),
                             "certified_fba_supports_C36": len(a_set),
                             "certified_fba_size_counts": {str(k): sizes.count(k) for k in sorted(set(sizes))},
                             "size_34_supports_all_selected": True,
                             "certified_supports_containing": {r: [bc.sha256_bytes(s.encode()) for s in v]
                                                               for r, v in containing.items()},
                             "positions_identical_in_primary_seed0_B": True,
                             "order_source": rel(SRC["debris0_C36_s0_B"])},
        "supports": supports,
        "n_supports": len(supports), "n_skipped_at_freeze": sum(1 for s in supports if s["skip_at_freeze"]),
        "evidence_sources_sha256": {k: bc.sha256_file(v) for k, v in SRC.items()},
        "code": {"base_commit": git.stdout.strip(), "scripts_tree_clean": dirty == "",
                 "diagnostic_code_sha256": {str(p.relative_to(OUT)): bc.sha256_file(p)
                                            for p in sorted(CODE.glob("*")) if p.suffix in {".py", ".sh"}},
                 "reused_code_sha256": {rel(p): bc.sha256_file(p) for p in reused},
                 "exact_deps": deps, "proof_tools": ensure_proof_tools()},
        "interpretation_rules": [
            "W on a size-34 support gives the upper bound 34 for the minimum TFA (δ = 0) support size in the "
            "debris0 family; 34 is called the minimum only with an independently established lower bound for "
            "the same family (candidate: the certified FBA enumeration, no FBA support below 34, plus the "
            "structural nesting check of debris0; to be stated in the report)",
            "Q-negative excludes that support only; no reaction-level exclusion and no infeasibility of the size-34 "
            "family without exhaustive coverage or a global proof",
            "debris0 results are never compared with primary-family UNSAT as a solver contradiction: the models differ",
            "a timeout is 'unresolved'; a single-engine z3 UNSAT without a checked proof is 'U'"],
    }
    m["manifest_digest"] = bc.sha256_bytes(json.dumps(m, sort_keys=True, default=str).encode())
    bc.save(OUT / "MANIFEST.json", m)
    for s in supports:
        print(s["run_id"], s["size"], ",".join(s["target_reactions"]) or "-", s["query_sha256"][:16],
              "SKIP" if s["skip_at_freeze"] else "run")
    print("manifest_digest", m["manifest_digest"], "repro", [r["match"] for r in repro])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
