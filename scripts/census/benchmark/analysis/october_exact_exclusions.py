"""Evidence file for the two earlier direct exact exclusions (FRD7, SUCDi) in the frozen (primary) family.

Erratum of 2026-12-04 (``final/ERRATUM_20261204.md``). The October 2026 targeted queries
``core_tfa_C37_FRD7`` and ``core_tfa_C37_SUCDi`` (``results/census/validation_targeted/``)
are the primary family's own unseen-reaction questions at size limit 37. This script recomputes,
from the files, every hash it reports, re-runs the pinned Ethos on the two saved proofs (about 4 s;
no solver is called), checks that the benchmark's own ``bench_family.build_spec`` regenerates the
saved assertions and the saved cvc5 SMT-LIB bytes, and derives the corrected primary-family bounds
from the recorded benchmark runs.

    python scripts/census/benchmark/analysis/october_exact_exclusions.py [--data-root DIR] [--out-dir DIR]

Writes ``final/october_exact_exclusions.json`` (read by ``make_figures.py`` and ``make_figures_debris0.py``).
"""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

bc = _paths.use_records()
import bench_family as bf  # noqa: E402
from census_rational_smt import _cvc5_compile, digest  # noqa: E402
import cvc5  # noqa: E402

REACTIONS = ("FRD7", "SUCDi")
OCT_REL = Path("results/census/validation_targeted")
OCT = _paths.DATA_ROOT / OCT_REL
FROZEN_TFA = _paths.FROZEN / "core_tfa.json.gz"
RUNS = _paths.EXP / "main" / "runs"
OUT = _paths.OUT / "final" / "october_exact_exclusions.json"


def sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def gz(p: Path):
    with gzip.open(p, "rt") as fh:
        return json.load(fh)


def events(p: Path):
    with open(p) as fh:
        for line in fh:
            if line.strip():
                yield json.loads(line)


def fileinfo(rel: str) -> dict:
    p = OCT / rel
    return {"path": str(OCT_REL / rel), "resolved": str(p.resolve()), "bytes": p.stat().st_size, "sha256": sha(p)}


def smt_text(spec: dict) -> str:
    """The cvc5 SMT-LIB text exactly as census_validation_worker.smt writes it (no solving)."""
    tm = cvc5.TermManager()
    x, a, assertions = _cvc5_compile(spec, tm)
    return "\n".join(["(set-logic QF_LRA)", *[f"(declare-const {v} Real)" for v in x.values()],
                      *[f"(declare-const {v} Bool)" for v in a.values()],
                      *["(assert " + str(t) + ")" for t in assertions], "(check-sat)"]) + "\n"


def engine_row(r: dict) -> dict:
    return {k: r.get(k) for k in ("engine", "version", "status", "native_sec", "process_wall_sec",
                                  "hard_process_deadline_sec", "killed_at_deadline", "query_sha256", "settings")}


# ---- the frozen bundle: field comparison and zero-elimination certificate ----------------------
bundle = gz(FROZEN_TFA)
D, U, O = bundle["data"], bundle["untightened_data"], bundle["original_data"]
CONTENT = ("variables", "constraints", "indicators")
cert = bundle["zero_certificate"]
lit0 = sorted(v["name"] for v in O["variables"] if v["lb"] == v["ub"] == 0)
identity_bundle = {
    "bundle": {"path": str(FROZEN_TFA.relative_to(_paths.DATA_ROOT)), "resolved": str(FROZEN_TFA.resolve()),
               "sha256": sha(FROZEN_TFA)},
    "data_equals_original_data": {k: D[k] == O[k] for k in CONTENT},
    "data_equals_original_data_strict_json": {k: json.dumps(D[k], sort_keys=True) == json.dumps(O[k], sort_keys=True)
                                              for k in CONTENT},
    "sizes_variables_rows_indicators": [len(O[k]) for k in CONTENT],
    "content_digest_without_label": {k: digest({kk: vv for kk, vv in X.items() if kk != "sha256"})
                                     for k, X in (("data", D), ("original_data", O))},
    "zero_certificate": {"n_initial_zeros": len(cert["initial_zeros"]), "n_steps": len(cert["steps"]),
                         "initial_zeros_are_literal_zero_bounds_of_original_data": cert["initial_zeros"] == lit0,
                         "base_sha256": cert["base_sha256"], "digest_untightened_data_now": digest(U)},
}

# ---- the primary family as the benchmark builds it ---------------------------------------------
fba_fam, tfa_fam, _info = bf.load_core(rebuild=False)
ethos = OCT / "proof_tools" / "ethos"
certs, recheck = {}, {}
for j in REACTIONS:
    key = f"core_tfa_C37_{j}"
    q = gz(OCT / "queries" / f"{key}.json.gz")
    spec, first, second, pc = q["spec"], q["first"], q["second"], q["proof_check"]
    spec_digest = digest({k: v for k, v in spec.items() if k != "sha256"})
    bench = bf.build_spec(tfa_fam, 37, unseen=[j])
    smt_saved = OCT / second["smt_file"]
    rebuilt = smt_text(bench)
    # Ethos re-check of the saved proof, exactly as census_rational_smt.check_proof runs it
    t0 = time.perf_counter()
    run = subprocess.run([str(ethos), "--require-proof-of-false", second["proof_file"]], cwd=OCT,
                         text=True, capture_output=True, timeout=120)
    wall = time.perf_counter() - t0
    out = run.stdout + run.stderr
    ok = run.returncode == 0 and run.stdout.strip().endswith("correct") and "incomplete" not in out
    recheck[j] = {"command": f"proof_tools/ethos --require-proof-of-false {second['proof_file']}", "cwd": str(OCT_REL),
                  "returncode": run.returncode, "output_tail": out.strip()[-200:], "wall_sec": round(wall, 3),
                  "correct": ok, "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    certs[j] = {
        "question": f"is there a TFA (delta = 0) solution of the frozen family with at most 37 active counted "
                    f"reactions in which {j} is active?",
        "answer": "no (certified: z3 and cvc5 UNSAT on the same query, Ethos-checked cvc5 CPC proof)",
        "query_record": fileinfo(f"queries/{key}.json.gz"),
        "query_spec_sha256": spec["sha256"],
        "query_spec_sha256_recomputed": spec_digest,
        "query_spec_sha256_matches": spec_digest == spec["sha256"] == first["query_sha256"] == second["query_sha256"],
        "query": {"ceiling": spec["query"]["ceiling"], "unseen": spec["query"]["unseen"],
                  "epsilon": spec["query"]["epsilon"], "n_counted": len(spec["query"]["counted"]),
                  "n_assertions": len(spec["assertions"]), "n_fixed": len(spec["fixed"])},
        "solvers": {"first": engine_row(first), "second": engine_row(second)},
        "qualified_negative_recorded": q["qualified_negative"],
        "smt_cvc5": fileinfo(second["smt_file"]),
        "smt_cvc5_sha256_matches_record": sha(smt_saved) == second["smt_sha256"],
        "smt_z3": fileinfo(first["smt_file"]),
        "smt_z3_sha256_matches_record": sha(OCT / first["smt_file"]) == first["smt_sha256"],
        "proof": fileinfo(second["proof_file"]),
        "proof_sha256_matches_record": sha(OCT / second["proof_file"]) == pc["proof_sha256"],
        "ethos_log": fileinfo(pc["log_file"]),
        "ethos_recorded": {k: pc.get(k) for k in ("status", "returncode", "wall_sec", "qualified")},
        "identity_with_benchmark_primary_family": {
            "build_spec_call": f"bench_family.build_spec(primary TFA family, 37, unseen=['{j}'])",
            "benchmark_family_sha256": tfa_fam.family_sha256,
            "build_spec_sha256_benchmark_convention": bench["sha256"],
            "assertions_identical": bench["assertions"] == spec["assertions"],
            "n_assertions": len(bench["assertions"]),
            "fixed_identical": bench["fixed"] == spec["fixed"], "n_fixed": len(bench["fixed"]),
            "epsilon_ceiling_unseen_counted_identical": all(bench["query"][k] == spec["query"][k]
                                                            for k in ("epsilon", "ceiling", "unseen", "counted")),
            "variable_and_boolean_order_identical": bench["real_names"] == spec["real_names"]
            and bench["active_names"] == spec["active_names"],
            "cvc5_smt_rebuilt_sha256": hashlib.sha256(rebuilt.encode()).hexdigest(),
            "cvc5_smt_rebuilt_byte_identical_to_saved": rebuilt == smt_saved.read_text(),
            "cvc5_python_version": cvc5.__version__,
        },
    }

# FUM and PFK: the other two October questions, unresolved
others = {}
for j in ("FUM", "PFK"):
    q = gz(OCT / "queries" / f"core_tfa_C37_{j}.json.gz")
    others[j] = {"query_record": fileinfo(f"queries/core_tfa_C37_{j}.json.gz"), "query_spec_sha256": q["spec"]["sha256"],
                 "first": engine_row(q["first"]), "second": engine_row(q["second"] or {}),
                 "qualified_negative_recorded": q["qualified_negative"], "status": "unresolved by these queries"}

# ---- corrected primary bounds, from the recorded benchmark runs ----------------------------------
ID = json.load(open(_paths.EXP / "analysis" / "identity_comparisons.json"))
EX = set(REACTIONS)
bounds, inputs = {}, {}
for C in (36, 37, 39):
    fu = set(ID["fba"]["fba_union_by_C"][str(C)])
    t = ID["tfa"][str(C)]
    inner = set(t["post_hoc_pooled"]["inner_union"])
    arm_inner = {k: set(t[k]) for k in ("inner_B", "inner_C", "inner_D_seed0", "inner_D_seed1") if t.get(k)}
    old = t["post_hoc_pooled"]["tfa_support_count_bounds"]
    excl = EX if C <= 37 else set()
    assert excl <= fu and not (excl & inner) and not any(excl & s for s in arm_inner.values())
    row = {"excluded": sorted(excl), "fba_union": len(fu), "confirmed_W": len(inner),
           "valid_outer_set_reported": len(fu), "valid_outer_set_corrected": len(fu - excl),
           "unresolved_reported": len(fu - inner), "unresolved_corrected": len(fu - excl - inner),
           "unresolved_corrected_list": sorted(fu - excl - inner)}
    if C <= 37:
        p = RUNS / f"C{C}_s0_A" / "events.jsonl"
        inputs[str(p.relative_to(_paths.DATA_ROOT))] = sha(p)
        sups = [frozenset(e["members"]) for e in events(p) if e["event"] == "support"]
        hit = [s for s in sups if s & excl]
        assert old["upper"] == len(sups) == len(set(sups))
        row.update(tfa_support_lower_W=old["lower_W"], tfa_support_upper_reported=old["upper"],
                   fba_supports_containing_excluded=len(hit), sizes_of_those_supports=sorted({len(s) for s in hit}),
                   tfa_support_upper_corrected=old["upper"] - len(hit))
    else:
        row.update(tfa_support_lower_W=t["post_hoc_pooled"]["n_distinct_W_supports"], tfa_support_upper_corrected=None,
                   note="size limit 39 > 37: the certificates do not apply; row unchanged")
    bounds[str(C)] = row
# B's single-engine z3 negatives that contain FRD7 or SUCDi
bneg = {}
for C in (36, 37):
    p = RUNS / f"C{C}_s0_B" / "events.jsonl"
    inputs[str(p.relative_to(_paths.DATA_ROOT))] = sha(p)
    neg = [e for e in events(p) if e["event"] == "filter" and e.get("result") == "z3_unsat_single_engine"]
    bneg[str(C)] = {"z3_only_negatives": len(neg),
                    "containing_FRD7_or_SUCDi": sum(bool(EX & set(e.get("members", e.get("support_id", "").split("+"))))
                                                    for e in neg)}
# every frozen-family TFA W witness record avoids both reactions
wit = {"records": 0, "containing_FRD7_or_SUCDi": 0}
for d in sorted(RUNS.iterdir()):
    p = d / "witnesses.jsonl"
    if d.name[-1] in "BCD" and p.exists():
        for w in events(p):
            if "fba" not in str(w.get("role", "")).lower():
                wit["records"] += 1
                wit["containing_FRD7_or_SUCDi"] += bool(EX & set(w.get("members", [])))

res = {
    "_about": "Earlier direct exact exclusions (October 2026) on the frozen (primary) family of the FBA/TFA benchmark, "
              "with the identity evidence and the corrected primary-family bounds. Erratum: final/ERRATUM_20261204.md. "
              "Every hash below was recomputed from the files by the generating script.",
    "generated_by": {"script": str(Path(__file__).resolve().relative_to(_paths.CODE_ROOT)), "sha256": sha(Path(__file__)),
                     "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())},
    "scope": {
        "family": "frozen (primary) family, bundle case core_glucose_floor_1e-06_tfa, both floating-point residues retained",
        "family_sha256": tfa_fam.family_sha256,
        "size_limits_covered": [36, 37],
        "size_limit_argument": "certified at size limit 37; a solution with at most 36 active counted reactions also has "
                               "at most 37, so the exclusion holds at 36 as well",
        "not_covered": ["size limit 39", "the debris-free sensitivity family core_glucose_floor_1e-06_debris0 "
                        "(different exact problem; its own size-limit-36 exclusion rests on a different certificate, "
                        "final/final_checks.json reaction_exclusion_debris0_C36)",
                        "the task without a size limit", "FUM and PFK (unresolved by these queries)"],
        "not_benchmark_runs": "the queries ran in validation_targeted_20261005 (45 s limits), outside the timed benchmark "
                              "runs; they add no timing or completion endpoint",
        "attribution": "neither exclusion is attributed to the floating-point residues or to their removal",
    },
    "excluded_by_size_limit": {"36": list(REACTIONS), "37": list(REACTIONS), "39": []},
    "evidence_level": "Q (z3 UNSAT + cvc5 UNSAT on identical query bytes; cvc5 CPC proof accepted by the pinned Ethos)",
    "certificates": certs,
    "ethos_pinned": {"path": str(OCT_REL / "proof_tools" / "ethos"), "sha256": sha(ethos),
                     "benchmark_proof_tools_copy_sha256": sha(_paths.EXP / "proof_tools" / "ethos")},
    "ethos_recheck": recheck,
    "identity_frozen_bundle": identity_bundle,
    "other_october_questions": others,
    "corrected_primary_bounds": bounds,
    "b_single_engine_negatives": bneg,
    "frozen_tfa_W_witness_records": wit,
    "inputs_sha256": {**inputs, str((_paths.EXP / "analysis" / "identity_comparisons.json").relative_to(_paths.DATA_ROOT)):
                      sha(_paths.EXP / "analysis" / "identity_comparisons.json"),
                      str((OCT / "protocol.json").relative_to(_paths.DATA_ROOT)): sha(OCT / "protocol.json")},
}
all_ok = all(c["query_spec_sha256_matches"] and c["smt_cvc5_sha256_matches_record"] and c["proof_sha256_matches_record"]
             and c["identity_with_benchmark_primary_family"]["assertions_identical"]
             and c["identity_with_benchmark_primary_family"]["cvc5_smt_rebuilt_byte_identical_to_saved"]
             and c["qualified_negative_recorded"] and recheck[j]["correct"] for j, c in certs.items())
all_ok &= all(identity_bundle["data_equals_original_data"].values()) and identity_bundle["zero_certificate"]["n_steps"] == 0
res["all_checks_pass"] = bool(all_ok)
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(res, indent=1) + "\n")
print(OUT, "all_checks_pass =", all_ok)
print(json.dumps({C: {k: r[k] for k in ("valid_outer_set_corrected", "unresolved_corrected", "tfa_support_upper_corrected")}
                  for C, r in bounds.items()}), json.dumps({j: r["wall_sec"] for j, r in recheck.items()}))
sys.exit(0 if all_ok else 1)
