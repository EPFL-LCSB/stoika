"""Negative and positive controls for the exact evaluator (``exact_eval``) used by the recheck.

Each control evaluates an existing witness against a rebuilt saved query where the expected verdict
is known in advance, so that a "satisfies" verdict of the recheck cannot come from an evaluator that
accepts everything:

1. a C-arm witness against its own run's in-flight query (its support is one of the cuts): must fail,
   and exactly the cut clause must fail;
2. a D-arm witness whose support has no unseen reaction, against that run's in-flight query: must fail
   on the unseen disjunction only;
3. the same record as in 1, against the base query without cuts: must satisfy (positive control);
4. that record with one counted flux moved by 2^-60: must fail;
5. a primary record against a debris0 query without the declared transfer: must be refused (a fixed
   variable differs), while the transferred point is accepted.

Run from the repository root:  python scripts/census/benchmark/analysis/eval_controls.py [--data-root DIR] [--out-dir DIR]
Writes final/eval_controls.json. No solver call.
"""
from __future__ import annotations

import json
from fractions import Fraction

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.OUT / "final"          # products
EXP = _paths.EXP
_paths.use_records()
HERE.mkdir(parents=True, exist_ok=True)

import sens_family  # noqa: E402
from bench_family import build_spec, load_core  # noqa: E402

import exact_eval as xe  # noqa: E402

PR = EXP / "main" / "runs"
VR = EXP / "sensitivity_debris0" / "main" / "runs"


def jl(p):
    with open(p) as fh:
        return [json.loads(x) for x in fh if x.strip()]


def main():
    _, tfa, _ = load_core(rebuild=False)
    _, tfa_v, _ = sens_family.load_core_variant("debris0", rebuild=False)
    out = {}
    # 1 and 3: primary C36_s0_C, its own first witness
    ev = jl(PR / "C36_s0_C" / "events.jsonl")
    cuts = [sorted(e["members"]) for e in ev if e["event"] == "support"]
    w = jl(PR / "C36_s0_C" / "witnesses.jsonl")[0]
    spec = build_spec(tfa, 36, cuts=cuts)
    r = xe.evaluate(spec, w["point"])
    out["1_cut_blocks_own_support"] = {"expected": "fail on exactly 1 assertion (its cut)", "satisfies": r["satisfies"],
                                       "n_failed": r["n_failed"], "failures": r["failures"],
                                       "passed": (not r["satisfies"]) and r["n_failed"] == 1
                                       and r["failures"][0].startswith('["or", ["not"')}
    base = build_spec(tfa, 36)
    r3 = xe.evaluate(base, w["point"])
    out["3_same_record_base_query"] = {"expected": "satisfies", "satisfies": r3["satisfies"], "passed": r3["satisfies"]}
    # 4: perturbed flux
    p = dict(w["point"])
    j = next(k for k in w["members"] if k != "BIOMASS_Ecoli_core_w_GAM")
    p[j] = str(Fraction(p[j]) + Fraction(1, 2 ** 60))
    r4 = xe.evaluate(base, p)
    out["4_perturbed_flux"] = {"expected": "fail", "reaction": j, "satisfies": r4["satisfies"],
                               "n_failed": r4["n_failed"], "passed": not r4["satisfies"]}
    # 2: primary C36_s0_D, its own first witness (support fully known at the in-flight query)
    ev = jl(PR / "C36_s0_D" / "events.jsonl")
    known = set()
    for e in ev:
        if e["event"] == "union_expansion":
            known |= set(e["members"])
    unseen = sorted(set(tfa.possible) - known)
    wd = jl(PR / "C36_s0_D" / "witnesses.jsonl")[0]
    spec2 = build_spec(tfa, 36, unseen=unseen)
    r2 = xe.evaluate(spec2, wd["point"])
    out["2_no_unseen_reaction"] = {"expected": "fail on exactly 1 assertion (the unseen disjunction)",
                                   "support_has_unseen": bool(set(wd["members"]) & set(unseen)),
                                   "satisfies": r2["satisfies"], "n_failed": r2["n_failed"],
                                   "failures": r2["failures"],
                                   "passed": (not r2["satisfies"]) and r2["n_failed"] == 1}
    # 5: primary record in a debris0 query, untransferred vs transferred
    vbase = build_spec(tfa_v, 36)
    r5a = xe.evaluate(vbase, w["point"])
    x = sens_family.transfer_witness("debris0", w["point"])
    y, reset = sens_family.reset_inactive_directions(x)
    r5b = xe.evaluate(vbase, {k: str(v) for k, v in x.items()})
    r5c = xe.evaluate(vbase, {k: str(v) for k, v in y.items()}) if reset else None
    out["5_transfer_required"] = {"expected": "untransferred refused; transferred (or transferred + declared NU reset) "
                                              "accepted",
                                  "untransferred": {"satisfies": r5a["satisfies"], "failures": r5a["failures"]},
                                  "transferred": r5b["satisfies"], "reset": reset,
                                  "transferred_and_reset": None if r5c is None else r5c["satisfies"],
                                  "passed": (not r5a["satisfies"]) and (r5b["satisfies"] or bool(r5c and r5c["satisfies"]))}
    out["all_passed"] = all(v["passed"] for v in out.values() if isinstance(v, dict))
    with open(HERE / "eval_controls.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: v["passed"] for k, v in out.items() if isinstance(v, dict)}), out["all_passed"])


if __name__ == "__main__":
    main()
