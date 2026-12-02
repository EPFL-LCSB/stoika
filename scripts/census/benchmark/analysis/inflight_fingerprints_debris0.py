"""Standalone fingerprints of the C and D discovery queries in flight when the debris0 runs stopped.

Same method as the primary ``../../analysis/inflight_fingerprints.py``, on the variant family: the
family is rebuilt with ``sens_family.load_core_variant("debris0", rebuild=False)`` (change-set, nesting
and declared-fingerprint checks included), ``build_spec(family, C)`` must reproduce the base sha256
recorded by each run, and the in-flight question is rebuilt as a standalone query: base + C + the
exact-pattern cuts so far (C), or base + C + "some unseen counted reaction is active" (D). Reads
campaign outputs only; writes inflight_queries_debris0.json next to this script.

Run from the repository root:
  python scripts/census/benchmark/analysis/inflight_fingerprints_debris0.py [--data-root DIR] [--out-dir DIR]
"""
from __future__ import annotations

import json

import _paths  # noqa: E402  (--data-root, --out-dir: see _paths.py)

HERE = _paths.OUT / "sensitivity_debris0" / "analysis"   # products
_paths.use_records()

import sens_family  # noqa: E402  (also puts scripts/census/benchmark/fba_tfa on the path)
from bench_family import build_spec  # noqa: E402

RUNS = _paths.EXP / "sensitivity_debris0" / "main" / "runs"
TARGETS = ["C36_s0_C", "C37_s0_C", "C39_s0_C", "C36_s0_D", "C36_s1_D", "C37_s0_D", "C39_s0_D"]


def events(rid):
    with open(RUNS / rid / "events.jsonl") as fh:
        return [json.loads(x) for x in fh if x.strip()]


def size(spec):
    return {"n_assertions": len(spec["assertions"]), "n_real_vars": len(spec.get("real_names", [])),
            "n_bool_vars": len(spec.get("active_names", []))}


def main():
    fba, tfa, info = sens_family.load_core_variant("debris0", rebuild=False)
    out = {"_family": {"variant_tfa_family_sha256": info["variant"]["variant_tfa_family_sha256"],
                       "declared_fingerprints_match": info["variant"].get("declared_fingerprints_match")}}
    base_cache = {}
    for rid in TARGETS:
        C = int(rid[1:3])
        ev = events(rid)
        comp = next(e for e in ev if e["event"] == "compiled")
        if C not in base_cache:
            base_cache[C] = build_spec(tfa, C)
        base = base_cache[C]
        rec = {"base_query_sha256_recorded": comp["base_query_sha256"],
               "base_query_sha256_rebuilt": base["sha256"],
               "base_reproduced": base["sha256"] == comp["base_query_sha256"], "base_size": size(base)}
        if rid.endswith("_C"):
            cuts = [sorted(e["members"]) for e in ev if e["event"] == "support"]
            spec = build_spec(tfa, C, cuts=cuts)
            rec.update({"question": "TFA point with |S| <= C outside every exact-pattern cut so far",
                        "n_blocked_supports": len(cuts), "standalone_spec_sha256": spec["sha256"], **size(spec)})
        else:
            known = set()
            for e in ev:
                if e["event"] == "union_expansion":
                    known |= set(e["members"])
            unseen = sorted(set(tfa.possible) - known)
            spec = build_spec(tfa, C, unseen=unseen)
            rec.update({"question": "TFA point with |S| <= C in which some unseen counted reaction is active",
                        "unseen_size": len(unseen), "unseen": unseen, "standalone_spec_sha256": spec["sha256"],
                        **size(spec)})
        rec["equivalence_note"] = ("logically the same question as the in-flight incremental query; the incremental "
                                   "session also holds inert guards of earlier queries (D) and learned clauses")
        out[rid] = rec
        print(rid, rec["base_reproduced"], rec.get("n_blocked_supports", rec.get("unseen_size")), rec["n_assertions"])
    HERE.mkdir(parents=True, exist_ok=True)
    with open(HERE / "inflight_queries_debris0.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
