#!/usr/bin/env python
"""One support of the final targeted diagnostic (debris0): arm B's existential fixed-support TFA query.

This is step 2 of ``bench_arms.arm_filter`` for ONE saved certified FBA support, followed by B's own
qualification of a z3 UNSAT, built only from the existing benchmark functions:

* families: ``sens_runner.load_families('core_debris0')`` (canonical rebuild check in a child, frozen
  bundles, the declared debris0 variant with its change-set, nesting and declared-fingerprint checks);
* query: ``bench_arms._spec(ctx, tfa, pattern=S)``, i.e. ``bench_family.build_spec`` at C = 36: every
  counted indicator fixed to the pattern of S; flux magnitudes, admissible directions, concentrations,
  thermodynamic variables and uncounted reactions free under the original constraints;
* solve: ``bench_engine.run_worker`` (archived exact z3 worker, threads = 1, the request seed);
* SAT: ``bench_validate.validate_point`` with the pattern and FBA nesting (level W);
* UNSAT: ``bench_engine.qualify`` with the z3 leg reused (fresh cvc5 + CPC proof + Ethos; level Q only
  if ``negative_qualified``), exactly as arm B's deferred qualification does.

B's step 1 (extension of B's own FBA witness, every FBA flux fixed) is NOT run: the owner asked for the
existential query with flux magnitudes free. Started only by ``fd_driver.py`` (through the primary
``driver.execute``, which owns the process group, the group deadline and the memory limit).
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import time
import traceback

CODE = Path(__file__).resolve().parent
REPO = CODE.parents[4]
SENS = REPO / "scripts" / "census" / "benchmark" / "fba_tfa_sensitivity"
sys.path.insert(0, str(SENS))
import sens_family as sf  # noqa: E402,F401  (puts the primary benchmark folder on sys.path)
import sens_runner  # noqa: E402  (installs the debris0 family loader into arm_runner)
import bench_common as bc  # noqa: E402
from bench_arms import RunContext, _spec, _validator, summarize  # noqa: E402
from bench_engine import _children_cpu, _self_cpu, qualify, run_worker  # noqa: E402

ROLE = "final_diagnostic_existential"


def run_one(ctx: RunContext, req: dict, fba, tfa) -> None:
    members = frozenset(req["members"])
    sid = bc.support_id(members)
    if sid != req["support_id"] or bc.sha256_bytes(sid.encode()) != req["support_sha256"]:
        raise ValueError("support identity differs from the manifest")
    if not members <= set(fba.counted):
        raise ValueError("support has a reaction outside the counted set J")
    ctx.event("arm_start", arm="B", ceiling=ctx.ceiling, seed=ctx.seed, budget_s=ctx.budget_s,
              start_lag_sec=ctx.start_lag_sec, method="existential_fixed_support_tfa_query (arm B step 2 only)",
              family="tfa", pid=os.getpid(), pgid=os.getpgid(0), support_id=sid,
              support_sha256=req["support_sha256"], position_seed0=req["position_seed0"], size=len(members))
    spec, spec_sec = _spec(ctx, tfa, pattern=sorted(members))
    if spec["sha256"] != req["query_sha256"]:
        ctx.event("defect", stage="final_diagnostic", what="query fingerprint differs from the manifest",
                  got=spec["sha256"], expected=req["query_sha256"])
        raise ValueError("query fingerprint differs from the manifest")
    key = "B_filter_" + bc.sha256_bytes(sid.encode())[:16]
    z = run_worker(spec, tfa.data, engine="z3", seed=ctx.seed, folder=ctx.folder, key=key + "_z3",
                   limit_sec=ctx.remaining(), ledger=ctx.ledger)
    ctx.counts["filter_queries"] += 1
    ctx.counts["solver_processes"] += 1
    ctx.charge("filter_solving", z["process_wall_sec"], z["process_cpu_sec"])
    ctx.event("filter_query", support_id=sid, path="existential", status=z["status"], native_sec=z.get("native_sec"),
              process_wall_sec=z["process_wall_sec"], query_sha256=spec["sha256"], spec_build_sec=spec_sec,
              reason_unknown=z.get("reason_unknown"), killed_at_deadline=z.get("killed_at_deadline"))
    if z["status"] == "sat" and z.get("point"):
        report = _validator(ctx, tfa, pattern=members, nesting=fba)(z["point"])
        ctx.charge("witness_validation", report["wall_sec"])
        if report["valid"]:
            ctx.save_witness(members, z["point"], role=ROLE)
            ctx.event("filter", support_id=sid, members=sorted(members), result="feasible", evidence="W",
                      active_in_decimal_band=report["active_in_decimal_band"], path="existential",
                      native_sec=z.get("native_sec"), point_file=str(Path("raw") / (key + "_z3_worker.json.gz")))
        else:
            ctx.counts["rejected_witnesses"] += 1
            ctx.event("rejected_witness", stage="B_filter", members=sorted(members), failures=report["failures"])
            ctx.event("filter", support_id=sid, result="unresolved", reason="rejected witness",
                      failures=report["failures"])
    elif z["status"] == "unsat":
        ctx.event("filter", support_id=sid, members=sorted(members), result="z3_unsat_single_engine",
                  path="existential", native_sec=z.get("native_sec"))
        q = qualify(spec, tfa, seed=ctx.seed, folder=ctx.folder, key=key, remaining=ctx.remaining,
                    ledger=ctx.ledger, validate=_validator(ctx, tfa, pattern=members, nesting=fba), z3_result=z)
        ctx.charge_qualification(q)
        if q["label"] == "exact_point":
            ctx.event("defect", stage="B_filter", what="fixed-pattern query has a point after z3 UNSAT", support_id=sid)
        ctx.event("filter_qualification", support_id=sid, members=sorted(members), key=key,
                  query_sha256=spec["sha256"], label=q["label"], reason=q.get("reason"),
                  proof_bytes=q["cost"].get("proof_bytes"), ethos=(q.get("proof_check") or {}).get("status"),
                  proof_file=(q.get("cvc5") or {}).get("proof_file"),
                  cvc5_status=(q.get("cvc5") or {}).get("status"))
    else:
        ctx.event("filter", support_id=sid, result="unresolved", reason=str(z.get("reason_unknown") or z["status"]))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--request", type=Path, required=True)
    a = ap.parse_args()
    req = bc.load(a.request)
    folder = Path(req["folder"])
    ctx = RunContext(folder, arm="B", ceiling=req["ceiling"], seed=req["seed"], budget_s=req["budget_s"],
                     start_epoch=req["spawn_epoch"])
    code = 0
    try:
        t0, c0, k0 = time.perf_counter(), _self_cpu(), _children_cpu()
        fba, tfa, info = sens_runner.load_families(req["family"], folder)
        ctx.charge("construction", time.perf_counter() - t0, _self_cpu() - c0 + _children_cpu() - k0)
        ctx.event("family_loaded", family=req["family"], wall_sec=time.perf_counter() - t0,
                  fba_family_sha256=fba.family_sha256, tfa_family_sha256=tfa.family_sha256,
                  fba_source=fba.source, tfa_source=tfa.source, info=info, counted=fba.counted,
                  epsilon=repr(fba.epsilon), pid=os.getpid(), pgid=os.getpgid(0))
        if (fba.family_sha256, tfa.family_sha256) != (req["fba_family_sha256"], req["tfa_family_sha256"]):
            raise ValueError("family fingerprints differ from the manifest")
        run_one(ctx, req, fba, tfa)
        ctx.cost["unattributed_harness_wall_sec"] = max(0.0, ctx.elapsed() - sum(
            v for k, v in ctx.cost.items() if k.endswith("_wall_sec") and k != "unattributed_harness_wall_sec"))
        ctx.event("arm_end", cost=dict(ctx.cost), counts=dict(ctx.counts), remaining_sec=ctx.remaining())
    except Exception as exc:  # recorded, never hidden
        ctx.event("runner_error", error=repr(exc), traceback=traceback.format_exc())
        code = 2
    bc.save(folder / "result.json", summarize(folder))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
