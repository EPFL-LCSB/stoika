#!/usr/bin/env python
"""Separately budgeted targeted probes for open genome-scale TFA targets."""
import hashlib
import json
import time

from census_ledger import CensusLedger
from census_reference import Case, NumericalPolicy
from census_union import run_union
from census_union_thermo import FrozenUnionBackend
from run_union_thermo_qualification import REPO, OUT, CONFIG, SOURCES, load, save

PLAN = REPO / "configs/census/union_thermo_followup.json"


def main():
    cfg = load(CONFIG)
    plan = load(PLAN)
    hashes = {p: hashlib.sha256((REPO / p).read_bytes()).hexdigest() for p in
              SOURCES + [str(PLAN.relative_to(REPO)), str(__file__).removeprefix(str(REPO) + "/")]}
    ledger = CensusLedger.open(OUT / "native_calls.jsonl", phase_id=cfg["phase_id"],
                              call_cap=cfg["call_cap"], wall_cap_sec=cfg["wall_cap_sec"])
    try:
        for key in plan["contexts"]:
            dest = OUT / f"followup_{key}.json"
            if dest.exists():
                if load(dest)["source_sha256"] != hashes:
                    raise RuntimeError("Follow-up already exists with different source; preserve it")
                continue
            source = OUT / f"genome_{key}.json"
            context = load(source)
            arm = plan["arm"]
            info = context["arms"][arm]
            frozen_path, prep_path = REPO / info["frozen_file"], REPO / info["preparation_file"]
            assert hashlib.sha256(frozen_path.read_bytes()).hexdigest() == info["frozen_file_sha256"]
            assert hashlib.sha256(prep_path.read_bytes()).hexdigest() == info["preparation_file_sha256"]
            frozen, prep = load(frozen_path), load(prep_path)
            data = frozen["case"]
            case = Case(data["case_id"], data["reactions"], tuple(data["counted"]), tuple(data["requirement"]))
            policy = NumericalPolicy(**context["policy"])
            backend = FrozenUnionBackend(frozen["problem"], arm=arm)
            raw = OUT / "raw" / f"followup_{key}_{arm}_m{plan['slack']}_{plan['method']}.json.gz"
            if raw.exists():
                raise RuntimeError("Unindexed raw follow-up exists; preserve it")
            started = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
            run = run_union(case, policy, ledger, prep, method=plan["method"], slack=plan["slack"],
                            backend=backend, budget_sec=plan["method_sec"],
                            per_call_sec=plan["query_sec"], call_cap=plan["method_calls"])
            save(raw, run)
            row = {k: v for k, v in run.items() if k not in {"witnesses", "queries", "events"}}
            row.update(arm=arm, target_roles=["relative_allowance", "targeted_followup"],
                       absolute_ceiling=prep["k_star"] + plan["slack"], followup=True, budget=plan,
                       raw_file=str(raw.relative_to(REPO)), raw_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                       n_witness_audits=len(run["witnesses"]),
                       witness_audit_failures=sum(not w["audit"]["valid"] for w in run["witnesses"]))
            result = {"context":key, "stage":"followup", "started_utc":started, "plan":plan,
                      "source_context":str(source.relative_to(REPO)),
                      "source_context_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
                      "source_sha256":hashes, "runs":[row], "native_calls_cumulative":ledger.used}
            save(dest, result)
            print(f"{key}/{arm}: {run['terminal']}, union={len(run['a_minus'])}, "
                  f"unresolved={len(run['unresolved'])}, calls={run['solver_calls']}, sec={run['wall_sec']:.2f}", flush=True)
    finally:
        ledger.close()


if __name__ == "__main__":
    main()
