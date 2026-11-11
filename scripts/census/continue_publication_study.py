#!/usr/bin/env python
"""Continue frozen targets after a recorded numerical witness rejection.

No query or model formulation changes. Previously finished attempts are kept;
rejected runs are excluded from combined evidence. Remaining declared runs
start from fresh native models and consume the original cumulative ledger.
"""
from __future__ import annotations
import argparse
import hashlib
from dataclasses import asdict
from pathlib import Path
import time
import run_publication_study as study
from census_ledger import CensusLedger
from census_reference import NumericalPolicy
from census_union import case_record,prepare_family
from census_union_thermo import FrozenUnionBackend
from census_union_targets_checked_bounds import run_target,minimum_bracket,enclose_relative_union
from run_union_thermo_qualification import load,save


def execute(key,stage,data,case,annotations,info,policy,plan,ledger,hs,*,backend=None,seed=0):
    done=study.OUT/f"{stage}_{key}.json";progress=done.with_suffix(".progress.json")
    if done.exists():print("SKIP "+done.name,flush=True);return
    backend=backend or FrozenUnionBackend(data,arm=info.get("arm","fba"))
    freeze=study.OUT/"frozen"/f"{stage}_{key}.json.gz"
    print(f"START {stage}/{key} J={len(case.counted)} eps={policy.activity_eps:g}",flush=True)
    started=time.perf_counter()
    if progress.exists():
        record=load(progress)
        if record["source_sha256"]!=hs:raise RuntimeError("changed incomplete context source")
        prep=load(study.REPO/record["minimum_file"])
    else:
        save(freeze,{"problem":data,"case":case_record(case),"annotations":annotations,"info":info,"policy":asdict(policy)})
        prep=prepare_family(case,policy,ledger,limit=plan["minimum_sec"],backend=backend)
        pp=study.OUT/"raw"/f"{stage}_{key}_minimum.json.gz";save(pp,prep)
        record={"stage":stage,"context":key,"source_sha256":hs,"policy":asdict(policy),"plan":plan,
            "case":case_record(case),"info":info,"seed":seed,"minimum":{k:v for k,v in prep.items() if k!="witness"},
            "minimum_bracket":minimum_bracket(prep,len(case.counted)),"minimum_file":str(pp.relative_to(study.REPO)),
            "frozen_file":str(freeze.relative_to(study.REPO)),"runs":[],"relative_bounds":[],"started_utc":study.stamp()}
        save(progress,record)
    bracket=record["minimum_bracket"]
    attempted={(r["slack"],r["absolute_ceiling"],r["method"]) for r in record["runs"]}
    if bracket["feasible"]:
        L,U=bracket["lower"],bracket["upper"]
        for slack in plan["slacks"]:
            for C in sorted({L+slack,U+slack}):
                for method in plan["methods"]:
                    if (slack,C,method) in attempted:continue
                    level="exact" if L==U else "inner" if C==L+slack else "outer"
                    raw=study.OUT/"raw"/f"{stage}_{key}_m{slack}_{level}_{method}.json.gz"
                    if raw.exists():raise RuntimeError("Unindexed raw attempt exists; reconcile explicitly")
                    run=run_target(case,policy,ledger,absolute_ceiling=C,method=method,initial=prep["witness"],backend=backend,
                        budget_sec=plan["method_sec"],per_call_sec=plan["query_sec"],call_cap=plan["method_calls"])
                    run.update(slack=slack,target_level=level);save(raw,run)
                    record["runs"].append({**study.compact(run),"raw_file":str(raw.relative_to(study.REPO))});save(progress,record)
                    print(f" m={slack} K={C} {method} {len(run['a_minus'])}-{len(run['a_plus'])} "
                          f"closed={run['union_closed']} invalid={run['invalid']} {run['wall_sec']:.2f}s",flush=True)
        record["relative_bounds"]=[]
        # Cross-policy evidence is another independent check. If a supposedly
        # excluded reaction has a valid witness in the identical target,
        # withhold that policy's negative certificates and closure claim.
        record["certificate_contradictions"]=[]
        for C in sorted({r["absolute_ceiling"] for r in record["runs"]}):
            for slack in plan["slacks"]:
                rows=[r for r in record["runs"] if r["slack"]==slack and r["absolute_ceiling"]==C and not r["invalid"]]
                positives=set().union(*(set(r["a_minus"]) for r in rows))
                for r in rows:
                    conflict=positives-set(r["a_plus"])
                    if conflict:
                        record["certificate_contradictions"].append({"method":r["method"],"slack":slack,"absolute_ceiling":C,"reactions":sorted(conflict),"raw_file":r["raw_file"]})
                        r.update(invalid=True,union_closed=False,terminal="cross_policy_certificate_contradiction")
        for slack in plan["slacks"]:
            valid=[r for r in record["runs"] if r["slack"]==slack and not r["invalid"]]
            inner=study.combine_runs(valid,L+slack,case.case_id,case.counted)
            outer=study.combine_runs(valid,U+slack,case.case_id,case.counted)
            record["relative_bounds"].append(enclose_relative_union(inner,outer,lower=L,upper=U,slack=slack))
    else:record["qualification_status"]="infeasible" if bracket["infeasible"] else "no_audited_minimum_incumbent"
    record.update(finished_utc=study.stamp(),context_wall_sec=time.perf_counter()-started,native_calls_cumulative=ledger.used,
        continuation_protocol="results/census/participation_benchmark/protocol_manifest.json",
        numerical_rejection_runs=sum(r["invalid"] for r in record["runs"]))
    save(done,record);progress.unlink();print("SAVED "+done.name,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",required=True,choices=["robustness","benchmark","tasks"])
    args=parser.parse_args();cfg=load(study.CONFIG);hs=study.ensure_manifest(cfg)
    source=Path(__file__).resolve();extra={str(source.relative_to(study.REPO)):hashlib.sha256(source.read_bytes()).hexdigest()}
    manifest=study.OUT/"numerical_rejection_protocol.json"
    if manifest.exists():
        if load(manifest)["source_sha256"]!=extra:raise RuntimeError("changed continuation source")
    else:save(manifest,{"source_sha256":extra,"frozen_utc":study.stamp(),"primary_protocol_source_sha256":hs,
        "trigger":"FBA core eps=1e-7 m=1 membership returned optimal with ACALD activity=1 and flux=0; rejected independently.",
        "scope":"Keep failed attempts and finish declared runs. No model, budget or solver-setting changes. Combine only runs without invalid evidence. No automatic retries or budget resets."})
    policy=NumericalPolicy(activity_eps=cfg["activity_epsilon"],feasibility_tol=cfg["feasibility_tolerance"],
                           integrality_tol=cfg["integrality_tolerance"],threads=cfg["threads"])
    ledger=CensusLedger.open(study.OUT/"native_calls.jsonl",phase_id=cfg["phase_id"],call_cap=cfg["call_cap"],wall_cap_sec=cfg["wall_cap_sec"])
    study.execute=execute
    try:getattr(study,"run_"+args.stage)(cfg,policy,ledger,hs)
    finally:ledger.close()


if __name__=="__main__":main()
