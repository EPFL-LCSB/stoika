#!/usr/bin/env python
"""Direct-union transfer to frozen thermodynamics and genome-scale contexts.

Stages: controls, core, genome, boundary. Every optimize call uses the new phase
ledger. Completed contexts are immutable and a rerun skips them after checking
source digests. All scripts use canonical CENSUS paths. No hidden FVA/solves.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
import gzip
import hashlib
import json
from pathlib import Path
import time

from census_fixtures import F4
from census_ledger import CensusLedger
from census_reference import Case, NumericalPolicy
from census_union import METHODS, case_record, prepare_family, run_union
from census_union_thermo import FrozenUnionBackend, build_metabolic_problem, digest
from t10_scale_calibration import SCALE_TIERS

REPO=Path(__file__).resolve().parents[2]
OUT=REPO/"results/census/union_thermo"
CONFIG=REPO/"configs/census/union_thermo.json"
SOURCES=["scripts/census/census_union.py","scripts/census/census_union_thermo.py",
         "scripts/census/run_union_thermo_qualification.py","scripts/census/census_reference.py",
         "configs/census/union_thermo.json"]


def save(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.suffix==".gz":
        with gzip.open(path,"wt",encoding="utf-8") as f: json.dump(data,f,allow_nan=False)
    else:
        tmp=path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+"\n")
        tmp.replace(path)


def load(path):
    if path.suffix==".gz":
        with gzip.open(path,"rt",encoding="utf-8") as f:return json.load(f)
    return json.loads(path.read_text())


def controlled_problem(arm):
    variables=[{"name":j,"lb":float(v[1]),"ub":float(v[2]),"type":"continuous"} for j,v in F4.reactions.items()]
    rows=[{"name":f"stoich_{met}","expression":{j:float(v[0][met]) for j,v in F4.reactions.items() if met in v[0]},"lb":0.,"ub":0.} for met in F4.metabolites]
    rows.append({"name":"task","expression":{"DEMAND":1.},"lb":1.,"ub":None})
    inds=[]
    if arm=="tfa":
        variables.extend([{"name":"mu_M1","lb":1.,"ub":1.,"type":"continuous"},
                          {"name":"mu_M2","lb":0.,"ub":0.,"type":"continuous"}])
        for rid, sign in (("r",1.),("q",-1.)):
            variables.extend([{"name":f"DG_{rid}","lb":-10.,"ub":10.,"type":"continuous"},
                              {"name":f"FU_{rid}","lb":0.,"ub":1.,"type":"binary"}])
            rows.extend([{"name":f"GIBBS_{rid}","expression":{f"DG_{rid}":1.,"mu_M2":-sign,"mu_M1":sign},"lb":0.,"ub":0.},
                         {"name":f"link_{rid}","expression":{rid:1.,f"FU_{rid}":-10.},"lb":None,"ub":0.}])
            inds.append({"name":f"TD_FEAS_F_{rid}","binary_variable":f"FU_{rid}","active_value":1,"expression":{f"DG_{rid}":1.},"sense":"<=","rhs":0.})
    data={"name":f"directional_cycle_{arm}","variables":variables,"constraints":rows,"indicators":inds}
    data["sha256"]=digest(data)
    return data,dict(F4.reactions),F4.requirement,{j:{"boundary":j in {"u","DEMAND"},"has_dg":j in {"r","q"}} for j in F4.reactions}, {"arm":arm,"model_id":"control","carbon":"toy","n_gibbs_rows":2 if arm=="tfa" else 0,"build_sec":0.}


def counted_pool(annotations,pool):
    if pool=="control":return tuple(F4.counted)
    subsystem=SCALE_TIERS[pool]["subsystems"] if pool in SCALE_TIERS else None
    return tuple(sorted(j for j,a in annotations.items() if not a["boundary"] and
                        (subsystem is None or a.get("subsystem") in subsystem)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",choices=["controls","core","genome","boundary"],required=True)
    args=parser.parse_args()
    cfg=json.loads(CONFIG.read_text());OUT.mkdir(parents=True,exist_ok=True)
    policy=NumericalPolicy(activity_eps=cfg["activity_epsilon"],feasibility_tol=cfg["feasibility_tolerance"],
                           seed=cfg["seed"],presolve=cfg["presolve"],threads=cfg["threads"])
    hashes={p:hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in SOURCES}
    if args.stage=="controls":
        specs=[("control","toy","control")]
        plan={"slacks":[0,1],"methods":list(METHODS),"minimum_sec":10,"query_sec":5,"method_sec":15,"method_calls":32}
    elif args.stage=="core":
        plan=cfg["core"];specs=[("core",c,"all") for c in plan["carbons"]]
    elif args.stage=="genome":
        plan=cfg["genome"];specs=[("iML1515",c,p) for c,p in plan["contexts"]]
    else:
        plan=cfg["boundary"];specs=[("iML1515",c,"R4") for c in plan["carbons"]]
    ledger=CensusLedger.open(OUT/"native_calls.jsonl",phase_id=cfg["phase_id"],call_cap=cfg["call_cap"],wall_cap_sec=cfg["wall_cap_sec"])
    built_bases={}
    try:
        for model,carbon,pool in specs:
            key=f"{model}_{carbon}_{pool}"
            done=OUT/f"{args.stage}_{key}.json"
            if done.exists():
                old=load(done)
                if old["source_sha256"]!=hashes: raise RuntimeError("Completed context uses different source; preserve and declare a new phase")
                print(f"SKIP completed {key}",flush=True);continue
            if (OUT/f"{args.stage}_{key}.progress.json").exists():raise RuntimeError("Incomplete context exists; preserve it before an explicitly declared retry")
            result={"stage":args.stage,"context":key,"config":cfg,"policy":asdict(policy),"source_sha256":hashes,
                    "started_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),"arms":{},"runs":[]}
            live={}
            for arm in ("fba","tfa"):
                cache_key=(model,carbon,arm)
                reused=cache_key in built_bases
                if not reused:
                    built_bases[cache_key]=(controlled_problem(arm) if model=="control" else
                        build_metabolic_problem(model,carbon,arm=arm,growth_floor=cfg["growth_floor"],flux_cap=cfg["flux_cap"]))
                base,reactions,requirement,annotations,original_info=built_bases[cache_key]
                info={**original_info,"base_reused_within_stage":reused,
                      "build_charged_sec":0. if reused else original_info["build_sec"]}
                counted=counted_pool(annotations,pool)
                case=Case(f"{key}_{arm}",reactions,counted,requirement)
                backend=FrozenUnionBackend(base,arm=arm)
                freeze_path=OUT/"frozen"/f"{key}_{arm}.json.gz"
                save(freeze_path,{"problem":base,"case":case_record(case),"annotations":annotations,"info":info})
                prep=prepare_family(case,policy,ledger,limit=plan["minimum_sec"],backend=backend)
                prep_file=OUT/"raw"/f"{key}_{arm}_preparation.json.gz";save(prep_file,prep)
                result["arms"][arm]={"case":case_record(case),"info":info,"frozen_file":str(freeze_path.relative_to(REPO)),
                    "base_sha256":base["sha256"],"frozen_file_sha256":hashlib.sha256(freeze_path.read_bytes()).hexdigest(),
                    "preparation":{k:v for k,v in prep.items() if k!="witness"},"preparation_file":str(prep_file.relative_to(REPO)),
                    "preparation_file_sha256":hashlib.sha256(prep_file.read_bytes()).hexdigest(),
                    "counted_dg_coverage":sum(annotations[j].get("has_dg",False) for j in counted)}
                live[arm]=(case,backend,prep)
                print(f"{key}/{arm} J={len(counted)} DG={info['n_gibbs_rows']} k={prep['k_star']} status={prep['status']} certified={prep['certified']} sec={prep['wall_sec']:.2f}",flush=True)
                if prep.get("witness") and not prep["witness"]["audit"]["valid"]:
                    print("  REJECTED minimum witness: "+str(prep["witness"]["audit"]),flush=True)
                save(OUT/f"{args.stage}_{key}.progress.json",result)
            fcase,tcase=live["fba"][0],live["tfa"][0]
            if (fcase.reactions != tcase.reactions or fcase.counted != tcase.counted
                    or fcase.requirement != tcase.requirement):
                raise RuntimeError("FBA/TFA pair changed the task, bounds, stoichiometry or counted pool")
            result["paired_case_verified"] = True
            if args.stage!="boundary":
                for arm,(case,backend,prep) in live.items():
                    if not prep["certified"]:continue
                    targets={m:["relative_allowance"] for m in plan["slacks"]}
                    other=live["tfa"][2]
                    if arm=="fba" and other["certified"]:
                        if other["k_star"]<prep["k_star"]:raise RuntimeError("TFA minimum below FBA minimum on matched task")
                        for m in plan["slacks"]:
                            adjusted=other["k_star"]+m-prep["k_star"]
                            targets.setdefault(adjusted,[]).append(f"matched_TFA_m{m}")
                    for slack,roles in sorted(targets.items()):
                        for method in plan["methods"]:
                            run=run_union(case,policy,ledger,prep,method=method,slack=slack,backend=backend,
                                          budget_sec=plan["method_sec"],per_call_sec=plan["query_sec"],
                                          call_cap=plan["method_calls"],hybrid_batches=2)
                            raw=OUT/"raw"/f"{key}_{arm}_m{slack}_{method}.json.gz";save(raw,run)
                            compact={k:v for k,v in run.items() if k not in {"witnesses","queries","events"}}
                            compact.update(arm=arm,target_roles=roles,absolute_ceiling=prep["k_star"]+slack,
                                           raw_file=str(raw.relative_to(REPO)),raw_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                                           n_witness_audits=len(run["witnesses"]),witness_audit_failures=sum(not w["audit"]["valid"] for w in run["witnesses"]),
                                           discovery_native_sec=sum(q["native_sec"] for q in run["queries"] if q["gain"]),
                                           certification_native_sec=sum(q["native_sec"] for q in run["queries"] if q["certificate"]))
                            if model=="control":
                                truth=set(F4.union) if arm=="tfa" or slack==0 else set(F4.counted)
                                compact["truth_check"]={"false_possible":sorted(set(run["a_minus"])-truth),"false_excluded":sorted(truth-set(run["a_plus"]))}
                            result["runs"].append(compact)
                            print(f"  {arm} m={slack} {method}: {run['terminal']} union={len(run['a_minus'])} unresolved={len(run['unresolved'])} calls={run['solver_calls']} sec={run['wall_sec']:.2f}",flush=True)
                            save(OUT/f"{args.stage}_{key}.progress.json",result)
            result.update(finished_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),native_calls_cumulative=ledger.used)
            save(done,result)
            print(f"SAVED {done.relative_to(REPO)}; cumulative calls={ledger.used}",flush=True)
    finally:
        ledger.close()


if __name__=="__main__":main()
