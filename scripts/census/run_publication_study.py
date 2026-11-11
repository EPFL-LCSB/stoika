#!/usr/bin/env python
"""Frozen, serial, resumable publication qualification with one new ledger.

Stages: controls, robustness, benchmark, tasks, uncertain, independent.
No optimisations occur at import, model construction or analysis.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict,replace
import hashlib
import json
from pathlib import Path
import sys
import time

from census_fixtures import matched_family,F4
from census_ledger import CensusLedger
from census_reference import Case,NumericalPolicy
from census_union import case_record,prepare_family
from census_union_thermo import FrozenUnionBackend,build_metabolic_problem
from census_union_targets import METHODS,run_target,minimum_bracket,enclose_relative_union
from census_publication_models import add_loopless,strict_dg,scale_flux_coordinates,PhysicalAuditBackend,task_problem
from run_union_thermo_qualification import save,load,controlled_problem,counted_pool

REPO = Path(__file__).resolve().parents[2]


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

OUT = REPO/"results/census/participation_study"
CONFIG = REPO/"configs/census/participation_study.json"
SOURCE_FILES = ["scripts/census/"+s for s in ["run_publication_study.py","census_union_targets.py",
    "census_publication_models.py","census_scip_check.py","census_union.py","census_union_thermo.py",
    "census_reference.py","census_ledger.py","census_fixtures.py","run_union_thermo_qualification.py"]]
SOURCE_FILES += [str(CONFIG.relative_to(REPO)),"docs/census/publication_protocol.md",
                 "results/census/participation_study/references/source_manifest.json"]


def case_from_record(d):
    return Case(d["case_id"],d["reactions"],tuple(d["counted"]),tuple(d["requirement"]),d["counting_mode"])


def stamp():return time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())


def hashes():return {p:hashlib.sha256((REPO/p).read_bytes()).hexdigest() for p in SOURCE_FILES}


def ensure_manifest(cfg):
    hs = hashes();path = OUT/"protocol_manifest.json"
    if path.exists():
        old = load(path)
        if old["source_sha256"] != hs:raise RuntimeError("Frozen phase source changed; preserve results and declare another phase")
        return hs
    import platform,gurobipy
    history = {}
    for phase in ["union_direct_20260930","union_thermo_20260930"]:
        for p in sorted((REPO/"results/census"/census_folder(phase)).rglob("*")):
            if p.is_file():history[str(p.relative_to(REPO))] = hashlib.sha256(p.read_bytes()).hexdigest()
    save(path,{"frozen_utc":stamp(),"source_sha256":hs,"config":cfg,"python":platform.python_version(),
               "gurobi":gurobipy.gurobi.version(),"historical_results_sha256":history,
               "sources_frozen_before_first_solve":True})
    return hs


def compact(run):return {k:v for k,v in run.items() if k not in {"witnesses","queries","events"}}


def combine_runs(runs,ceiling,case_id,counted):
    rows = [r for r in runs if r["absolute_ceiling"]==ceiling]
    lo = set().union(*(set(r["a_minus"]) for r in rows))
    hi = set(counted).intersection(*(set(r["a_plus"]) for r in rows))
    if not lo<=hi:raise RuntimeError("Contradictory combined evidence")
    return {"case_id":case_id,"counted":sorted(counted),"absolute_ceiling":ceiling,
            "a_minus":sorted(lo),"a_plus":sorted(hi),"invalid":any(r["invalid"] for r in rows)}


def execute(key,stage,data,case,annotations,info,policy,plan,ledger,hs,*,backend=None,seed=0):
    done = OUT/f"{stage}_{key}.json"
    if done.exists():
        if load(done)["source_sha256"]!=hs:raise RuntimeError("different completed source")
        print("SKIP "+done.name,flush=True);return
    if done.with_suffix(".progress.json").exists():raise RuntimeError("unfinished context preserved; declare a retry explicitly")
    print(f"START {stage}/{key}, J={len(case.counted)}, eps={policy.activity_eps:g}, seed={seed}",flush=True)
    backend = backend or FrozenUnionBackend(data,arm=info.get("arm","fba"))
    freeze = OUT/"frozen"/f"{stage}_{key}.json.gz"
    save(freeze,{"problem":data,"case":case_record(case),"annotations":annotations,"info":info,"policy":asdict(policy)})
    started = time.perf_counter()
    prep = prepare_family(case,policy,ledger,limit=plan["minimum_sec"],backend=backend)
    prep_path = OUT/"raw"/f"{stage}_{key}_minimum.json.gz";save(prep_path,prep)
    bracket = minimum_bracket(prep,len(case.counted))
    record = {"stage":stage,"context":key,"source_sha256":hs,"policy":asdict(policy),"plan":plan,
        "case":case_record(case),"info":info,"seed":seed,"minimum":{k:v for k,v in prep.items() if k!="witness"},
        "minimum_bracket":bracket,"minimum_file":str(prep_path.relative_to(REPO)),
        "frozen_file":str(freeze.relative_to(REPO)),"runs":[],"relative_bounds":[],"started_utc":stamp()}
    save(done.with_suffix(".progress.json"),record)
    live = []
    if bracket["feasible"]:
        for slack in plan["slacks"]:
            L,U = bracket["lower"],bracket["upper"]
            ceilings = [U+slack] if L==U else [L+slack,U+slack]
            for ceiling in ceilings:
                for method in plan["methods"]:
                    run = run_target(case,policy,ledger,absolute_ceiling=ceiling,method=method,
                        initial=prep["witness"],backend=backend,budget_sec=plan["method_sec"],
                        per_call_sec=plan["query_sec"],call_cap=plan["method_calls"])
                    run["slack"] = slack
                    run["target_level"] = "exact" if L==U else "inner" if ceiling==L+slack else "outer"
                    path = OUT/"raw"/f"{stage}_{key}_m{slack}_{run['target_level']}_{method}.json.gz"
                    save(path,run);entry = {**compact(run),"raw_file":str(path.relative_to(REPO))}
                    record["runs"].append(entry);live.append(entry)
                    save(done.with_suffix(".progress.json"),record)
                    print(f"  m={slack} K={ceiling} {method}: {len(run['a_minus'])}-{len(run['a_plus'])} "
                          f"closed={run['union_closed']} calls={run['solver_calls']} {run['wall_sec']:.2f}s",flush=True)
                    if run["invalid"]:raise RuntimeError("Invalid solver evidence retained; qualification stopped")
            current = [r for r in live if r["slack"]==slack]
            inner = combine_runs(current,L+slack,case.case_id,case.counted)
            outer = combine_runs(current,U+slack,case.case_id,case.counted)
            record["relative_bounds"].append(enclose_relative_union(inner,outer,lower=L,upper=U,slack=slack))
    else:record["qualification_status"] = "infeasible" if bracket["infeasible"] else "no_audited_minimum_incumbent"
    record.update(finished_utc=stamp(),context_wall_sec=time.perf_counter()-started,native_calls_cumulative=ledger.used)
    save(done,record);done.with_suffix(".progress.json").unlink()
    print(f"SAVED {done.name}; calls={ledger.used}",flush=True)


def core_base(carbon,arm):
    if carbon=="glucose":
        path = REPO/f"results/census/union_thermo/frozen/core_glucose_all_{arm}.json.gz"
        b = load(path)
        return b["problem"],case_from_record(b["case"]),b["annotations"],{
            **b["info"],"build_sec":0.,"frozen_source":str(path.relative_to(REPO)),
            "frozen_source_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"base_reused":True}
    data,reactions,req,ann,info = build_metabolic_problem("core",carbon,arm=arm)
    return data,Case(f"core_{carbon}_{arm}",reactions,counted_pool(ann,"all"),req),ann,info


def run_controls(cfg,policy,ledger,hs):
    plan = {"minimum_sec":10,"slacks":[0,1],"methods":list(METHODS),"method_sec":8,"query_sec":3,"method_calls":32}
    for arm in ["fba","tfa"]:
        data,reactions,req,ann,info = controlled_problem(arm)
        case = Case("F4_"+arm,reactions,tuple(F4.counted),req)
        execute("F4_"+arm,"controls",data,case,ann,info,policy,plan,ledger,hs)
    data,reactions,req,ann,info = controlled_problem("fba")
    case = Case("F4_loopless",reactions,tuple(F4.counted),req)
    execute("F4_loopless","controls",add_loopless(data,case,ann),case,ann,{**info,"variant":"loopless"},policy,plan,ledger,hs)


def run_robustness(cfg,policy,ledger,hs):
    plan = cfg["robustness"]
    for arm in plan["arms"]:
        original,case0,ann,info0 = core_base("glucose",arm)
        specs = [("floor_"+format(eps,".0e"),eps,plan["slacks"]) for eps in plan["activity_floors"]]
        specs += [("presolve",policy.activity_eps,[0,3]),("scale100",policy.activity_eps,[0,3]),
                  ("loopless",policy.activity_eps,plan["slacks"])]
        if arm=="tfa":specs.append(("strict_dg",policy.activity_eps,plan["slacks"]))
        for variant,eps,slacks in specs:
            key = variant+"_"+arm
            if (OUT/f"robustness_{key}.json").exists():
                print("SKIP robustness "+key,flush=True);continue
            p = replace(policy,activity_eps=eps,presolve=2 if variant=="presolve" else policy.presolve)
            case = replace(case0,case_id="core_glucose_"+key)
            data,backend = original,None
            if variant=="strict_dg":data=strict_dg(original,plan["strict_dg_margin"])
            elif variant=="loopless":data=add_loopless(original,case,ann,plan["loopless_direction_margin"])
            elif variant=="scale100":
                data,scaled = scale_flux_coordinates(original,case,100.)
                backend = PhysicalAuditBackend(data,arm=arm,physical_data=original,physical_case=case,physical_policy=p,factor=100.)
                case = scaled;p=replace(p,activity_eps=p.activity_eps*100.)
            execute(key,"robustness",data,case,ann,{**info0,"variant":variant,"arm":arm},p,
                    {**plan,"slacks":slacks},ledger,hs,backend=backend)


def run_benchmark(cfg,policy,ledger,hs):
    plan = cfg["benchmark"]
    for q in plan["q"]:
        for coupled in plan["coupled"]:
            fixture = matched_family(q,coupled=coupled,materialize_family=False)
            for seed in cfg["seeds"]:
                key = f"q{q}_{'coupled' if coupled else 'independent'}_s{seed}"
                case = Case(key,dict(fixture.reactions),tuple(fixture.counted),fixture.requirement)
                # None backend uses the independently built mass-balance LP.
                from census_union_thermo import digest
                variables=[{"name":j,"lb":v[1],"ub":v[2],"type":"continuous"} for j,v in case.reactions.items()]
                mets=sorted({met for sto,_,_ in case.reactions.values() for met in sto})
                rows=[{"name":"balance_"+met,"expression":{j:sto[met] for j,(sto,_,_) in case.reactions.items() if met in sto},"lb":0.,"ub":0.} for met in mets]
                rows.append({"name":"task","expression":{case.requirement[0]:1.},"lb":case.requirement[1],"ub":None})
                data={"name":key,"variables":variables,"constraints":rows,"indicators":[]};data["sha256"]=digest(data)
                ann={j:{"boundary":j not in case.counted,"subsystem":"analytical"} for j in case.reactions}
                truth=sorted([f"a{i}" for i in range(1,q+1)]+[f"b{i}" for i in range(1,q+1)])
                execute(key,"benchmark",data,case,ann,{"model_id":"analytical","arm":"fba","q":q,"coupled":coupled,
                    "family_size":2 if coupled else 2**q,"truth_union":truth,"truth_k":q,"build_sec":0.},
                    replace(policy,seed=seed),{**plan,"slacks":[0]},ledger,hs,seed=seed)
    for carbon,arm in plan["metabolic_contexts"]:
        data,case0,ann,info=core_base(carbon,arm)
        for seed in cfg["seeds"]:
            key=f"core_{carbon}_{arm}_s{seed}"
            execute(key,"benchmark",data,replace(case0,case_id=f"core_{carbon}_{arm}"),ann,info,
                    replace(policy,seed=seed),plan,ledger,hs,seed=seed)


def run_tasks(cfg,policy,ledger,hs):
    plan=cfg["tasks"]
    for model,carbon,task,arm in plan["contexts"]:
        key="_".join([model,carbon,task,arm])
        if (OUT/f"tasks_{key}.json").exists():print("SKIP tasks "+key,flush=True);continue
        data,case,ann,info=task_problem(model,carbon,task,arm,plan)
        execute(key,"tasks",data,case,ann,info,replace(policy,activity_eps=plan["activity_epsilon"]),plan,ledger,hs)


def run_uncertain(cfg,policy,ledger,hs):
    # Deliberately withhold the already known k*=3 certificate of F4. This is
    # a target-containment control, not a naturally interrupted optimisation.
    plan={**cfg["unknown_minimum"],"method_calls":96}
    path=OUT/"uncertain_withheld_F4.json"
    if path.exists():print("SKIP uncertain",flush=True);return
    data,reactions,req,ann,info=controlled_problem("fba")
    case=Case("F4_withheld",reactions,tuple(F4.counted),req)
    backend=FrozenUnionBackend(data,arm="fba")
    prep=load(OUT/"raw/controls_F4_fba_minimum.json.gz")
    rows=[];bounds=[]
    for L,U,slack in [(2,3,0),(3,4,0),(3,4,1)]:
        current=[]
        for C in sorted({L+slack,U+slack}):
            for method in plan["methods"]:
                run=run_target(case,policy,ledger,absolute_ceiling=C,method=method,initial=prep["witness"],backend=backend,
                    budget_sec=plan["method_sec"],per_call_sec=plan["query_sec"],call_cap=96)
                raw=OUT/"raw"/f"uncertain_L{L}_U{U}_m{slack}_C{C}_{method}.json.gz";save(raw,run)
                entry={**compact(run),"raw_file":str(raw.relative_to(REPO))};rows.append(entry);current.append(entry)
        bounds.append(enclose_relative_union(combine_runs(current,L+slack,case.case_id,case.counted),
            combine_runs(current,U+slack,case.case_id,case.counted),lower=L,upper=U,slack=slack))
    save(path,{"stage":"uncertain","context":"withheld_F4","source_sha256":hs,"runs":rows,"relative_bounds":bounds,
               "known_truth_k":3,"qualification":"Artificially withheld minimum certificate; not an interrupted native minimum"})


def run_independent(cfg,policy,ledger,hs,scip_path):
    if scip_path:sys.path.insert(0,str(scip_path))
    import pyscipopt
    from census_scip_check import solve_scip
    plan=cfg["independent_solver"]
    for kind in ["F4","core"]:
        for arm in ["fba","tfa"]:
            key=kind+"_"+arm;path=OUT/f"independent_{key}.json"
            if path.exists():print("SKIP independent "+key,flush=True);continue
            if kind=="F4":
                data,reactions,req,ann,info=controlled_problem(arm)
                case=Case("F4_"+arm,reactions,tuple(F4.counted),req);probes=[(4,"q"),(3,"r")]
            else:
                data,case,ann,info=core_base("glucose",arm);probes=[(37,j) for j in ["FRD7","FUM","SUCDi","PFK"]]
            rows=[]
            for ceiling,target in [(None,None)]+probes:
                result=solve_scip(data,case,policy,ledger,limit=plan["minimum_sec"] if ceiling is None else plan["query_sec"],ceiling=ceiling,target=target)
                raw=OUT/"raw"/f"independent_{key}_{target or 'minimum'}.json.gz";save(raw,result)
                rows.append({**{k:v for k,v in result.items() if k!="witness"},"raw_file":str(raw.relative_to(REPO)),
                             "audit_valid":None if result["witness"] is None else result["witness"]["audit"]["valid"]})
            save(path,{"stage":"independent","context":key,"source_sha256":hs,"policy":asdict(policy),"runs":rows,
                       "package_version":pyscipopt.__version__,"scope":"Selected independent numerical checks, not full union or timing comparison"})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",required=True,choices=["controls","robustness","benchmark","tasks","uncertain","independent"])
    parser.add_argument("--scip-path",type=Path)
    args=parser.parse_args();cfg=load(CONFIG);OUT.mkdir(parents=True,exist_ok=True)
    hs=ensure_manifest(cfg)
    policy=NumericalPolicy(activity_eps=cfg["activity_epsilon"],feasibility_tol=cfg["feasibility_tolerance"],
                           integrality_tol=cfg["integrality_tolerance"],threads=cfg["threads"])
    ledger=CensusLedger.open(OUT/"native_calls.jsonl",phase_id=cfg["phase_id"],call_cap=cfg["call_cap"],wall_cap_sec=cfg["wall_cap_sec"])
    try:
        if args.stage=="independent":run_independent(cfg,policy,ledger,hs,args.scip_path)
        else:globals()["run_"+args.stage](cfg,policy,ledger,hs)
    finally:ledger.close()


if __name__=="__main__":main()
