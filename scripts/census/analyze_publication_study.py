#!/usr/bin/env python
"""Reaudit all retained publication evidence and tabulate censored outcomes.

Reads only. Starts no solver and never changes a raw result or old phase.
"""
from __future__ import annotations
import csv
from collections import Counter,defaultdict
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import statistics

from census_reference import NumericalPolicy
from census_union_thermo import FrozenUnionBackend
from census_publication_models import PhysicalAuditBackend
from census_activity_numerics import NormalisedActivityBackend
from census_linear_activity import LinearActivityBackend,LinearNumericalPolicy
from census_union_targets import enclose_relative_union,minimum_bracket
from run_publication_study import REPO,OUT,CONFIG,case_from_record,combine_runs
from run_union_thermo_qualification import load,save

BENCHMARK = REPO/"results/census/participation_benchmark"
CONDITIONED = REPO/"results/census/participation_conditioned"
LINEAR = REPO/"results/census/participation_linear"


def backend_for(b):
    case=case_from_record(b["case"]);policy=NumericalPolicy(**b["policy"])
    if b.get("info",{}).get("variant")=="scale100":
        arm=b["info"]["arm"]
        original=load(REPO/f"results/census/union_thermo/frozen/core_glucose_all_{arm}.json.gz")
        physical=replace(case,reactions={j:({m:c*100. for m,c in s.items()},lb/100.,ub/100.)
                         for j,(s,lb,ub) in case.reactions.items()},requirement=(case.requirement[0],case.requirement[1]/100.))
        backend=PhysicalAuditBackend(b["problem"],arm=arm,physical_data=original["problem"],physical_case=physical,
                    physical_policy=replace(policy,activity_eps=policy.activity_eps/100.),factor=100.)
    elif b.get("info",{}).get("activity_formulation")=="explicit_linear_activity":
        policy=LinearNumericalPolicy(**b["policy"])
        backend=LinearActivityBackend(b["problem"],arm=b["info"]["arm"])
    elif b.get("info",{}).get("activity_formulation")=="normalised_equivalent_indicators":
        backend=NormalisedActivityBackend(b["problem"],arm=b["info"]["arm"])
    else:backend=FrozenUnionBackend(b["problem"],arm=b.get("info",{}).get("arm","fba"))
    return case,policy,backend


def write_table(path,rows):
    if not rows:return
    fields=list(rows[0])
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fields,delimiter="\t");writer.writeheader();writer.writerows(rows)


def main():
    cfg=load(CONFIG);manifest=load(OUT/"protocol_manifest.json")
    summary={"phase_id":cfg["phase_id"],"contexts":[],"audit_failures":[],"audit_rejections":[],"truth_failures":[],
             "representation_checks":[],"seed_agreement":[],"independent_checks":[],"energy_controls":[],"uncertain_controls":[],
             "validation_counterexamples":[],"withdrawn_certificates":[]}
    summary["superseded_benchmark"]={"reason":"The initial comparator restored stale reversible bounds. The repaired v2 and the subsequent normalised-indicator tasks still exposed numerical contradictions. Final timings and tasks use explicit linear activity, NumericFocus=3 and IntegralityFocus=1. Earlier matrices remain archived and are excluded from headline comparison.",
        "completed_contexts":[],"incomplete_contexts":[]}
    witness_count=0;run_rows=[];membership_rows=[]
    for path in sorted([*OUT.glob("*.json"),*BENCHMARK.glob("*.json"),*CONDITIONED.glob("*.json"),*LINEAR.glob("*.json")]):
        if path.name.endswith(".progress.json"):continue
        data=load(path)
        if data.get("stage") not in {"controls","robustness","benchmark","tasks"}:continue
        if data["stage"] in {"benchmark","tasks"} and path.parent!=LINEAR:
            summary["superseded_benchmark"]["completed_contexts"].append(str(path.relative_to(REPO)));continue
        frozen=load(REPO/data["frozen_file"])
        case,policy,backend=backend_for(frozen)
        prep=load(REPO/data["minimum_file"])
        if prep.get("witness"):
            result=backend.audit(case,policy,prep["witness"]);witness_count+=1
            if not result["valid"]:
                summary["audit_rejections"].append({"file":data["minimum_file"],"failures":result["failures"]})
                if data["minimum_bracket"]["feasible"]:summary["audit_failures"].append({"file":data["minimum_file"],"kind":"accepted minimum"})
        for run in data["runs"]:
            raw=load(REPO/run["raw_file"])
            for w in raw["witnesses"]:
                result=backend.audit(case,policy,w,k_star=0,slack=run["absolute_ceiling"]);witness_count+=1
                if not result["valid"]:summary["audit_failures"].append({"file":run["raw_file"],"failures":result["failures"]})
            for q in raw["queries"]:
                if "rejected_witness" in q:summary["audit_rejections"].append({"file":run["raw_file"],"status":q["status"]})
            lo,hi=set(run["a_minus"]),set(run["a_plus"])
            if not lo<=hi or bool(run["union_closed"])!=(lo==hi and not run["invalid"]):
                summary["audit_failures"].append({"file":run["raw_file"],"kind":"set invariant"})
            if data["info"].get("truth_union") is not None:
                # An interrupted minimum created a subminimum lower ceiling
                # for q=16. Its analytical truth is the empty union, not the
                # union at the known construction minimum. Raw runs are sound.
                q=data["info"]["truth_k"]
                if run["absolute_ceiling"]>q:raise ValueError("analytical truth for larger slack is not declared")
                truth=set(data["info"]["truth_union"]) if run["absolute_ceiling"]==q else set()
                if not lo<=truth<=hi or run["union_closed"] and lo!=truth:
                    summary["truth_failures"].append(run["raw_file"])
            if data["stage"]=="controls":
                truth={"r","s","u"}|({"q"} if data["context"]=="F4_fba" and run["slack"]==1 else set())
                if not lo<=truth<=hi or run["union_closed"] and lo!=truth:summary["truth_failures"].append(run["raw_file"])
            run_rows.append({"stage":data["stage"],"context":data["context"],"arm":data["info"].get("arm",""),
                "seed":data["seed"],"slack":run["slack"],"ceiling":run["absolute_ceiling"],"target_level":run["target_level"],
                "method":run["method"],"union_closed":run["union_closed"],"family_closed":run["family_closed"],
                "inner_size":len(lo),"outer_size":len(hi),"calls":run["solver_calls"],"native_sec":run["native_sec"],
                "query_wall_sec":run["wall_sec"],"minimum_wall_sec":prep["wall_sec"],
                "construction_sec":data["info"].get("build_sec",0.),"end_to_end_sec":run["wall_sec"]+prep["wall_sec"]+data["info"].get("build_sec",0.),
                "terminal":run["terminal"],"raw_file":run["raw_file"]})
        # Check reported relative bounds using the correct two different targets.
        bracket=data["minimum_bracket"]
        for group in data["relative_bounds"]:
            m=group["slack"];rows=[r for r in data["runs"] if r["slack"]==m and not r["invalid"]]
            computed=enclose_relative_union(combine_runs(rows,bracket["lower"]+m,case.case_id,case.counted),
                combine_runs(rows,bracket["upper"]+m,case.case_id,case.counted),lower=bracket["lower"],upper=bracket["upper"],slack=m)
            if computed!=group:summary["audit_failures"].append({"file":str(path.relative_to(REPO)),"kind":"relative bound"})
        summary["contexts"].append(data)
    # Reading annotations once per context, rather than reloading per reaction,
    # is important for large freezes; the task table is optional derived data.
    summary["witness_records_reaudited"]=witness_count
    robustness={d["context"]:d for d in summary["contexts"] if d["stage"]=="robustness"}
    for arm in ["fba","tfa"]:
        baseline=robustness.get("floor_1e-05_"+arm)
        if not baseline:continue
        for variant in ["presolve","scale100"]:
            other=robustness.get(variant+"_"+arm)
            if not other:continue
            for g in other["relative_bounds"]:
                ref=next(r for r in baseline["relative_bounds"] if r["slack"]==g["slack"])
                comparable=ref["union_closed"] and g["union_closed"] and ref["minimum_lower"]==g["minimum_lower"]
                summary["representation_checks"].append({"arm":arm,"variant":variant,"slack":g["slack"],"both_closed":comparable,
                    "agreement":g["a_minus"]==ref["a_minus"] if comparable else None})
    seeds=defaultdict(list)
    for d in summary["contexts"]:
        if d["stage"]!="benchmark":continue
        for g in d["relative_bounds"]:seeds[(d["case"]["case_id"] if d["info"]["model_id"]!="analytical" else f"q{d['info']['q']}_{d['info']['coupled']}",g["slack"])].append(g)
    for (key,m),rows in seeds.items():
        closed=[r for r in rows if r["union_closed"]]
        summary["seed_agreement"].append({"case":key,"slack":m,"n_closed":len(closed),"n_total":len(rows),
                                         "closed_sets_agree":len({tuple(r["a_minus"]) for r in closed})<=1})
    for path in sorted(OUT.glob("independent_*.json")):
        data=load(path)
        arm=data["context"].rsplit("_",1)[1]
        b=load(REPO/f"results/census/union_thermo/frozen/{'control_toy_control' if data['context'].startswith('F4') else 'core_glucose_all'}_{arm}.json.gz")
        case=case_from_record(b["case"]);policy=NumericalPolicy(**data["policy"]);backend=FrozenUnionBackend(b["problem"],arm=arm)
        for row in data["runs"]:
            raw=load(REPO/row["raw_file"])
            if raw["witness"]:
                audit=backend.audit(case,policy,raw["witness"],k_star=0 if row["absolute_ceiling"] is not None else None,slack=row["absolute_ceiling"] or 0)
                witness_count+=1
                if not audit["valid"]:summary["audit_rejections"].append({"file":row["raw_file"],"failures":audit["failures"]})
                if not audit["valid"] and (row["certified_minimum"] or row["valid_membership"]):summary["audit_failures"].append(row["raw_file"])
            expected=3 if data["context"].startswith("F4") else 34
            decision=(row["objective"]==expected) if row["target"] is None and row["certified_minimum"] else None
            if row["target"] is not None:
                truth=not (arm=="tfa" and row["target"] in {"q","FRD7","FUM","SUCDi"})
                decision=(row["valid_membership"]==truth) if row["valid_membership"] or row["excluded"] else None
            summary["independent_checks"].append({"context":data["context"],**row,"agrees_with_gurobi":decision})
    # An independently accepted counterexample overrides a numerical absence;
    # the raw record is retained verbatim. Never hide it by only auditing the
    # witnesses that the allegedly closed query itself happened to return.
    extras=defaultdict(list);independent_minima={}
    for path in sorted(OUT.glob("validation_*.json")):
        data=load(path)
        if "frozen_file" not in data:continue
        frozen=load(REPO/data["frozen_file"]);case,policy,backend=backend_for(frozen)
        rows=data.get("runs",[data])
        for row in rows:
            raw=load(REPO/row["raw_file"]);w=raw.get("witness")
            valid=False
            if w:
                audit=backend.audit(case,policy,w,k_star=0 if row.get("absolute_ceiling") is not None else None,
                                    slack=row.get("absolute_ceiling") or 0);witness_count+=1;valid=audit["valid"]
                if not valid:summary["audit_rejections"].append({"file":row["raw_file"],"failures":audit["failures"]})
                if not valid and (row.get("certified_minimum") or row.get("valid_membership") or row.get("accepted")):
                    summary["audit_failures"].append(row["raw_file"])
                if valid:extras[case.case_id].append((w,row["raw_file"]))
            if path.name.startswith("validation_scip_"):
                if row["absolute_ceiling"] is None and valid:
                    independent_minima[case.case_id]={"raw_file":row["raw_file"],"bracket":minimum_bracket({
                        "status":"time_limit" if raw["status"]=="timelimit" else raw["status"],
                        "best_bound":raw["best_bound"],"witness":w,"certified":raw["certified_minimum"]},len(case.counted))}
                decision=None;expected=3 if data["context"].startswith("F4") else 34 if data["context"].startswith("core") else None
                if row["absolute_ceiling"] is None:
                    task=next((d for d in summary["contexts"] if d["stage"]=="tasks" and d["context"]==data["context"]),None)
                    if task:expected=task["minimum_bracket"]["upper"]
                    if row["certified_minimum"]:decision=round(row["objective"])==expected
                elif row["target"] is not None:
                    truth=not (data["context"].endswith("tfa") and row["target"] in {"q","FRD7","FUM","SUCDi"})
                    if row["valid_membership"] or row["excluded"]:decision=row["valid_membership"]==truth
                summary["independent_checks"].append({"context":data["context"],**row,"agrees_with_gurobi":decision})
            else:summary["validation_counterexamples"].append(data)
    for d in summary["contexts"]:
        if d["stage"] not in {"tasks","benchmark"}:continue
        positive=extras[d["case"]["case_id"]];J=set(d["case"]["counted"])
        original_gurobi_bracket=dict(d["minimum_bracket"])
        for w,rawfile in positive:
            if len(w["support"])<d["minimum_bracket"]["lower"]:
                summary["withdrawn_certificates"].append({"context":d["context"],"kind":"minimum contradicts independent primal","counterexample":rawfile})
                d["minimum_bracket"]["lower"]=0;d["minimum_bracket"]["upper"]=len(w["support"]);d["minimum_bracket"]["certified"]=False
            for r in d["runs"]:
                if not r["invalid"] and len(w["support"])<=r["absolute_ceiling"] and not set(w["support"])<=set(r["a_plus"]):
                    summary["withdrawn_certificates"].append({"context":d["context"],"raw_file":r["raw_file"],"counterexample":rawfile,"kind":"outer bound contradicts independently audited primal"})
                    r["invalid"]=True;r["union_closed"]=False;r["terminal"]="independent_counterexample"
                    for rr in run_rows:
                        if rr["raw_file"]==r["raw_file"]:rr["union_closed"]=False;rr["terminal"]="independent_counterexample"
        if d["stage"]=="tasks":
            # Two independently feasible counterexamples refute both an outer
            # bound and minimum lower bounds on whole-genome targets under the
            # Gurobi profile. Withhold all its genome negative evidence. Keep
            # separately audited positives and independent SCIP lower bounds.
            original_bracket=original_gurobi_bracket
            independently=independent_minima.get(d["case"]["case_id"])
            d["observed_gurobi_minimum_bracket"]=original_bracket
            if independently:
                d["minimum_bracket"]=independently["bracket"]
                d["independent_minimum_file"]=independently["raw_file"]
            else:
                d["minimum_bracket"]={**original_bracket,"lower":0,"certified":False}
            bracket=d["minimum_bracket"];groups=[]
            points=[(load(REPO/d["minimum_file"]).get("witness"),d["minimum_file"]),*positive]
            for r in d["runs"]:
                points.extend((w,r["raw_file"]) for w in load(REPO/r["raw_file"])["witnesses"])
                r["negative_evidence_withheld"]=True
                for rr in run_rows:
                    if rr["raw_file"]==r["raw_file"]:rr["union_closed"]=False;rr["terminal"]="genome_negative_evidence_withheld"
            if bracket["upper"] is not None:
                for m in d["plan"]["slacks"]:
                    lower=combine_runs([],bracket["lower"]+m,d["case"]["case_id"],d["case"]["counted"])
                    upper=combine_runs([],bracket["upper"]+m,d["case"]["case_id"],d["case"]["counted"])
                    lower["a_minus"]=sorted(set().union(*(set(w["support"]) for w,_ in points if w and w["audit"]["valid"] and len(w["support"])<=bracket["lower"]+m)))
                    groups.append(enclose_relative_union(lower,upper,lower=bracket["lower"],upper=bracket["upper"],slack=m))
            d["relative_bounds"]=groups
            d["certificate_scope"]="Genome Gurobi lower bounds and exclusions withheld; independent SCIP minima and full-audit positive witnesses retained. No closed genome union."
        elif positive:
            bracket=d["minimum_bracket"];groups=[]
            for g in d["relative_bounds"]:
                m=g["slack"];rows=[r for r in d["runs"] if r["slack"]==m and not r["invalid"]]
                lower=combine_runs(rows,bracket["lower"]+m,d["case"]["case_id"],d["case"]["counted"])
                upper=combine_runs(rows,bracket["upper"]+m,d["case"]["case_id"],d["case"]["counted"])
                for w,_ in positive:
                    if len(w["support"])<=bracket["lower"]+m:lower["a_minus"]=sorted(set(lower["a_minus"])|set(w["support"]))
                groups.append(enclose_relative_union(lower,upper,lower=bracket["lower"],upper=bracket["upper"],slack=m))
            d["relative_bounds"]=groups
        if d["stage"]=="tasks":
            frozen=load(REPO/d["frozen_file"])
            for g in d["relative_bounds"]:
                for j in d["case"]["counted"]:
                    membership_rows.append({"context":d["context"],"slack":g["slack"],"reaction":j,"name":frozen["annotations"][j].get("name",""),
                        "status":"witnessed" if j in g["a_minus"] else "excluded" if j not in g["a_plus"] else "unresolved",
                        "minimum_lower":g["minimum_lower"],"minimum_upper":g["minimum_upper"]})
    failed=OUT/"pruning_iML1515_glucose_atp_fba.progress.json"
    if failed.exists():
        d=load(failed);full=load(REPO/d["paired_minima"]["full"]["raw_file"])
        summary["numerical_certificate_failure"]={"counterexample_file":d["paired_minima"]["full"]["raw_file"],
            "support_size":len(full["witness"]["support"]),"audit":full["witness"]["audit"],"claimed_pruned_minimum":d["paired_minima"]["pruned"]["bracket"],
            "claimed_outer_size":d["n_retained"],"scope":"The 12-reaction full-model witness refutes the 18-reaction normalised-indicator outer bound. All negative genome certificates and minimum lower bounds in that phase are withheld."}
    for path in sorted(OUT.glob("energy_*.json")):
        if path.name=="energy_control_protocol.json":continue
        data=load(path);raw=load(REPO/data["raw_file"])
        case,policy,backend=backend_for(load(REPO/data["frozen_file"]))
        for w in raw["witnesses"]:
            witness_count+=1
            if not backend.audit(case,policy,w,k_star=0,slack=0)["valid"]:summary["audit_failures"].append(data["raw_file"])
        summary["energy_controls"].append(data)
    for path in OUT.glob("uncertain_*.json"):
        data=load(path);summary["uncertain_controls"].append(data)
        b=load(OUT/"frozen/controls_F4_fba.json.gz");case,policy,backend=backend_for(b)
        case=replace(case,case_id="F4_withheld")
        for r in data["runs"]:
            raw=load(REPO/r["raw_file"])
            for w in raw["witnesses"]:
                witness_count+=1
                if not backend.audit(case,policy,w,k_star=0,slack=r["absolute_ceiling"])["valid"]:summary["audit_failures"].append(r["raw_file"])
    summary["witness_records_reaudited"]=witness_count
    # Matched-pair descriptive performance: no fabricated times for censoring.
    matched=defaultdict(dict)
    for r in run_rows:
        if r["stage"]=="benchmark":matched[(r["context"],r["slack"],r["ceiling"],r["target_level"])][r["method"]]=r
    pairs=[]
    for (key,m,C,level),methods in matched.items():
        for method in ["expansion","max_coverage","hybrid","reaction_enum","enumeration"]:
            a,b=methods["membership"],methods[method]
            pairs.append({"context":key,"slack":m,"absolute_ceiling":C,"target_level":level,"method":method,"membership_closed":a["union_closed"],
                "method_closed":b["union_closed"],"both_closed":a["union_closed"] and b["union_closed"],
                "wall_ratio_to_membership":b["query_wall_sec"]/a["query_wall_sec"] if a["union_closed"] and b["union_closed"] else None,
                "calls_membership":a["calls"],"calls_method":b["calls"]})
    summary["benchmark_pairs"]=pairs
    summary["benchmark_policy_summary"]={}
    for method in cfg["benchmark"]["methods"]:
        rows=[r for r in run_rows if r["stage"]=="benchmark" and r["method"]==method]
        closed=[r for r in rows if r["union_closed"]]
        ratios=[r["wall_ratio_to_membership"] for r in pairs if r["method"]==method and r["both_closed"]]
        summary["benchmark_policy_summary"][method]={"targets":len(rows),"closed":len(closed),
            "total_calls":sum(r["calls"] for r in rows),"total_query_wall_sec":sum(r["query_wall_sec"] for r in rows),
            "median_ratio_among_pairs_both_closed":statistics.median(ratios) if ratios else None,
            "n_pairs_both_closed":len(ratios)}
    phases=[]
    for path in [OUT/"native_calls.jsonl",OUT/"benchmark_native_calls.jsonl",BENCHMARK/"native_calls.jsonl",
                 CONDITIONED/"tasks_native_calls.jsonl",CONDITIONED/"benchmark_native_calls.jsonl",
                 LINEAR/"tasks_native_calls.jsonl",LINEAR/"benchmark_native_calls.jsonl"]:
        if not path.exists():continue
        ledger=[json.loads(line) for line in path.read_text().splitlines()]
        events=Counter(r["event"] for r in ledger);reserved=[r["call_id"] for r in ledger if r["event"]=="reserved"]
        started=[r["call_id"] for r in ledger if r["event"]=="started"];completed=[r["call_id"] for r in ledger if r["event"]=="completed"]
        phases.append({"file":str(path.relative_to(REPO)),"event_counts":dict(events),"reserved_started_completed_equal":reserved==started==completed,
            "call_cap":next(r["call_cap"] for r in ledger if r["event"]=="phase_open"),
            "native_sec":sum(r.get("runtime_sec",0.) for r in ledger if r["event"]=="completed"),
            "statuses":dict(Counter(r["status"] for r in ledger if r["event"]=="completed")),
            "one_writer_segments":not any(r.get("unclosed_prior_segments",0)>0 for r in ledger if r["event"]=="phase_open")})
    summary["ledger"]={"phases":phases,"reserved_started_completed_equal":all(p["reserved_started_completed_equal"] for p in phases),
        "one_writer_segments":all(p["one_writer_segments"] for p in phases),"total_calls":sum(p["event_counts"].get("reserved",0) for p in phases),
        "native_sec":sum(p["native_sec"] for p in phases)}
    summary["superseded_benchmark"]["incomplete_contexts"]=[str(p.relative_to(REPO)) for p in OUT.glob("benchmark_*.progress.json")]
    summary["numerical_followups"]=[]
    for path in sorted(OUT.glob("numerics_*.json")):
        row=load(path);raw=load(REPO/row["raw_file"]);w=raw["witness"]
        if w:
            frozen=load(REPO/f"results/census/union_thermo/frozen/core_glucose_all_{row['arm']}.json.gz")
            backend=NormalisedActivityBackend(frozen["problem"],arm=row["arm"])
            audit=backend.audit(case_from_record(frozen["case"]),NumericalPolicy(**row["policy"]),w,k_star=0,slack=row["absolute_ceiling"])
            witness_count+=1
            if row["accepted_membership"] and not audit["valid"]:summary["audit_failures"].append(row["raw_file"])
            if not audit["valid"]:summary["audit_rejections"].append({"file":row["raw_file"],"failures":audit["failures"]})
        summary["numerical_followups"].append(row)
    summary["witness_records_reaudited"]=witness_count
    summary["counterexample_diagnostics"]=[]
    native_case=OUT/"counterexample/verification.json"
    if native_case.exists():summary["native_counterexample_verification"]=load(native_case)
    for path in sorted((OUT/"counterexample").glob("*.json")):
        row=load(path)
        if "raw_file" not in row:continue
        raw=load(REPO/row["raw_file"]);w=raw.get("witness")
        if w:
            frozen=load(LINEAR/"frozen/tasks_iML1515_acetate_lysine_fba.json.gz")
            case,policy,backend=backend_for(frozen)
            audit=backend.audit(case,policy,w,k_star=0,slack=39);witness_count+=1
            if row["accepted"] and not audit["valid"]:summary["audit_failures"].append(row["raw_file"])
            if not audit["valid"]:summary["audit_rejections"].append({"file":row["raw_file"],"failures":audit["failures"]})
        summary["counterexample_diagnostics"].append(row)
    summary["witness_records_reaudited"]=witness_count
    changed=[p for p,h in manifest["historical_results_sha256"].items() if not (REPO/p).exists() or hashlib.sha256((REPO/p).read_bytes()).hexdigest()!=h]
    summary["historical_artifacts_changed"]=changed
    summary["source_digests_match"]=all(hashlib.sha256((REPO/p).read_bytes()).hexdigest()==h for p,h in manifest["source_sha256"].items())
    summary["phase_source_checks"]=[]
    for folder in [OUT,BENCHMARK,CONDITIONED,LINEAR]:
        for path in sorted([*folder.glob("*protocol*.json")]):
            obj=load(path);hashes=obj.get("source_sha256",{})
            bad=[p for p,h in hashes.items() if not (REPO/p).exists() or hashlib.sha256((REPO/p).read_bytes()).hexdigest()!=h]
            summary["phase_source_checks"].append({"manifest":str(path.relative_to(REPO)),"n_sources":len(hashes),"changed":bad})
    summary["source_digests_match"] &= not any(r["changed"] for r in summary["phase_source_checks"])
    relocation=load(REPO/"results/census/artifact_relocations.json")["relocations"]
    historical={old:r for old,r in relocation.items() if r["path"].startswith("results/census/")}
    summary["relocated_evidence_verification"]={"files":len(historical),"changed":[r["path"] for r in historical.values()
        if not (REPO/r["path"]).exists() or hashlib.sha256((REPO/r["path"]).read_bytes()).hexdigest()!=r["sha256_before"]]}
    summary["n_runs"]=len(run_rows)
    save(OUT/"summary.json",summary)
    write_table(OUT/"method_comparison.tsv",run_rows)
    write_table(OUT/"task_membership.tsv",membership_rows)
    save(OUT/"verification.json",{k:summary[k] for k in ["witness_records_reaudited","audit_failures","audit_rejections","truth_failures",
        "ledger","historical_artifacts_changed","source_digests_match","representation_checks","seed_agreement",
        "relocated_evidence_verification","phase_source_checks","withdrawn_certificates"]})
    print(json.dumps({k:summary[k] for k in ["n_runs","witness_records_reaudited","audit_failures","truth_failures","historical_artifacts_changed"]},indent=2))


if __name__=="__main__":main()
