#!/usr/bin/env python3
"""C2: bounded three-condition amortization and common native artifact controls.

prepare is solver-free. All native builds/solves occur only in explicit run/worker
commands. Earlier campaigns and engine modules are imported read-only.
"""
from __future__ import annotations
import argparse
import contextlib
import copy
import fcntl
import hashlib
import importlib.util
import itertools
import json
import logging
from pathlib import Path
import random
import resource
import subprocess
import sys
import time
import traceback

ROOT=Path(__file__).resolve().parents[3]
def _in_archive(root, rel):
    """Path of a recorded cohort input. The cohort models, the three cohort model
    lists and the records the cohort policy names come from the data archive,
    unpacked into data/archive/ (data/archive/README.md). Paths recorded in the
    working layout (the folder names they were measured under) are translated
    to this repository's folder names first. Any other path is read as recorded."""
    rel = str(rel)
    for old, new in _RECORDED:
        if rel == old or rel.startswith(old + "/"):
            rel = new + rel[len(old):]
            break
    if rel.startswith(_ARCHIVED) or rel.rstrip("/") + "/" in _ARCHIVED:
        return root / "data/archive" / rel
    return root / rel


_ARCHIVED = ('data/cohort/pilot/', 'data/cohort/original/', 'data/cohort/scale/', 'configs/strata/cohort/pilot/cohort_registry.json', 'configs/strata/cohort/original/cohort_registry.json', 'configs/strata/cohort/scale/cohort_registry.json', 'results/strata/cohort/confirmation/memory_preflight.json', 'results/strata/cohort/query_budget/offline_checks.json', 'results/strata/cohort/query_budget/preflight_attempt_2026-10-19.json', 'results/strata/cohort/scaling/preflight.json')
_RECORDED = (('results/strata/cohort_amortization_v1', 'results/strata/cohort/amortization'), ('results/strata/cohort_query_budget_v1', 'results/strata/cohort/query_budget'), ('results/strata/cohort_confirmation_v1', 'results/strata/cohort/confirmation'), ('configs/strata/cohort_amortization_v1', 'configs/strata/cohort/amortization'), ('configs/strata/cohort_query_budget_v1', 'configs/strata/cohort/query_budget'), ('configs/strata/cohort_confirmation_v1', 'configs/strata/cohort/confirmation'), ('results/strata/cohort_condition_v1', 'results/strata/cohort/conditions'), ('configs/strata/cohort_condition_v1', 'configs/strata/cohort/conditions'), ('results/strata/cohort_original_v1', 'results/strata/cohort/original'), ('configs/strata/cohort_original_v1', 'configs/strata/cohort/original'), ('results/strata/cohort_scaling_v2', 'results/strata/cohort/scaling'), ('configs/strata/cohort_scaling_v2', 'configs/strata/cohort/scaling'), ('results/strata/cohort_pilot_v1', 'results/strata/cohort/pilot'), ('results/strata/cohort_scale_v1', 'results/strata/cohort/scale'), ('configs/strata/cohort_pilot_v1', 'configs/strata/cohort/pilot'), ('configs/strata/cohort_scale_v1', 'configs/strata/cohort/scale'), ('data/strata/cohort_original_v1', 'data/cohort/original'), ('data/strata/cohort_pilot_v1', 'data/cohort/pilot'), ('data/strata/cohort_scale_v1', 'data/cohort/scale'))


HERE=Path(__file__).resolve().parent
CFG=ROOT/'configs/strata/cohort/amortization'
OUT=ROOT/'results/strata/cohort/amortization'
C1DIR=ROOT/'scripts/strata/cohort'
sys.path.insert(0,str(C1DIR))
spec=importlib.util.spec_from_file_location('c2_shared_c1',C1DIR/'conditions.py')
c1=importlib.util.module_from_spec(spec);spec.loader.exec_module(c1)
shared,union_shared=c1.shared,c1.union_shared
NativeLP,PROFILE=c1.NativeLP,c1.PROFILE
sha,write_json,relative=c1.sha,c1.write_json,c1.relative
CONDITIONS=[{'id':'western_anoxic','source_filename':'WesternDietAGORA2.txt','oxygen_lower_bound':None},
 {'id':'high_fiber_anoxic','source_filename':'HighFiberDietAGORA2.txt','oxygen_lower_bound':None},
 {'id':'western_oxic','source_filename':'WesternDietAGORA2.txt','oxygen_lower_bound':-10.0}]
ARMS=[{'framework':f,'strategy':s} for s in ['reconstruct','cache','union'] for f in ['cobra','strata']]+[
 {'framework':'native','strategy':'artifact_members'},{'framework':'native','strategy':'artifact_union'}]


def digest_object(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def condition_bounds(model,condition):
    diet=c1.parse_diet(c1.SOURCE/condition['source_filename'])
    bounds,metadata=c1.condition_bounds(model,diet)
    oxygen=condition['oxygen_lower_bound']
    matches=[i for i,r in enumerate(model['reactions']) if r['id']=='EX_o2(e)']
    assert len(matches)<=1
    metadata['oxygen_override_requested']=oxygen
    metadata['oxygen_override_mapped']=oxygen is not None and bool(matches)
    if oxygen is not None and matches:
        i=matches[0];assert oxygen<=bounds[i][1];bounds[i][0]=oxygen
    metadata['final_oxygen_lower_bound']=bounds[matches[0]][0] if matches else None
    metadata['final_bound_sha256']=digest_object(bounds)
    return bounds,metadata


def verify_policy(policy):
    for path,digest in policy['script_sha256'].items():
        assert sha(_in_archive(ROOT, path))==digest,f'Frozen dependency changed: {path}'
    for item in policy['source_files']:
        assert sha(_in_archive(ROOT, item['path']))==item['sha256'],f'Frozen source changed: {item["path"]}'
    for entry in policy['models']:
        assert sha(_in_archive(ROOT, entry['canonical_path']))==entry['canonical_sha256']


def load_inputs(policy):
    import numpy as np
    models,condition_models,matrices,bounds={}, {}, {}, {}
    for entry in policy['models']:
        name=entry['model_id'];path=_in_archive(ROOT, entry['canonical_path'])
        assert sha(path)==entry['canonical_sha256']
        data=json.loads(path.read_text());models[name]=data
        S=shared.source_matrix(data)[0]
        for condition in policy['conditions']:
            key=(name,condition['id']);b,meta=condition_bounds(data,condition)
            assert meta==policy['condition_mapping'][name][condition['id']]
            bounds[key]=b
            condition_models[key]=dict(data,reactions=[dict(r,lower_bound=lo,upper_bound=hi) for r,(lo,hi) in zip(data['reactions'],b)])
            matrices[key]=(S,np.asarray(b)[:,0],np.asarray(b)[:,1])
    return models,condition_models,matrices,bounds


def prepare():
    CFG.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
    path=CFG/'pilot_policy.json'
    if path.exists():raise RuntimeError('Policy already frozen; preserve campaign version')
    oldpath=c1.CFG/'pilot_policy.json';old=json.loads(oldpath.read_text());c1.verify_policy(old)
    mapping={};distinct={};pairwise={}
    for entry in old['models']:
        data=json.loads((_in_archive(ROOT, entry['canonical_path'])).read_text());name=entry['model_id']
        mapping[name]={};bvalues=[]
        for condition in CONDITIONS:
            b,meta=condition_bounds(data,condition);mapping[name][condition['id']]=meta;bvalues.append(b)
        distinct[name]=len({digest_object(b) for b in bvalues})
        assert bvalues[0]!=bvalues[1] or name=='Methanobrevibacter_ruminantium_M1'
        assert all(a[1]==b[1] for a,b in zip(bvalues[0],bvalues[2]))
        pairwise[name]={CONDITIONS[i]['id']+'__'+CONDITIONS[j]['id']:sum(x!=y for x,y in zip(bvalues[i],bvalues[j])) for i,j in itertools.combinations(range(3),2)}
    names=[e['model_id'] for e in old['models']]
    execution={}
    orders=list(itertools.permutations([c['id'] for c in CONDITIONS]))
    # Screen uses a balanced Latin rotation; confirmation is independently seeded,
    # five of six permutations, explicitly partial rather than fully balanced.
    screen_orders=[orders[0],orders[3],orders[4]]
    for phase,nblocks in [('smoke',1),('screen',3),('confirm',5)]:
        blocks=[]
        for b in range(nblocks):
            seed={'smoke':931100,'screen':931200,'confirm':931300}[phase]+b
            model_order=names.copy();random.Random(seed).shuffle(model_order)
            arms=copy.deepcopy(ARMS);random.Random(seed+100).shuffle(arms)
            conditions=screen_orders[b] if phase=='screen' else orders[b]
            blocks.append({'block':b,'model_order':model_order,'condition_order':conditions,'arms':arms})
        execution[phase]=blocks
    deps=[Path(__file__),HERE/'native_artifacts.py',HERE/'amortization_analysis.py',
          ROOT/'docs/strata/evidence/cohort_amortization_v1/PROTOCOL.md',C1DIR/'conditions.py',C1DIR/'acquire_conditions.py',
          c1.ORIGINAL/'original.py',c1.ORIGINAL/'union_model.py']
    sources=copy.deepcopy(old['source_files'])+[{'path':relative(oldpath),'sha256':sha(oldpath)},
      {'path':old['source_registry'],'sha256':old['source_registry_sha256']}]
    policy={key:old[key] for key in ['models','solver_profile','representation','return_contract','query_budget',
      'growth_fraction','growth_floor_allowance','positive_growth_threshold','nonpositive_growth_policy',
      'source_sink_policy','audit_absolute_tolerance','comparison_absolute_tolerance','cap_absolute_tolerance',
      'condition_units','compute_lock']}
    policy.update({'schema_version':1,'campaign':'cohort_amortization_v1','state':'frozen_before_native_execution',
      'conditions':CONDITIONS,'condition_mapping':mapping,'condition_pairwise_changed_bounds':pairwise,
      'distinct_conditions_per_member':distinct,'requested_member_conditions':25*3,'novel_member_conditions':sum(distinct.values()),
      'source_files':sources,'arms':ARMS,'exclusions':[], 'checkpoints':[1,3],'execution_blocks':execution,
      'ten_condition_gate':{'state':'not_qualified_not_executed','reason':'Only two author-maintained individual-model AGORA2 diets were established; third uses explicitly documented oxygen perturbation. No justified ten-condition panel.'},
      'third_condition_provenance':{'source':'data/media/diets/individual_diet_tutorial.html',
        'embedded_source_lines':[70,71,72], 'operation':"useDiet(WesternDietAGORA2), then EX_o2(e) lower bound=-10 if literal reaction exists",
        'scope':'Transfer the author tutorial oxygen perturbation from its AGORA illustration to unchanged original AGORA2 models; no new uptake routes, renaming, or biological validation.'},
      'memoization':'Each arm memoizes every previously encountered exact member-bound vector plus fixed query policy; copy full returned answers, zero executed timings, charge lookup/copy. No forced repeated solve.',
      'artifact_control':{'producer':'common direct native compact split LP, independent of both framework importers',
        'format':'Gurobi MPS plus coordinate/source-hash sidecar; no basis, solution, or warm state saved',
        'matrix_roundtrip_absolute_tolerance':1e-12,'artifact_preparation':'Once per technical block, source reads, common direct construction, validation, serialization and cleanup measured separately for member and union packages.',
        'reload':'Each native artifact arm starts a fresh process and reloads its package once within the job; retained models serve remaining conditions. Full source coefficient/bound/objective audit remains charged.',
        'first_use':'Derived sum of independently measured artifact preparation and fresh-job elapsed times; explicitly not one enclosing process timer.',
        'memory':'Preparation and reload are separate processes; sequential first-use peak is their maximum, not their sum.'},
      'checkpoint_scope':'Cumulative positions inside a three-condition job; all three condition matrices are prepared upfront. Checkpoint 1 is not a separately timed one-condition service.',
      'timing_boundary':'After imports and frozen-input verification: canonical reads, condition/matrix setup, construction or artifact verification/reload, switching, solves, full net flux/audits, memoization and disposal. Final result-file write excluded. Checkpoints exclude later/final cleanup, which is separately reported; final job total includes cleanup.',
      'resident_scope':'Measured later-condition increments in the same resident job, not identical repeated queries or a pure warm-vs-cold experiment.',
      'order_scope':'Three screening Latin rotations balance condition positions. Five confirmation blocks use five distinct permutations and are partially counterbalanced; within-block every arm receives identical model/condition order.',
      'script_sha256':{relative(p):sha(p) for p in deps}})
    write_json(path,policy)
    write_json(OUT/'qualification.json',{k:policy[k] for k in ['conditions','condition_mapping','condition_pairwise_changed_bounds','distinct_conditions_per_member','requested_member_conditions','novel_member_conditions','ten_condition_gate']})
    print(json.dumps({'policy':relative(path),'sha256':sha(path),'models':25,'conditions':3,'novel_member_conditions':policy['novel_member_conditions'],'screen_trials':24,'confirmation_trials':40}))


def import_numerics(framework):
    import numpy
    import scipy.sparse
    import psutil
    import gurobipy
    if framework=='cobra':
        import cobra
        cobra.Configuration().solver='gurobi'
    elif framework=='strata':
        from stoika.io.json_importer import load_model_from_json
        from stoika.optim.problem_builder import ProblemBuilder
        from stoika.solvers import GurobiInterface


def artifact_prepare(phase,block,limit=None):
    from native_artifacts import prepare_packages
    logging.basicConfig(level=logging.ERROR);import_numerics('native')
    policy=json.loads((CFG/'pilot_policy.json').read_text());verify_policy(policy)
    if limit:policy=copy.deepcopy(policy);policy['models']=policy['models'][:limit]
    destination=OUT/phase/f'artifacts_b{block}'
    assert not destination.exists(),'Refusing to replace native artifacts'
    destination.mkdir(parents=True)
    with open(policy['compute_lock'],'a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        prepare_packages(policy,destination,sha(CFG/'pilot_policy.json'))


def worker(framework,strategy,phase,block,destination,limit=None):
    logging.basicConfig(level=logging.ERROR)
    t=time.perf_counter();import_numerics(framework);imports=time.perf_counter()-t
    import numpy as np
    import psutil
    from native_artifacts import ArtifactLP
    policy=json.loads((CFG/'pilot_policy.json').read_text());verify_policy(policy)
    schedule=policy['execution_blocks'][phase][block]
    if limit:policy=copy.deepcopy(policy);policy['models']=policy['models'][:limit]
    entries={e['model_id']:e for e in policy['models']}
    order=[n for n in schedule['model_order'] if n in entries]
    out={'schema_version':1,'campaign':policy['campaign'],'framework':framework,'strategy':strategy,'phase':phase,
      'block':block,'smoke_limit':limit,'model_order':order,'condition_order':schedule['condition_order'],
      'policy_sha256':sha(CFG/'pilot_policy.json'),'imports_seconds':imports,'environment':shared.environment(),
      'solver_profile':PROFILE,'records':[],'checkpoints':[],'state':'running'}
    with open(policy['compute_lock'],'a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        out['baseline_rss_bytes']=psutil.Process().memory_info().rss
        start=time.perf_counter();cache={};union_lp=None;memo={};lp=None
        try:
            models,condition_models,matrices,bounds=load_inputs(policy)
            out['common_input_and_audit_setup_seconds']=time.perf_counter()-start
            artifacts=None;union=None
            if framework=='native':
                t=time.perf_counter();apath=destination.parent/f'artifacts_b{block}'/'manifest.json'
                artifacts=json.loads(apath.read_text())
                assert artifacts['state']=='completed' and artifacts['policy_sha256']==out['policy_sha256']
                assert set(artifacts['members'])==set(models)
                package=artifacts['union'] if strategy=='artifact_union' else artifacts['member_package']
                out['artifact_manifest_sha256']=sha(apath)
                out['artifact_preparation_seconds']=package['preparation_total_seconds']
                out['artifact_preparation_peak_rss_bytes']=package['process_peak_rss_bytes']
                out['artifact_manifest_load_seconds']=time.perf_counter()-t
            if strategy in ['union','artifact_union']:
                t=time.perf_counter()
                if artifacts:
                    ufile=_in_archive(ROOT, artifacts['union'])['coordinates_path'];assert sha(ufile)==artifacts['union']['coordinates_sha256']
                    union=json.loads(ufile.read_text())
                else:union=union_shared.build_union(models)
                out['union_and_masks_seconds']=time.perf_counter()-t
                if artifacts:union_lp=ArtifactLP(artifacts['union']['artifact'],union['union_model'],policy)
                else:
                    upath=destination.parent/f'{destination.stem}_union.json'
                    t=time.perf_counter();write_json(upath,union['union_model']);out['union_serialization_seconds']=time.perf_counter()-t
                    union_lp=NativeLP(framework,upath,union['union_model'])
                out.update({'union_build_seconds':union_lp.build_seconds,'union_construction_seconds':union_lp.construction_seconds,
                  'union_input_gate_seconds':union_lp.input_gate_seconds,'union_input_gate':union_lp.input_gate,
                  'union_diagnostics':union['diagnostics']})
            out['setup_seconds']=time.perf_counter()-start
            out['rss_after_setup_bytes']=psutil.Process().memory_info().rss
            for pass_id,condition in enumerate(schedule['condition_order']):
                tpass=time.perf_counter()
                for name in order:
                    entry=entries[name];data=models[name];condition_data=condition_models[(name,condition)]
                    tmodel=time.perf_counter();build_s=construction_s=gate_s=0.0
                    memo_key=(name,policy['condition_mapping'][name][condition]['final_bound_sha256'])
                    if memo_key in memo:
                        record=copy.deepcopy(memo[memo_key]);record.update({'pass':pass_id,'condition':condition,'memoized':True,
                          'reused_from_condition':memo[memo_key]['condition'],'build_seconds':0.0,'construction_seconds':0.0,
                          'input_gate_seconds':0.0,'switch_seconds':0.0,'switch_gate':'not_needed_memoized_exact_problem',
                          'reuse_gate':'passed_exact_bound_and_query_policy_identity'})
                        for answer in record['answers']:
                            answer['executed']=False;answer['memoized']=True
                            for field in ['solver_seconds','solve_wall_seconds','checked_answer_seconds','extraction_and_audit_seconds']:
                                if field in answer:answer[field]=0.0
                        record['model_total_seconds']=time.perf_counter()-tmodel;out['records'].append(record);continue
                    if strategy in ['union','artifact_union']:
                        lp=union_lp;member=union['members'][name];mapping=member['reaction_map']
                        member_bounds=np.zeros((len(lp.ids),2))
                        for r,b in zip(data['reactions'],bounds[(name,condition)]):member_bounds[lp.rindex[mapping[r['id']]]]=b
                        growth=member['objective']
                    else:
                        mapping={r['id']:r['id'] for r in data['reactions']};member_bounds=bounds[(name,condition)]
                        growth=[r.get('objective_coefficient',0) for r in data['reactions']]
                        if strategy in ['cache','artifact_members'] and name in cache:lp=cache[name]
                        else:
                            lp=ArtifactLP(artifacts['members'][name],data,policy) if artifacts else NativeLP(framework,_in_archive(ROOT, entry['canonical_path']),data)
                            build_s=lp.build_seconds;construction_s=lp.construction_seconds;gate_s=lp.input_gate_seconds
                            if strategy in ['cache','artifact_members']:cache[name]=lp
                    t=time.perf_counter();lp.switch(member_bounds,growth);switch_s=time.perf_counter()-t
                    answers=c1.evaluate(lp,entry,condition_data,mapping,policy,matrices[(name,condition)])
                    out['records'].append({'pass':pass_id,'condition':condition,'model_id':name,'build_seconds':build_s,
                      'construction_seconds':construction_s,'input_gate_seconds':gate_s,'switch_seconds':switch_s,'memoized':False,
                      'input_gate':lp.input_gate,'switch_gate':lp.switch_gate,'answers':answers,'model_total_seconds':time.perf_counter()-tmodel})
                    memo[memo_key]=out['records'][-1]
                    if strategy=='reconstruct':lp.close();lp=None
                out.setdefault('pass_seconds',[]).append(time.perf_counter()-tpass)
                out.setdefault('rss_after_pass_bytes',[]).append(psutil.Process().memory_info().rss)
                out['checkpoints'].append({'conditions_completed':pass_id+1,'cumulative_seconds':time.perf_counter()-start,
                  'process_peak_rss_bytes':int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)})
            out['cohort_resident_seconds']=time.perf_counter()-start;out['state']='completed'
        except Exception as exc:
            out.update({'state':'failed','error':type(exc).__name__+': '+str(exc),'traceback':traceback.format_exc(),
              'failed_member':locals().get('name'),'failed_condition':locals().get('condition')})
        finally:
            t=time.perf_counter()
            if strategy=='reconstruct' and lp is not None:
                with contextlib.suppress(Exception):lp.close()
            for item in cache.values():
                with contextlib.suppress(Exception):item.close()
            if union_lp is not None:
                with contextlib.suppress(Exception):union_lp.close()
            out['final_cleanup_seconds']=time.perf_counter()-t;out['cohort_total_seconds']=time.perf_counter()-start
            out['process_peak_rss_bytes']=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
    write_json(destination,out)
    print(json.dumps({'file':relative(destination),'state':out['state'],'seconds':out['cohort_total_seconds'],'error':out.get('error')}),flush=True)
    if out['state']!='completed':raise SystemExit(1)


def run(phase):
    policy=json.loads((CFG/'pilot_policy.json').read_text());verify_policy(policy)
    if phase!='smoke':
        previous='smoke' if phase=='screen' else 'screen'
        gate=json.loads((OUT/previous/'analysis'/'parity.json').read_text())
        assert gate['state']=='passed' and gate['policy_sha256']==sha(CFG/'pilot_policy.json'), 'Prior phase qualification required'
    target=OUT/phase;target.mkdir(parents=True,exist_ok=True);manifest=target/'manifest.json'
    if manifest.exists():raise RuntimeError('Refusing to overwrite campaign phase')
    state={'state':'running','phase':phase,'policy_sha256':sha(CFG/'pilot_policy.json'),'trials':[],'artifact_preparations':[]};write_json(manifest,state)
    for block in policy['execution_blocks'][phase]:
        b=block['block'];command=[sys.executable,str(Path(__file__)),'prepare-artifacts','--phase',phase,'--block',str(b)]
        if phase=='smoke':command+=['--limit','4']
        log=target/f'artifacts_b{b}.log'
        with log.open('w') as stream:result=subprocess.run(command,cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT)
        state['artifact_preparations'].append({'block':b,'exit_code':result.returncode,'log':relative(log)});write_json(manifest,state)
        if result.returncode:state['state']='failed';write_json(manifest,state);raise SystemExit(result.returncode)
        for arm in block['arms']:
            name=f"{arm['framework']}__{arm['strategy']}__b{b}";output=target/f'{name}.json'
            assert not output.exists()
            command=[sys.executable,str(Path(__file__)),'worker','--framework',arm['framework'],'--strategy',arm['strategy'],
              '--phase',phase,'--block',str(b),'--destination',str(output)]
            if phase=='smoke':command+=['--limit','4']
            log=target/f'{name}.log'
            with log.open('w') as stream:result=subprocess.run(command,cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT)
            state['trials'].append(dict(arm,block=b,file=relative(output),log=relative(log),exit_code=result.returncode));write_json(manifest,state)
            print(json.dumps(state['trials'][-1]),flush=True)
            if result.returncode:state['state']='failed';write_json(manifest,state);raise SystemExit(result.returncode)
    state['state']='completed';write_json(manifest,state)


def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','prepare-artifacts','worker','run'])
    p.add_argument('--phase',choices=['smoke','screen','confirm'],default='smoke')
    p.add_argument('--framework',choices=['cobra','strata','native']);p.add_argument('--strategy',choices=[a['strategy'] for a in ARMS])
    p.add_argument('--block',type=int,default=0);p.add_argument('--limit',type=int);p.add_argument('--destination',type=Path)
    args=p.parse_args()
    if args.action=='prepare':prepare()
    elif args.action=='prepare-artifacts':artifact_prepare(args.phase,args.block,args.limit)
    elif args.action=='run':run(args.phase)
    else:
        assert {'framework':args.framework,'strategy':args.strategy} in ARMS
        assert args.destination and not args.destination.exists()
        worker(args.framework,args.strategy,args.phase,args.block,args.destination,args.limit)

if __name__=='__main__':main()
