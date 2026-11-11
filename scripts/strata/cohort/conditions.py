#!/usr/bin/env python3
"""C1: original 25-member cohort under two published nutrient conditions.

Own-framework construction, common native updates/output, no source repair.
Run through python. Frozen inputs and completed trial paths are never replaced.
"""
from __future__ import annotations

import argparse
import contextlib
import copy
import fcntl
import importlib.util
import json
import logging
from pathlib import Path
import random
import resource
import subprocess
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[3]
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


HERE = Path(__file__).resolve().parent
CFG = ROOT / 'configs/strata/cohort/conditions'
OUT = ROOT / 'results/strata/cohort/conditions'
SOURCE = ROOT / 'data/media/diets'
ORIGINAL = ROOT / 'scripts/strata/cohort'
spec = importlib.util.spec_from_file_location('cohort_original_shared', ORIGINAL / 'original.py')
shared = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shared)
uspec = importlib.util.spec_from_file_location('cohort_original_union', ORIGINAL / 'union_model.py')
union_shared = importlib.util.module_from_spec(uspec)
uspec.loader.exec_module(union_shared)
from acquire_conditions import parse_diet

NativeLP, PROFILE = shared.NativeLP, shared.PROFILE
sha, write_json, relative = shared.sha, shared.write_json, shared.relative
CONDITIONS = [('western_anoxic', 'WesternDietAGORA2.txt'),
              ('high_fiber_anoxic', 'HighFiberDietAGORA2.txt')]


def condition_bounds(model, diet):
    """Implements the diet rule of the COBRA Toolbox function useDiet (Heirendt et al.
    2019): every EX_ lower bound is set to the diet's uptake value for that
    exchange, or to zero when the diet does not list it; upper bounds and all
    non-EX_ bounds are kept. Returns the bounds with audit metadata."""
    reactions = model['reactions']
    by_id = {r['id']: r for r in reactions}
    assert len(by_id) == len(reactions)
    bounds, changed = [], []
    for r in reactions:
        lo, hi = float(r['lower_bound']), float(r['upper_bound'])
        if r['id'].startswith('EX_'):
            assert len(r['metabolites']) == 1, 'Non-exchange EX_ identifier'
            assert next(iter(r['metabolites'].values())) == -1.0, 'Unrecognized exchange orientation'
            lo = diet.get(r['id'], 0.0)
        assert lo <= hi, 'Diet/source bound conflict'
        bounds.append([lo, hi])
        if lo != r['lower_bound']:
            changed.append(r['id'])
    nonexchange_imports = [{'reaction':r['id'],'lower_bound':r['lower_bound'],
                           'upper_bound':r['upper_bound'],'metabolites':r['metabolites']}
                          for r in reactions if len(r['metabolites']) == 1
                          and not r['id'].startswith('EX_') and r['lower_bound'] < 0]
    return bounds, {'diet_rows': len(diet), 'applied_rows': len(set(diet) & set(by_id)),
                    'missing_diet_reactions': sorted(set(diet) - set(by_id)),
                    'changed_lower_bounds': len(changed),
                    'open_exchange_uptakes': sum(lo < 0 for r,(lo,hi) in zip(reactions,bounds) if r['id'].startswith('EX_')),
                    'oxygen_uptake': next((lo for r,(lo,hi) in zip(reactions,bounds) if r['id']=='EX_o2(e)'), None),
                    'nonexchange_singleton_negative_bounds': nonexchange_imports}


def load_inputs(policy):
    models, matrices, condition_models, condition_matrices, bounds = {}, {}, {}, {}, {}
    diets = {name:parse_diet(SOURCE / filename) for name,filename in CONDITIONS}
    for e in policy['models']:
        name=e['model_id'];path=_in_archive(ROOT, e['canonical_path'])
        assert sha(path)==e['canonical_sha256'], 'Changed canonical input'
        model=json.loads(path.read_text());models[name]=model
        matrices[name]=shared.source_matrix(model)
        for condition,diet in diets.items():
            b,meta=condition_bounds(model,diet)
            assert meta==policy['condition_mapping'][name][condition]
            bounds[(name,condition)]=b
            conditioned=dict(model, reactions=[dict(r,lower_bound=lo,upper_bound=hi)
                                               for r,(lo,hi) in zip(model['reactions'],b)])
            condition_models[(name,condition)]=conditioned
            # Reuse the immutable source matrix; replace only its bound vectors.
            import numpy as np
            condition_matrices[(name,condition)]=(matrices[name][0],np.asarray(b)[:,0],np.asarray(b)[:,1])
    return models,condition_models,condition_matrices,bounds


def prepare():
    CFG.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
    if (CFG/'pilot_policy.json').exists():
        raise RuntimeError('Policy already frozen; preserve this campaign version.')
    old_path=ROOT/'configs/strata/cohort/original/pilot_policy.json'
    old=json.loads(old_path.read_text())
    assert len(old['models'])==25 and not old['exclusions']
    source_manifest=json.loads((SOURCE/'manifest.json').read_text())
    for item in source_manifest['sources']:
        assert sha(_in_archive(ROOT, item['path']))==item['sha256']
    models={e['model_id']:json.loads((_in_archive(ROOT, e['canonical_path'])).read_text()) for e in old['models']}
    diagnostics={};differences={}
    for name,model in models.items():
        diagnostics[name]={}
        pair=[]
        for cond,filename in CONDITIONS:
            b,meta=condition_bounds(model,parse_diet(SOURCE/filename));pair.append(b)
            diagnostics[name][cond]=meta
        differences[name]=sum(a!=b for a,b in zip(*pair))
    assert sum(v>0 for v in differences.values())==24
    union=union_shared.build_union(models)
    deps=[Path(__file__),HERE/'acquire_conditions.py',ORIGINAL/'original.py',ORIGINAL/'union_model.py']
    order=[]
    arms=[(fw,strategy) for strategy in ['reconstruct','cache','union'] for fw in ['cobra','strata']]
    names=list(models)
    for block in range(3):
        model_order=names.copy();random.Random(290930+block).shuffle(model_order)
        condition_order=[c[0] for c in CONDITIONS]
        if block%2:condition_order.reverse()
        route_order=arms[2*block:]+arms[:2*block]
        if block%2:route_order.reverse()
        order.append({'block':block,'model_order':model_order,'condition_order':condition_order,
                      'arms':[{'framework':f,'strategy':s} for f,s in route_order]})
    policy={'schema_version':1,'campaign':'cohort_condition_v1','state':'frozen_before_solving',
            'source_policy':relative(old_path),'source_policy_sha256':sha(old_path),
            'source_registry':old['source_registry'],'source_registry_sha256':old['source_registry_sha256'],
            'condition_source_manifest':relative(SOURCE/'manifest.json'),
            'condition_source_manifest_sha256':sha(SOURCE/'manifest.json'),
            'source_files':source_manifest['sources'], 'models':old['models'],'exclusions':[],
            'conditions':[{'id':name,'source_filename':filename} for name,filename in CONDITIONS],
            'condition_mapping':diagnostics,'condition_changed_bound_counts':differences,
            'identical_condition_policy':'Memoize exact identical member bounds/objectives in every framework/strategy; retain all requested outcomes and witnesses, charge lookup/copy cost, do not construct or solve again.',
            'novel_member_conditions':len(models)+sum(v>0 for v in differences.values()),
            'query_budget':3,'growth_fraction':0.9,
            'growth_floor_allowance':1e-7,'positive_growth_threshold':1e-6,
            'nonpositive_growth_policy':'Retain qualified growth; do not run selected product objectives when growth <=1e-6. Preserve unavailable exchanges separately.',
            'source_sink_policy':'Preserve all original non-EX_ bounds, including reversible cofactor/lipid/sulfur singleton sinks, as useDiet does. Record their definitions and supply fluxes; no claim of a strictly closed carbon/nutrient medium.',
            'repetitions':3,'passes':2,'execution_blocks':order,
            'solver_profile':PROFILE,'representation':'compact split flux in both frameworks',
            'return_contract':'status, scalar optimum, complete active member net flux and common source-matrix audit',
            'audit_absolute_tolerance':1e-6,'comparison_absolute_tolerance':1e-6,
            'cap_absolute_tolerance':1e-6,
            'timing_boundary':'after imports: includes canonical reads, condition/audit setup, union/masks/serialization, native builds, bound/objective switching, solves, full member flux extraction/audit and native disposal; excludes source acquisition and final result-file writing',
            'compute_lock':'/tmp/strata_pilot_compute.lock','condition_units':'mmol gDW^-1 h^-1',
            'union_diagnostics':union['diagnostics'],
            'script_sha256':{relative(p):sha(p) for p in deps}}
    write_json(CFG/'pilot_policy.json',policy)
    write_json(OUT/'qualification.json',{'conditions':policy['conditions'],'models':diagnostics,'union_diagnostics':union['diagnostics']})
    print(json.dumps({'models':len(models),'conditions':2,'planned_trials':18,
                      'union_reactions':union['diagnostics']['union_reactions'],
                      'mapped_diet_rows_range':[min(v[c]['applied_rows'] for v in diagnostics.values() for c,_ in CONDITIONS),max(v[c]['applied_rows'] for v in diagnostics.values() for c,_ in CONDITIONS)]}))


def evaluate(lp,entry,data,mapping,policy,matrix):
    import gurobipy as gp
    import numpy as np
    indices=[lp.rindex[mapping[r['id']]] for r in data['reactions']]
    growth=np.zeros(len(lp.ids))
    for rid,coefficient in entry['queries'][0]['coefficients'].items():growth[lp.rindex[mapping[rid]]]=coefficient
    lp.floor.RHS=-gp.GRB.INFINITY;lp.gm.update()
    results=[];accepted_growth=None;growth_state='growth_not_qualified'
    S,lower,upper=matrix
    for query in entry['queries']:
        if query['state']!='selected':
            results.append({'query':query['name'],'state':'unavailable','reason':query['reason'],'executed':False});continue
        if query['name']!='growth' and accepted_growth is None:
            results.append({'query':query['name'],'state':'not_run','reason':growth_state,'executed':False});continue
        started=time.perf_counter();c=np.zeros(len(lp.ids))
        for rid,coefficient in query['coefficients'].items():c[lp.rindex[mapping[rid]]]=coefficient
        lp.objective(c)
        t=time.perf_counter();lp.gm.optimize();solve_wall=time.perf_counter()-t
        record={'query':query['name'],'status':int(lp.gm.Status),'solver_seconds':lp.gm.Runtime,'executed':True,
                'solve_wall_seconds':solve_wall,'iterations':lp.gm.IterCount,'state':'no_accepted_solution'}
        if lp.gm.SolCount:
            t=time.perf_counter()
            flux=np.asarray(lp.gm.getAttr('X',[lp.forward[i] for i in indices]))-np.asarray(lp.gm.getAttr('X',[lp.reverse[i] for i in indices]))
            coefficients=c[indices];biomass=float(growth[indices]@flux)
            floor=None if query['name']=='growth' else lp.floor.RHS
            audit={'row_residual':float(np.max(np.abs(S@flux),initial=0)),
                   'bound_violation':float(max(0,np.max(lower-flux,initial=0),np.max(flux-upper,initial=0))),
                   'native_bound_violation_all_columns':lp.gm.BoundVio,
                   'objective_error':abs(float(coefficients@flux)-lp.gm.ObjVal),
                   'growth_floor_violation':0.0 if floor is None else max(0.0,floor-biomass)}
            accepted=lp.gm.Status==gp.GRB.OPTIMAL and max(audit.values())<=policy['audit_absolute_tolerance']
            # Coordinate-box objective ceiling: a cap diagnostic, not a proof of limitation.
            ceiling=float(np.where(coefficients>=0,coefficients*upper,coefficients*lower).sum())
            record.update({'objective':lp.gm.ObjVal,'biomass_value':biomass,'floor':floor,'audit':audit,
                           'returned_flux_count':len(flux),'net_flux_source_reaction_order':flux.tolist(),
                           'objective_box_ceiling':ceiling,'objective_at_box_ceiling':abs(lp.gm.ObjVal-ceiling)<=policy['cap_absolute_tolerance'],
                           'nonexchange_singleton_supply':[
                               {'reaction':r['id'],'flux':float(v),'metabolite_supply':float(v*next(iter(r['metabolites'].values())))}
                               for r,v in zip(data['reactions'],flux)
                               if len(r['metabolites'])==1 and not r['id'].startswith('EX_')
                               and v*next(iter(r['metabolites'].values()))>policy['audit_absolute_tolerance']],
                           'extraction_and_audit_seconds':time.perf_counter()-t,
                           'state':'accepted_optimal' if accepted else 'unqualified_solution'})
            if query['name']=='growth' and accepted:
                if lp.gm.ObjVal>policy['positive_growth_threshold']:
                    accepted_growth=lp.gm.ObjVal
                    lp.floor.RHS=max(0.0,policy['growth_fraction']*accepted_growth-policy['growth_floor_allowance']);lp.gm.update()
                else:growth_state='qualified_nonpositive_growth'
        record['checked_answer_seconds']=time.perf_counter()-started;results.append(record)
    return results


def verify_policy(policy):
    for path,digest in policy['script_sha256'].items():assert sha(_in_archive(ROOT, path))==digest,f'Frozen script changed: {path}'
    assert sha(_in_archive(ROOT, policy['source_policy']))==policy['source_policy_sha256']
    assert sha(_in_archive(ROOT, policy['source_registry']))==policy['source_registry_sha256']
    assert sha(SOURCE/'manifest.json')==policy['condition_source_manifest_sha256']
    for item in policy['source_files']:assert sha(_in_archive(ROOT, item['path']))==item['sha256']


def worker(framework,strategy,block,destination,limit=None):
    logging.basicConfig(level=logging.ERROR)
    t=time.perf_counter()
    import numpy as np
    import psutil
    import gurobipy
    if framework=='cobra':
        import cobra
        cobra.Configuration().solver='gurobi'
    else:
        from stoika.io.json_importer import load_model_from_json
        from stoika.optim.problem_builder import ProblemBuilder
        from stoika.solvers import GurobiInterface
    imports=time.perf_counter()-t
    policy=json.loads((CFG/'pilot_policy.json').read_text());verify_policy(policy)
    schedule=policy['execution_blocks'][block]
    if limit:
        policy=copy.deepcopy(policy);policy['models']=policy['models'][:limit]
    entries={e['model_id']:e for e in policy['models']}
    model_order=[n for n in schedule['model_order'] if n in entries]
    out={'schema_version':1,'campaign':policy['campaign'],'framework':framework,'strategy':strategy,
         'block':block,'query_budget':3,'smoke_limit':limit,'model_order':model_order,
         'condition_order':schedule['condition_order'],'policy_sha256':sha(CFG/'pilot_policy.json'),
         'imports_seconds':imports,'environment':shared.environment(),'records':[],
         'state':'running','solver_profile':PROFILE}
    with open(policy['compute_lock'],'a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        out['baseline_rss_bytes']=psutil.Process().memory_info().rss
        start=time.perf_counter();cache={};union_lp=None;memo={}
        try:
            models,condition_models,matrices,bounds=load_inputs(policy)
            out['common_input_and_audit_setup_seconds']=time.perf_counter()-start
            union=None
            if strategy=='union':
                t=time.perf_counter();union=union_shared.build_union(models)
                out['union_and_masks_seconds']=time.perf_counter()-t
                upath=destination.parent/f'{destination.stem}_union.json'
                t=time.perf_counter();write_json(upath,union['union_model'])
                out['union_serialization_seconds']=time.perf_counter()-t
                union_lp=NativeLP(framework,upath,union['union_model'])
                out['union_build_seconds']=union_lp.build_seconds
                out['union_construction_seconds']=union_lp.construction_seconds
                out['union_input_gate_seconds']=union_lp.input_gate_seconds
                out['union_input_gate']=union_lp.input_gate
                out['union_diagnostics']={k:union['diagnostics'][k] for k in ['member_count','union_reactions','union_metabolites','union_nonzeros']}
            out['setup_seconds']=time.perf_counter()-start
            out['rss_after_setup_bytes']=psutil.Process().memory_info().rss
            for pass_id,condition in enumerate(schedule['condition_order']):
                tpass=time.perf_counter()
                for name in model_order:
                    entry=entries[name];data=models[name];condition_data=condition_models[(name,condition)]
                    tmodel=time.perf_counter();build_s=construction_s=gate_s=0.0
                    if name in memo and bounds[(name,condition)]==memo[name]['bounds']:
                        record=copy.deepcopy(memo[name]['record'])
                        record.update({'pass':pass_id,'condition':condition,'memoized':True,
                            'reused_from_condition':memo[name]['record']['condition'],
                            'build_seconds':0.0,'construction_seconds':0.0,'input_gate_seconds':0.0,'switch_seconds':0.0,
                            'switch_gate':'not_needed_memoized_exact_problem','reuse_gate':'passed_exact_condition_bounds_identity'})
                        for answer in record['answers']:
                            answer['executed']=False;answer['memoized']=True
                            for field in ['solver_seconds','solve_wall_seconds','checked_answer_seconds','extraction_and_audit_seconds']:
                                if field in answer:answer[field]=0.0
                        record['model_total_seconds']=time.perf_counter()-tmodel
                        out['records'].append(record)
                        continue
                    if strategy=='union':
                        lp=union_lp;member=union['members'][name];mapping=member['reaction_map']
                        member_bounds=np.zeros((len(lp.ids),2))
                        for r,b in zip(data['reactions'],bounds[(name,condition)]):member_bounds[lp.rindex[mapping[r['id']]]]=b
                        growth=member['objective']
                    else:
                        mapping={r['id']:r['id'] for r in data['reactions']}
                        member_bounds=bounds[(name,condition)]
                        growth=[r.get('objective_coefficient',0) for r in data['reactions']]
                        if strategy=='cache' and name in cache:lp=cache[name]
                        else:
                            lp=NativeLP(framework,_in_archive(ROOT, entry['canonical_path']),data)
                            build_s=lp.build_seconds;construction_s=lp.construction_seconds;gate_s=lp.input_gate_seconds
                            if strategy=='cache':cache[name]=lp
                    t=time.perf_counter();lp.switch(member_bounds,growth);switch_s=time.perf_counter()-t
                    answers=evaluate(lp,entry,condition_data,mapping,policy,matrices[(name,condition)])
                    out['records'].append({'pass':pass_id,'condition':condition,'model_id':name,'build_seconds':build_s,'memoized':False,
                        'construction_seconds':construction_s,'input_gate_seconds':gate_s,'switch_seconds':switch_s,
                        'input_gate':lp.input_gate,'switch_gate':lp.switch_gate,'answers':answers,
                        'model_total_seconds':time.perf_counter()-tmodel})
                    memo[name]={'bounds':bounds[(name,condition)],'record':out['records'][-1]}
                    if strategy=='reconstruct':lp.close();del lp
                out.setdefault('pass_seconds',[]).append(time.perf_counter()-tpass)
                out.setdefault('rss_after_pass_bytes',[]).append(psutil.Process().memory_info().rss)
            out['cohort_resident_seconds']=time.perf_counter()-start
            out['process_peak_rss_bytes']=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
            out['state']='completed'
        except Exception as exc:
            out.update({'state':'failed','error':type(exc).__name__+': '+str(exc),'traceback':traceback.format_exc(),
                        'failed_member':locals().get('name'),'failed_condition':locals().get('condition')})
        finally:
            t=time.perf_counter()
            for lp in cache.values():
                with contextlib.suppress(Exception):lp.close()
            if union_lp is not None:
                with contextlib.suppress(Exception):union_lp.close()
            out['final_cleanup_seconds']=time.perf_counter()-t
            out['cohort_total_seconds']=time.perf_counter()-start
    write_json(destination,out)
    print(json.dumps({'file':relative(destination),'state':out['state'],'seconds':out['cohort_total_seconds'],'error':out.get('error')}),flush=True)
    if out['state']!='completed':raise SystemExit(1)


def run(smoke=False):
    policy=json.loads((CFG/'pilot_policy.json').read_text());verify_policy(policy)
    target=OUT/('smoke' if smoke else 'raw');target.mkdir(parents=True,exist_ok=True)
    manifest=target/'manifest.json'
    if manifest.exists():raise RuntimeError('Campaign output already exists; preserve it.')
    state={'state':'running','policy_sha256':sha(CFG/'pilot_policy.json'),'trials':[]}
    write_json(manifest,state)
    for block in policy['execution_blocks'][:1 if smoke else 3]:
        for arm in block['arms']:
            name=f"{arm['framework']}__{arm['strategy']}__b{block['block']}"
            output=target/f'{name}.json'
            command=[sys.executable,str(Path(__file__)),'worker','--framework',arm['framework'],'--strategy',arm['strategy'],
                     '--block',str(block['block']),'--destination',str(output)]
            if smoke:command+=['--limit','4']
            if output.exists():raise RuntimeError('Refusing to overwrite a trial')
            log=target/f'{name}.log'
            with log.open('w') as stream:result=subprocess.run(command,cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT)
            state['trials'].append({'framework':arm['framework'],'strategy':arm['strategy'],'block':block['block'],
                                    'file':relative(output),'log':relative(log),'exit_code':result.returncode})
            write_json(manifest,state)
            print(json.dumps(state['trials'][-1]),flush=True)
            if result.returncode:
                state['state']='failed';write_json(manifest,state)
                raise SystemExit(result.returncode)
    state['state']='completed';write_json(manifest,state)


def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run','worker'])
    p.add_argument('--smoke',action='store_true');p.add_argument('--framework',choices=['cobra','strata'])
    p.add_argument('--strategy',choices=['reconstruct','cache','union']);p.add_argument('--block',type=int,default=0)
    p.add_argument('--destination',type=Path);p.add_argument('--limit',type=int)
    a=p.parse_args()
    if a.action=='prepare':prepare()
    elif a.action=='run':run(a.smoke)
    else:
        assert a.destination and not a.destination.exists()
        worker(a.framework,a.strategy,a.block,a.destination,a.limit)


if __name__=='__main__':main()
