#!/usr/bin/env python
"""Frozen matched comparison, task transfer and modelling sensitivity campaign."""
import argparse
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction
import hashlib
from pathlib import Path
import shutil
import time

from census_ledger import CensusLedger
from census_mixed_exact import audit_point, prepare
from census_process_queries_translation_audit import load, save, operation, solve, qualify_negative
from census_publication_models import add_loopless
from census_reference import Case
from census_rational_smt import digest, rat
from census_zero_elimination import derive

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'results/census/validation_campaign'
CONFIG = REPO / 'configs/census/validation_campaign.json'
SOURCE_NAMES = ['run_validation_campaign.py', 'census_mixed_exact.py', 'census_lpx_union.py',
    'census_validation_worker_translation_audit.py', 'census_process_queries_translation_audit.py', 'census_ledger.py',
    'census_rational_smt.py', 'census_rational_smt_reduced.py', 'census_smt_translation_audit.py',
    'census_zero_elimination.py', 'census_publication_models.py', 'census_reference.py', 'census_union_thermo.py']


def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def freeze(plan):
    qualified = REPO / 'results/census/mixed_validation_qualification_final'
    if not load(qualified / 'verification.json')['qualification_passed']: raise RuntimeError('Backend not qualified')
    OUT.mkdir(parents=True, exist_ok=True)
    if not (OUT / 'proof_tools').exists(): shutil.copytree(qualified / 'proof_tools', OUT / 'proof_tools')
    inputs = {CONFIG, qualified / 'verification.json', qualified / 'protocol.json'}
    inputs |= {REPO / 'scripts/census' / name for name in SOURCE_NAMES}
    inputs |= {p for p in (OUT / 'proof_tools').rglob('*') if p.is_file()}
    parent = REPO / 'results/census/exact_biology_reduced'
    atp_plan_path = REPO / 'configs/census/exact_biology_reduced.json'
    inputs.add(atp_plan_path); atp_plan = load(atp_plan_path)
    annotations_path = REPO / atp_plan['annotation_model']; inputs.add(annotations_path)
    reactions = {r['id']: r for r in load(annotations_path)['reactions']}
    base_pool = {j for j,r in reactions.items() if r.get('subsystem') in atp_plan['candidate_subsystems']}
    base_pool |= set(atp_plan['candidate_extra_reactions'] + atp_plan['candidate_transports'])
    expanded = base_pool | {j for j,r in reactions.items() if r.get('subsystem') in plan['atp_expanded_subsystems']}
    lysine_pool = base_pool | {j for j,r in reactions.items() if r.get('subsystem') in plan['lysine_added_subsystems']}
    lysine_pool |= set(plan['lysine_extra_transports'])
    bundles = {}
    def source(path):
        p = REPO / path; inputs.add(p); return load(p)
    def bundle(name, s, pool=None, unavailable=False, loopless=False):
        original, untightened = deepcopy(s['problem']), deepcopy(s['problem'])
        counted = s['case']['counted']
        if pool is not None and not pool <= set(counted): raise ValueError('Unknown candidate identity')
        for v in untightened['variables']:
            if (pool is not None and v['name'] in counted and v['name'] not in pool) or (unavailable and v['name']=='GLCDpp'):
                if (v['lb'] is not None and v['lb'] > 0) or (v['ub'] is not None and v['ub'] < 0): raise ValueError('Conflicting restriction')
                v['lb'] = v['ub'] = 0.
        untightened['sha256'] = digest({k:v for k,v in untightened.items() if k!='sha256'})
        loopless_reactions = []
        if loopless:
            bounds = {v['name']: (v['lb'],v['ub']) for v in untightened['variables']}
            rxns = {j:(sto,*bounds[j]) for j,(sto,lb,ub) in s['case']['reactions'].items() if bounds[j]!=(0.,0.)}
            c = Case(name, rxns, tuple(j for j in counted if j in rxns), tuple(s['case']['requirement']))
            untightened = add_loopless(untightened,c,s['annotations'])
            loopless_reactions = [j for j in rxns if not s['annotations'][j]['boundary'] and j!=c.requirement[0]]
        reduced, certificate = derive(untightened)
        b = {'context':name,'data':reduced,'untightened_data':untightened,'original_data':original,
             'counted':counted,'pool':sorted(pool) if pool is not None else sorted(counted),
             'annotations':s['annotations'],'case':s['case'], 'zero_certificate':certificate,
             'loopless_reactions':sorted(loopless_reactions), 'unavailable':unavailable,
             'family_scope':'candidate restriction' if pool is not None else 'unrestricted counted universe'}
        dest = OUT/'frozen'/(name+'.json.gz')
        if dest.exists() and load(dest)!=b: raise RuntimeError('Frozen family changed: '+name)
        if not dest.exists():save(dest,b)
        inputs.add(dest);bundles[name]=b
    fba=source('results/census/participation_study/frozen/robustness_floor_1e-06_fba.json.gz')
    tfa=source('results/census/participation_study/frozen/robustness_floor_1e-06_tfa.json.gz')
    bundle('core_fba',fba);bundle('core_tfa',tfa)
    atp=source('results/census/cofactor_union/frozen/native.json.gz')
    atp_tfa=source('results/census/participation_conditioned/frozen/tasks_iML1515_glucose_atp_tfa.json.gz')
    by_name={v['name']:v for v in atp_tfa['problem']['variables']}
    if any(v!=by_name.get(v['name']) for v in atp['problem']['variables']): raise RuntimeError('ATP flux bounds differ between FBA/TFA')
    rows={r['name']:r for r in atp_tfa['problem']['constraints']}
    if any(r!=rows.get(r['name']) for r in atp['problem']['constraints']):raise RuntimeError('ATP FBA rows differ')
    bundle('atp_expanded',atp,expanded);bundle('atp_full',atp)
    lysine=source('results/census/participation_linear/frozen/tasks_iML1515_glucose_lysine_fba.json.gz')
    bundle('lysine_candidate',lysine,lysine_pool);bundle('lysine_full',lysine)
    for context in ['native','glcd_unavailable']:
        bundle('atp_'+context,atp,base_pool,unavailable=context!='native')
        bundle('atp_'+context+'_loopless',atp,base_pool,unavailable=context!='native',loopless=True)
        bundle('atp_'+context+'_tfa',atp_tfa,base_pool,unavailable=context!='native')
        inputs.add(parent/'raw'/(context+'_fixed_seed.json.gz'))
    lysine_seed=REPO/'results/census/participation_study/raw/validation_scip_iML1515_glucose_lysine_fba_minimum.json.gz'
    inputs.add(lysine_seed)
    protocol={'plan':plan,'source_sha256':{str(p.relative_to(REPO)):sha(p) for p in sorted(inputs)},
              'candidate_sizes':{name:len(b['pool']) for name,b in bundles.items()},
              'atp_fba_tfa_native_rows_and_flux_bounds_identical':True}
    dest=OUT/'protocol.json'
    if dest.exists() and load(dest)!=protocol:raise RuntimeError('Frozen validation protocol changed')
    if not dest.exists():save(dest,protocol)
    return protocol


def checked_point(b, point, epsilon, ceiling, unseen=None):
    result=audit_point(b['data'],point,b['counted'],epsilon,ceiling=ceiling,unseen=unseen)
    family=audit_point(b['untightened_data'],point,b['counted'],epsilon,ceiling=ceiling,unseen=unseen)
    projected={v['name']:point[v['name']] for v in b['original_data']['variables']}
    native=audit_point(b['original_data'],projected,b['counted'],epsilon,ceiling=ceiling,unseen=unseen)
    if not all(r['valid'] for r in [result,family,native]):raise RuntimeError('Exact positive does not lift to original rows')
    return {'point':point,'support':result['support'],'audit':result,'untightened_audit':family,'native_audit':native}


def seed(b,plan,ledger,epsilon,ceiling):
    if b['context'].startswith('lysine'):
        key=b['context']+'_rational_seed'
        dest=OUT/'seeds'/(key+'.json.gz')
        if dest.exists():return load(dest)
        old=load(REPO/'results/census/participation_study/raw/validation_scip_iML1515_glucose_lysine_fba_minimum.json.gz')
        support=old['witness']['support']
        if not set(support)<=set(b['pool']):
            report={'witnesses':[],'reason':'Recorded support outside predeclared candidate pool'}
        else:
            spec=prepare(b['data'],b['counted'],epsilon,ceiling=len(support),fixed_support=support)
            r=solve(spec,b['data'],ledger,engine='z3',limit_sec=plan['seed_solver_sec'],key=key,folder=OUT)
            witnesses=[]
            if r.get('point') and r['audit']['valid']:
                witnesses.append(checked_point(b,r['point'],epsilon,len(support)))
            report={'witnesses':witnesses,'spec':spec,'result':r}
        save(dest,report);return report
    if b['context'].endswith('_tfa') or b['context'].endswith('_loopless'):return {'witnesses':[]}
    context='glcd_unavailable' if b['unavailable'] else 'native'
    old=load(REPO/'results/census/exact_biology_reduced/raw'/(context+'_fixed_seed.json.gz'))
    point=old['positives'][0]['point']
    check=audit_point(b['data'],point,b['counted'],epsilon,ceiling=ceiling)
    return {'witnesses':[checked_point(b,point,epsilon,ceiling)] if check['valid'] else [],'legacy_seed_audit':check}


def target(b,plan,ledger,*,key,ceiling,epsilon,method,seed_value=0,initial=None,stage):
    dest=OUT/'targets'/(key+'.json.gz')
    if dest.exists():return load(dest)
    t0=time.perf_counter(); witnesses=[] if initial is None else list(initial.get('witnesses',[]))
    known={j for w in witnesses if len(w['support'])<=ceiling for j in w['support']}
    witnesses=[w for w in witnesses if len(w['support'])<=ceiling]
    possible={v['name'] for v in b['data']['variables'] if v['name'] in b['counted'] and (v['lb'],v['ub'])!=(0.,0.)}
    queries=[];raw_proposed=False;discovery_errors=[]
    if method=='clingo_lpx_brave':
        raw=operation({'kind':'brave','data':b['data'],'counted':b['counted'],'epsilon':epsilon,
                       'ceiling':ceiling,'seed':seed_value},ledger,folder=OUT,key=key+'_brave',limit_sec=plan['discovery_sec'])
        for update in raw.get('updates',[]):
            if update['audit']['valid']:witnesses.append(checked_point(b,update['point'],epsilon,ceiling))
        known={j for w in witnesses for j in w['support']}
        raw_proposed=raw.get('proposed_closed',False);discovery_errors=raw.get('errors',[])
        queries.append({'brave_result':raw})
    else:
        for n in range(plan['max_discovery_queries']):
            unseen=possible-known
            if not unseen:raw_proposed=True;break
            remaining=plan['discovery_sec']-(time.perf_counter()-t0)
            if remaining<=0:break
            spec=prepare(b['data'],b['counted'],epsilon,ceiling=ceiling,unseen=sorted(unseen))
            remaining=plan['discovery_sec']-(time.perf_counter()-t0)
            if remaining<=0:break
            first=solve(spec,b['data'],ledger,engine='z3',limit_sec=min(plan['discovery_query_sec'],remaining),
                        key=key+'_discovery_'+str(n),folder=OUT,seed=seed_value)
            results=[first]
            remaining=plan['discovery_sec']-(time.perf_counter()-t0)
            if first['status'] not in {'sat','unsat'} and remaining>0:
                results.append(solve(spec,b['data'],ledger,engine='cvc5',limit_sec=min(plan['discovery_query_sec'],remaining),
                                     key=key+'_fallback_'+str(n),folder=OUT,seed=seed_value))
            queries.append({'spec':spec,'results':results})
            accepted=[r for r in results if r.get('point') and r['audit']['valid']]
            for r in accepted:
                w=checked_point(b,r['point'],epsilon,ceiling,sorted(unseen));witnesses.append(w);known.update(w['support'])
            if accepted:continue
            if any(r['status']=='unsat' for r in results):raw_proposed=True
            break
    discovery_wall=time.perf_counter()-t0;discovery_inner=sorted(known)
    q0=time.perf_counter();qualification=None
    if possible-known:
        spec=prepare(b['data'],b['counted'],epsilon,ceiling=ceiling,unseen=sorted(possible-known))
        qualification=qualify_negative(spec,b['data'],ledger,folder=OUT,key=key+'_residual',
                    solver_sec=plan['qualification_solver_sec'],checker_sec=plan['checker_sec'],seed=seed_value)
        for r in [qualification['first'],qualification['second']]:
            if r.get('point') and r['audit']['valid']:
                w=checked_point(b,r['point'],epsilon,ceiling,spec['query']['unseen']);witnesses.append(w);known.update(w['support'])
    closed=not (possible-known) or bool(qualification and qualification['qualified_negative'])
    outer=known if closed else possible
    report={'key':key,'stage':stage,'context':b['context'],'method':method,'seed':seed_value,
            'absolute_ceiling':ceiling,'epsilon':epsilon,'candidate_size':len(b['pool']),
            'counted_size':len(b['counted']),'family_scope':b['family_scope'],
            'a_minus':sorted(known),'a_plus':sorted(outer),'union_closed':closed,
            'discovery_a_minus':discovery_inner,'discovery_proposed_closed':raw_proposed,
            'discovery_errors':discovery_errors,'queries':queries,'qualification':qualification,
            'witnesses':witnesses,'discovery_wall_sec':discovery_wall,
            'qualification_wall_sec':time.perf_counter()-q0,'wall_sec':time.perf_counter()-t0,
            'initialization':initial,'family_file':str((OUT/'frozen'/(b['context']+'.json.gz')).relative_to(REPO))}
    save(dest,report)
    print(key, 'inner/outer',len(known),len(outer),'closed',closed,
          'discovery/qualification',round(discovery_wall,2),round(report['qualification_wall_sec'],2),flush=True)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage',required=True,choices=['freeze','comparison','transfer','robustness','all'])
    args=parser.parse_args();plan=load(CONFIG);protocol=freeze(plan)
    if args.stage=='freeze':
        print('Frozen candidate sizes:',protocol['candidate_sizes']);return
    ledger=CensusLedger.open(OUT/'native_calls.jsonl',phase_id=plan['phase_id'],call_cap=plan['call_cap'],wall_cap_sec=plan['wall_cap_sec'])
    try:
        stages=['comparison','transfer','robustness'] if args.stage=='all' else [args.stage]
        for stage in stages:
            if stage=='comparison':
                for context in ['core_fba','core_tfa']:
                    b=load(OUT/'frozen'/(context+'.json.gz'))
                    for ceiling in plan['comparison_ceilings']:
                        for seed_value in plan['comparison_seeds']:
                            methods=['clingo_lpx_brave','census_expansion'] if seed_value%2==0 else ['census_expansion','clingo_lpx_brave']
                            for method in methods:
                                key=f'{context}_C{ceiling}_s{seed_value}_{method}'
                                target(b,plan,ledger,key=key,ceiling=ceiling,epsilon=plan['comparison_epsilon'],
                                       method=method,seed_value=seed_value,stage=stage)
            elif stage=='transfer':
                for context in ['atp_expanded','atp_full','lysine_candidate','lysine_full']:
                    b=load(OUT/'frozen'/(context+'.json.gz'))
                    ceilings=plan['lysine_ceilings'] if context.startswith('lysine') else plan['atp_ceilings']
                    initial=seed(b,plan,ledger,1e-7,max(ceilings))
                    for ceiling in plan['minimum_checks'][context]:
                        key=context+'_minimum_C'+str(ceiling);dest=OUT/'minima'/(key+'.json.gz')
                        if not dest.exists():
                            spec=prepare(b['data'],b['counted'],1e-7,ceiling=ceiling)
                            r=qualify_negative(spec,b['data'],ledger,folder=OUT,key=key,
                                              solver_sec=plan['qualification_solver_sec'],checker_sec=plan['checker_sec'])
                            r.update(context=context,absolute_ceiling=ceiling,family_file=str((OUT/'frozen'/(context+'.json.gz')).relative_to(REPO)))
                            save(dest,r);print(key,'qualified_negative',r['qualified_negative'],flush=True)
                    for ceiling in ceilings:
                        target(b,plan,ledger,key=context+'_C'+str(ceiling),ceiling=ceiling,epsilon=1e-7,
                               method='census_expansion',initial=initial,stage=stage)
            else:
                for layer,epsilons in [('fba',[1e-6]),('loopless',plan['robustness_epsilons']),('tfa',[1e-7])]:
                    for context,ceilings in plan['robustness_ceilings'].items():
                        name='atp_'+context+('' if layer=='fba' else '_'+layer)
                        b=load(OUT/'frozen'/(name+'.json.gz'))
                        for epsilon in epsilons:
                            initial=seed(b,plan,ledger,epsilon,max(ceilings))
                            for ceiling in ceilings:
                                key=name+'_eps'+str(epsilon)+'_C'+str(ceiling)
                                target(b,plan,ledger,key=key,ceiling=ceiling,epsilon=epsilon,
                                       method='census_expansion',initial=initial,stage=stage)
    finally:ledger.close()


if __name__=='__main__':main()
