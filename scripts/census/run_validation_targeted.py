#!/usr/bin/env python
"""Focused, separately frozen qualification and physical witness validation."""
import argparse
from copy import deepcopy
from fractions import Fraction
import hashlib
from pathlib import Path
import shutil

from census_boolean_cardinality import prepare
from census_ledger import CensusLedger
from census_mixed_exact import audit_point
from census_process_queries import load, save, solve, qualify_negative
from census_rational_smt import digest, rat
from census_zero_elimination import derive

REPO=Path(__file__).resolve().parents[2]
OUT=REPO/'results/census/validation_targeted'
PARENT=REPO/'results/census/validation_campaign'
CONFIG=REPO/'configs/census/validation_targeted.json'


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def freeze(plan):
    qualified=REPO/'results/census/boolean_validation_qualification'
    if not load(qualified/'verification.json')['qualification_passed']:raise RuntimeError('Boolean backend not qualified')
    OUT.mkdir(parents=True,exist_ok=True)
    if not (OUT/'proof_tools').exists():shutil.copytree(qualified/'proof_tools',OUT/'proof_tools')
    inputs={CONFIG,qualified/'protocol.json',qualified/'verification.json',PARENT/'protocol.json'}
    inputs|={REPO/'scripts/census'/name for name in ['run_validation_targeted.py','census_boolean_cardinality.py',
        'census_mixed_exact.py','census_process_queries.py','census_validation_worker.py','census_smt_audit_fast.py',
        'census_lpx_union.py','census_rational_smt.py','census_rational_smt_reduced.py','census_zero_elimination.py','census_ledger.py']}
    inputs|={p for p in (OUT/'proof_tools').rglob('*') if p.is_file()}
    for p in (PARENT/'frozen').glob('*.json.gz'):inputs.add(p)
    inputs.add(PARENT/'targets/core_fba_C34_s0_census_expansion.json.gz')
    inputs.add(REPO/'results/census/participation_study/raw/robustness_floor_1e-06_tfa_minimum.json.gz')
    parent_exact=REPO/'results/census/exact_biology_reduced'
    for context in ['native','glcd_unavailable']:
        inputs.add(parent_exact/'raw'/(context+'_fixed_seed.json.gz'))
    inputs.add(parent_exact/'native_C10.json')
    for p in (parent_exact/'raw').glob('glcd_unavailable_C1[56]_unseen_*.json.gz'):inputs.add(p)
    inputs.add(REPO/'results/census/exact_summary/summary.json')
    protocol={'plan':plan,'source_sha256':{str(p.relative_to(REPO)):sha(p) for p in sorted(inputs)}}
    p=OUT/'protocol.json'
    if p.exists() and load(p)!=protocol:raise RuntimeError('Frozen targeted sources changed')
    if not p.exists():save(p,protocol)


def check(b,point,epsilon,ceiling,unseen=None):
    audits={}
    for label in ['data','untightened_data','original_data']:
        data=b[label];p={v['name']:point[v['name']] for v in data['variables']}
        audits[label]=audit_point(data,p,b['counted'],epsilon,ceiling=ceiling,unseen=unseen)
    if not all(a['valid'] for a in audits.values()):raise RuntimeError('Positive fails the unconditioned family')
    return {'point':point,'support':audits['data']['support'],'audits':audits}


def query(b,plan,ledger,*,key,ceiling,epsilon,unseen=None,counted=None,data=None,conditioned=False):
    dest=OUT/'queries'/(key+'.json.gz')
    if dest.exists():return load(dest)
    d=b['data'] if data is None else data;J=b['counted'] if counted is None else counted
    spec=prepare(d,J,epsilon,ceiling=ceiling,unseen=unseen)
    first=solve(spec,d,ledger,engine='z3',limit_sec=plan['witness_solver_sec'] if conditioned else plan['solver_sec'],key=key,folder=OUT)
    second=checked=None
    if first['status']!='sat' or not first['audit']['valid']:
        second=solve(spec,d,ledger,engine='cvc5',limit_sec=plan['solver_sec'],key=key,folder=OUT)
        if first['status']==second['status']=='unsat' and second.get('proof_file'):
            from census_rational_smt import check_proof
            checked=check_proof(second,ledger,folder=OUT,key=key,limit_sec=plan['checker_sec'])
    from census_rational_smt import negative_qualified
    qualified=bool(second and checked and negative_qualified(first,second,checked))
    positives=[]
    for r in [first]+([second] if second else []):
        if r.get('point') and r['audit']['valid']:
            # Base-only diagnostics carry no activity restriction; use their
            # own counted universe to avoid promoting a non-parsimonious point.
            if counted==[]:
                positives.append({'point':r['point'],'support':[],'audits':{'data':r['audit']}})
            else:positives.append(check(b,r['point'],epsilon,ceiling,unseen))
    report={'key':key,'context':b['context'],'spec':spec,'data':d,'first':first,'second':second,
            'proof_check':checked,'qualified_negative':qualified,'conditioned':conditioned,
            'negative_scope':'conditioned subfamily only' if conditioned else 'declared queried family',
            'positives':positives,'family_file':str((PARENT/'frozen'/(b['context']+'.json.gz')).relative_to(REPO))}
    save(dest,report)
    print(key,first['status'],second['status'] if second else '-', 'positive',len(positives),'qualified_negative',qualified,flush=True)
    return report


def fix_bounds(data,values):
    d=deepcopy(data);replaced=[]
    for v in d['variables']:
        if v['name'] not in values:continue
        q=Fraction(values[v['name']])
        if (v['lb'] is not None and q<rat(v['lb'])) or (v['ub'] is not None and q>rat(v['ub'])):
            raise ValueError('Conditioning contradicts a native bound: '+v['name'])
        v['lb']=v['ub']=0. if q==0 else 1. if q==1 else str(q)
        replaced.append(v['name'])
    d['sha256']=digest({k:v for k,v in d.items() if k!='sha256'})
    reduced,certificate=derive(d)
    return reduced,{'fixed_variables':sorted(replaced),'untightened_data':d,'zero_certificate':certificate}


def supports():
    folder=REPO/'results/census/exact_biology_reduced/raw'
    rows=[('native_C10',load(folder/'native_fixed_seed.json.gz')['positives'][0],10,'native')]
    seen_native={tuple(rows[0][1]['support'])}
    for positive in load(folder.parent/'native_C10.json')['witnesses']:
        support=tuple(positive['support'])
        if support not in seen_native:
            rows.append(('native_C10_'+str(len(seen_native)),positive,10,'native'));seen_native.add(support)
    candidates=[load(folder/'glcd_unavailable_fixed_seed.json.gz')]
    candidates += [load(p) for p in sorted(folder.glob('glcd_unavailable_C15_unseen_*.json.gz'))]
    seen=set()
    for report in candidates:
        for positive in report['positives']:
            support=tuple(positive['support'])
            if support not in seen:
                rows.append(('blocked_C15_'+str(len(seen)),positive,15,'glcd_unavailable'));seen.add(support)
    for p in sorted(folder.glob('glcd_unavailable_C16_unseen_*.json.gz')):
        for positive in load(p)['positives']:
            if {'EDD','EDA'}<=set(positive['support']):
                rows.append(('blocked_ED_C16',positive,16,'glcd_unavailable'))
                return rows
    raise RuntimeError('Predeclared EDD/EDA point missing')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage',choices=['qualification','conditioning','all'],required=True)
    args=parser.parse_args();plan=load(CONFIG);freeze(plan)
    ledger=CensusLedger.open(OUT/'native_calls.jsonl',phase_id=plan['phase_id'],call_cap=plan['call_cap'],wall_cap_sec=plan['wall_cap_sec'])
    try:
        if args.stage in {'qualification','all'}:
            b=load(PARENT/'frozen/core_fba.json.gz')
            old=load(PARENT/'targets/core_fba_C34_s0_census_expansion.json.gz')
            unseen=sorted(set(b['counted'])-set(old['a_minus']))
            query(b,plan,ledger,key='core_fba_C34_residual',ceiling=34,epsilon=1e-6,unseen=unseen)
            for context in ['core_fba','core_tfa']:
                b=load(PARENT/'frozen'/(context+'.json.gz'))
                for j in plan['core_membership_reactions']:
                    query(b,plan,ledger,key=context+'_C37_'+j,ceiling=37,epsilon=1e-6,unseen=[j])
            for context,ceilings in {**plan['atp_minimum_checks'],**plan['lysine_minimum_checks']}.items():
                b=load(PARENT/'frozen'/(context+'.json.gz'))
                for ceiling in ceilings:query(b,plan,ledger,key=context+'_minimum_C'+str(ceiling),ceiling=ceiling,epsilon=1e-7)
        if args.stage in {'conditioning','all'}:
            b=load(PARENT/'frozen/core_tfa.json.gz')
            query(b,plan,ledger,key='core_tfa_base_only',ceiling=None,epsilon=1e-6,counted=[])
            old=load(REPO/'results/census/participation_study/raw/robustness_floor_1e-06_tfa_minimum.json.gz')['witness']
            binary={v['name']:str(round(old['base_primals'][v['name']])) for v in b['data']['variables'] if v['type']=='binary'}
            if any(abs(old['base_primals'][j]-int(value))>1e-8 for j,value in binary.items()):raise ValueError('Recorded auxiliary state is not integral')
            try:d,certificate=fix_bounds(b['data'],binary)
            except ValueError as error:
                save(OUT/'conditioning/core_tfa_recorded_binary_state_ineligible.json',{'reason':str(error),'context':b['context']})
            else:
                query(b,plan,ledger,key='core_tfa_recorded_binary_state_C34',ceiling=34,epsilon=1e-6,data=d,conditioned=True)
                save(OUT/'conditioning/core_tfa_recorded_binary_state.json.gz',certificate)
            for label,positive,ceiling,context in supports():
                physical={j:Fraction(value) for j,value in positive['point'].items()}
                for layer in ['loopless','tfa']:
                    b=load(PARENT/'frozen'/('atp_'+context+'_'+layer+'.json.gz'))
                    values={j:str(value) for j,value in physical.items()}
                    for v in b['data']['variables']:
                        j=v['name']
                        if layer=='loopless' and j.startswith(('LL_f_','LL_b_')):
                            q=physical[j[5:]]
                            values[j]=str(int(q>0 if j.startswith('LL_f_') else q<0))
                        elif layer=='tfa':
                            if j.startswith(('F_','R_')) and j[2:] in physical:
                                q=physical[j[2:]];values[j]=str(max(q,0) if j.startswith('F_') else max(-q,0))
                            elif j.startswith(('FU_','BU_')) and j[3:] in physical:
                                q=physical[j[3:]];values[j]=str(int(q>0 if j.startswith('FU_') else q<0))
                    try:d,certificate=fix_bounds(b['data'],values)
                    except ValueError as error:
                        save(OUT/'conditioning'/(label+'_'+layer+'_ineligible.json'),{'reason':str(error),'context':b['context']})
                        continue
                    for epsilon in plan['conditioning_epsilons']:
                        if any(abs(physical[j])<rat(epsilon) for j in b['counted'] if physical[j]):
                            save(OUT/'conditioning'/(label+'_'+layer+'_eps'+str(epsilon)+'_ineligible.json'),{'reason':'Recorded nonzero flux below the new activity floor'});continue
                        key=label+'_'+layer+'_eps'+str(epsilon)
                        query(b,plan,ledger,key=key,ceiling=ceiling,epsilon=epsilon,data=d,conditioned=True)
                    save(OUT/'conditioning'/(label+'_'+layer+'.json.gz'),certificate)
    finally:ledger.close()


if __name__=='__main__':main()
