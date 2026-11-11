#!/usr/bin/env python
"""Solver-free reanalysis of the matched, transfer and sensitivity campaign."""
from collections import Counter
from fractions import Fraction
import csv
import hashlib
from pathlib import Path

from census_mixed_exact import audit_point, prepare
from census_process_queries_translation_audit import load, save
from census_rational_smt import negative_qualified
from census_smt_audit_fast import audit as audit_smt
from census_zero_elimination import replay
from census_participation_bounds import lost_participants

REPO=Path(__file__).resolve().parents[2]


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

OUT=REPO/'results/census/validation_campaign'
SETUP=['mixed_validation_qualification_20261005','lpx_reverse_diagnostic_20261005',
       'lpx_scalar_diagnostic_20261005','lpx_coordinate_diagnostic_20261005',
       'lpx_activity_diagnostic_20261005','lpx_relation_diagnostic_20261005',
       'mixed_validation_qualification_v3_20261005']


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def ledger(p):
    rows=[__import__('json').loads(line) for line in (p/'native_calls.jsonl').read_text().splitlines()]
    events=Counter(r['event'] for r in rows)
    reserved={r['call_id'] for r in rows if r['event']=='reserved'}
    started={r['call_id'] for r in rows if r['event']=='started'}
    completed={r['call_id'] for r in rows if r['event']=='completed'}
    final=[r for r in rows if r['event']=='completed']
    return {'phase':p.name,'reserved_operations':len(reserved),
            'complete':reserved==started==completed and events['phase_open']==events['phase_close'],
            'native_solver_api_calls':sum(r.get('native_api_started',False) for r in final),
            'external_proof_checks':sum(r['kind']=='proof_check' for r in final),
            'pre_api_attempts':sum(r['kind'] in {'smt','brave'} and not r.get('native_api_started',False) for r in final),
            'deadline_kills':sum(r.get('killed_at_deadline',False) for r in final),
            'statuses':dict(Counter(r['status'] for r in final)),
            'runtime_sec':sum(r.get('runtime_sec',0) for r in final)}


def proof(report,folder):
    first,second,check=report['first'],report['second'],report['proof_check']
    if not negative_qualified(first,second,check or {}):raise ValueError('Unqualified negative was promoted')
    p=folder/second['proof_file'];smt=folder/second['smt_file']
    if sha(p)!=check['proof_sha256'] or sha(smt)!=second['smt_sha256']:raise ValueError('Changed proof or reference')
    if '(reference "'+smt.name+'" census_ref_normalize)' not in p.read_text():raise ValueError('Missing proof reference')
    log=(folder/check['log_file']).read_text()
    if check['returncode']!=0 or not log.strip().endswith('correct') or 'incomplete' in log:raise ValueError('Incomplete refutation check')


def lift(b,point,epsilon,ceiling,unseen=None):
    for name in ['data','untightened_data','original_data']:
        d=b[name];x={v['name']:point[v['name']] for v in d['variables']}
        a=audit_point(d,x,b['counted'],epsilon,ceiling=ceiling,unseen=unseen)
        if not a['valid']:raise ValueError('Invalid full point: '+name+str(a['failures'][:3]))
    return sorted(j for j in b['counted'] if Fraction(point[j]))


def main():
    errors=[];changes=[];ledgers=[];translations=points=negative_count=0
    for phase in SETUP+[OUT.name]:
        folder=REPO/'results/census'/census_folder(phase)
        protocol=load(folder/'protocol.json')
        for name,expected in protocol['source_sha256'].items():
            if not (REPO/name).is_file() or sha(REPO/name)!=expected:changes.append(name)
        r=ledger(folder);ledgers.append(r)
        if not r['complete']:errors.append('Incomplete ledger: '+phase)
        for request_path in sorted((folder/'requests').glob('*.json.gz')):
            req=load(request_path);key=req['key'];result_path=folder/'raw'/(key+'_worker.json.gz')
            if not result_path.exists():errors.append('Missing terminal worker result: '+key);continue
            result=load(result_path)
            if req['kind']=='smt':
                spec=req['spec'];q=spec['query']
                rebuilt=prepare(req['data'],q['counted'],Fraction(q['epsilon']),ceiling=q['ceiling'],unseen=q['unseen'],fixed_support=q['fixed_support'])
                if rebuilt!=spec:errors.append('Changed neutral query: '+key)
                if result.get('smt_file'):
                    path=folder/result['smt_file']
                    if sha(path)!=result['smt_sha256']:errors.append('Changed SMT export: '+key)
                    audit_smt(spec,path.read_text());translations+=1
                elif (folder/'artifacts'/(key+'_'+req['engine']+'.smt2')).exists():
                    audit_smt(spec,(folder/'artifacts'/(key+'_'+req['engine']+'.smt2')).read_text());translations+=1
                if result.get('point'):
                    a=audit_point(req['data'],result['point'],q['counted'],Fraction(q['epsilon']),ceiling=q['ceiling'],unseen=q['unseen'],fixed_support=q['fixed_support'])
                    if not a['valid'] or a!=result['audit']:errors.append('Invalid retained point: '+key)
                    points+=1
            else:
                for row in result.get('updates',[]):
                    a=audit_point(req['data'],row['point'],req['counted'],req['epsilon'],ceiling=req['ceiling'])
                    if a!=row['audit']:errors.append('Changed ASP point audit: '+key)
                    # Representation diagnostics intentionally cannot map renamed
                    # symbols; retain rejected points without promoting them.
                    if a['valid']:points+=1
    bundles={p.stem.removesuffix('.json'):load(p) for p in (OUT/'frozen').glob('*.json.gz')}
    for name,b in bundles.items():
        if replay(b['untightened_data'],b['zero_certificate'])!=b['data']:errors.append('Invalid exact zero replay: '+name)
    rows=[];costs=[]
    for p in sorted((OUT/'targets').glob('*.json.gz')):
        r=load(p);b=load(REPO/r['family_file']);known=set()
        for w in r['witnesses']:
            support=lift(b,w['point'],r['epsilon'],r['absolute_ceiling'])
            if support!=w['support']:errors.append('Changed witness support: '+r['key'])
            known.update(support)
        if sorted(known)!=r['a_minus']:errors.append('Inner union not reconstructed: '+r['key'])
        possible={v['name'] for v in b['data']['variables'] if v['name'] in b['counted'] and (v['lb'],v['ub'])!=(0.,0.)}
        q=r['qualification']
        excluded=bool(q and q['qualified_negative'])
        if excluded:
            proof(q,OUT);negative_count+=1
            covered=set(q['spec']['query']['unseen'])
            if not possible-known<=covered or covered & set(r['discovery_a_minus']):errors.append('Residual coverage mismatch: '+r['key'])
        closed=not (possible-known) or excluded
        if closed!=r['union_closed'] or r['a_plus']!=sorted(known if closed else possible):errors.append('Outer union not reconstructed: '+r['key'])
        rows.append({k:r[k] for k in ['key','stage','context','method','seed','absolute_ceiling','epsilon','candidate_size','counted_size','family_scope','a_minus','a_plus','union_closed','discovery_a_minus','discovery_proposed_closed','discovery_errors','discovery_wall_sec','qualification_wall_sec','wall_sec']})
        rows[-1].update(inner_size=len(known),outer_size=len(r['a_plus']),raw_file=str(p.relative_to(REPO)))
        costs.append({k:rows[-1][k] for k in ['key','stage','method','context','absolute_ceiling','inner_size','outer_size','union_closed','discovery_proposed_closed','discovery_wall_sec','qualification_wall_sec','wall_sec']})
    minima=[]
    for p in sorted((OUT/'minima').glob('*.json.gz')):
        r=load(p)
        if r['qualified_negative']:proof(r,OUT);negative_count+=1
        minima.append({'context':r['context'],'tested_ceiling':r['absolute_ceiling'],'qualified_negative':r['qualified_negative'],
                       'first_status':r['first']['status'],'second_status':r['second']['status'],'raw_file':str(p.relative_to(REPO))})
    comparisons=[]
    for context in ['core_fba','core_tfa']:
        for ceiling in [34,37]:
            for seed in [0,1]:
                pair=[r for r in rows if r['stage']=='comparison' and r['context']==context and r['absolute_ceiling']==ceiling and r['seed']==seed]
                if len(pair)!=2:errors.append('Missing matched pair: '+str((context,ceiling,seed)));continue
                a,b=pair
                if set(a['a_minus'])-set(b['a_plus']) or set(b['a_minus'])-set(a['a_plus']):errors.append('Contradictory matched bounds')
                comparisons.append({'context':context,'absolute_ceiling':ceiling,'seed':seed,'both_qualified_closed':a['union_closed'] and b['union_closed'],
                                    'same_closed_union':a['a_minus']==b['a_minus'] if a['union_closed'] and b['union_closed'] else None})
    differences=[]
    for layer in ['','_loopless','_tfa']:
        for eps in [1e-7,1e-6]:
            a=next((r for r in rows if r['context']=='atp_native'+layer and r['absolute_ceiling']==15 and r['epsilon']==eps),None)
            b=next((r for r in rows if r['context']=='atp_glcd_unavailable'+layer and r['absolute_ceiling']==15 and r['epsilon']==eps),None)
            if a and b:
                bound=lost_participants(a['a_minus'],a['a_plus'],b['a_minus'],b['a_plus'])
                differences.append({'layer':layer or 'fba','epsilon':eps,'absolute_ceiling':15,'certain_lost':bound['inner'],'possible_lost':bound['outer'],
                                    'lost_inner_size':len(bound['inner']),'lost_outer_size':len(bound['outer'])})
    policies={m:{'targets':sum(r['stage']=='comparison' and r['method']==m for r in rows),
                 'discovery_proposed_closed':sum(r['stage']=='comparison' and r['method']==m and r['discovery_proposed_closed'] for r in rows),
                 'qualified_closed':sum(r['stage']=='comparison' and r['method']==m and r['union_closed'] for r in rows),
                 'total_discovery_sec':sum(r['discovery_wall_sec'] for r in rows if r['stage']=='comparison' and r['method']==m),
                 'total_qualification_sec':sum(r['qualification_wall_sec'] for r in rows if r['stage']=='comparison' and r['method']==m)}
              for m in ['clingo_lpx_brave','census_expansion']}
    if len(rows)!=36 or len(minima)!=5:errors.append('Predeclared campaign targets are missing')
    qualification=load(REPO/'results/census/mixed_validation_qualification_final/verification.json')
    if not qualification['qualification_passed']:errors.append('Backend qualification failed')
    summary={'errors':errors,'source_changes':sorted(set(changes)),'qualification_passed':not errors and not changes,
             'targets':rows,'n_target_runs':len(rows),'matched_pairs':comparisons,'comparison_summary':policies,
             'minimum_checks':minima,'context_difference_bounds':differences,'ledgers':ledgers,
             'reserved_operations':sum(r['reserved_operations'] for r in ledgers),
             'native_solver_api_calls':sum(r['native_solver_api_calls'] for r in ledgers),
             'external_proof_checks':sum(r['external_proof_checks'] for r in ledgers),
             'pre_api_attempts':sum(r['pre_api_attempts'] for r in ledgers),
             'exact_points_checked':points,'exported_smt_queries_checked':translations,'promoted_scientific_negatives':negative_count,
             'known_failed_setup_controls':load(REPO/'results/census/mixed_validation_qualification/verification.json')['failed_controls'],
             'solver_library_required_for_reanalysis':False,
             'scope':'Exact frozen binary-rational models; CPC checks relative to the pinned calculus. Candidate and unrestricted families distinguished. Seed repetitions are computational, not biological replicates.'}
    save(OUT/'summary.json',summary)
    with (OUT/'targets.tsv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(costs[0]),delimiter='\t');writer.writeheader();writer.writerows(costs)
    print('targets',len(rows),'errors',errors,'source_changes',changes,'scientific_negatives',negative_count)
    if errors or changes:raise RuntimeError('Validation reanalysis failed')


if __name__=='__main__':main()
