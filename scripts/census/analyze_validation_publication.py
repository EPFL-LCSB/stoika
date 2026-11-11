#!/usr/bin/env python
"""Reconstruct the validation evidence, including checked family projections.

Uses only the standard library. A conditioned refutation never excludes its
unconditioned family. Old absences are inherited only after a literal exact
projection of every bound and row into the parent family has been checked.
"""
from collections import Counter
from fractions import Fraction
import csv
from pathlib import Path

from analyze_validation_campaign import ledger, proof, sha, lift
from census_boolean_cardinality import prepare
from census_mixed_exact import audit_point
from census_process_queries import load, save
from census_rational_smt import rat, digest
from census_smt_audit_fast import audit as audit_smt
from census_zero_elimination import replay

REPO=Path(__file__).resolve().parents[2]
OUT=REPO/'results/census/validation_summary'
CAMPAIGN=REPO/'results/census/validation_campaign'
TARGETED=REPO/'results/census/validation_targeted'
BOOLEAN=REPO/'results/census/boolean_validation_qualification'
OLD=REPO/'results/census/exact_biology_reduced'
EXTENSION=REPO/'results/census/exact_proof_extension'


def projection(child,parent):
    """Sufficient, exact syntactic entailment for the physical projection."""
    old,new=parent['untightened_data'],child['untightened_data']
    variables={v['name']:v for v in new['variables']}
    errors=[]
    for v in old['variables']:
        w=variables.get(v['name'])
        if w is None or w['type']!=v['type']:
            errors.append('Missing/changed projected variable: '+v['name']);continue
        if v['lb'] is not None and (w['lb'] is None or rat(w['lb'])<rat(v['lb'])):
            errors.append('Weaker lower bound: '+v['name'])
        if v['ub'] is not None and (w['ub'] is None or rat(w['ub'])>rat(v['ub'])):
            errors.append('Weaker upper bound: '+v['name'])
    rows={r['name']:r for r in new['constraints']}
    for r in old['constraints']:
        w=rows.get(r['name'])
        if w is None or w['expression']!=r['expression']:
            errors.append('Missing/changed projected row: '+r['name']);continue
        for bound in ['lb','ub']:
            if r[bound] is not None and (w[bound] is None or
                (rat(w[bound])<rat(r[bound]) if bound=='lb' else rat(w[bound])>rat(r[bound]))):
                errors.append('Weaker row bound: '+r['name']+'/'+bound)
    if sorted(child['counted'])!=sorted(parent['counted']):errors.append('Changed counted universe')
    if old.get('indicators'):errors.append('Parent indicators require additional entailment checks')
    if replay(parent['untightened_data'],parent['zero_certificate'])!=parent['data']:
        errors.append('Parent zero certificate failed')
    if errors:raise ValueError('Family projection failed: '+str(errors[:10]))
    return {'valid':True,'physical_variables_checked':len(old['variables']),
            'native_rows_checked':len(old['constraints']),'counted_identities_checked':len(child['counted']),
            'parent_family_sha256':digest(old),'child_family_sha256':digest(new),
            'scope':'Literal bound dominance and identical linear expressions; child auxiliary variables are projected away.'}


def old_negative(path):
    r=load(path);folder=OLD
    if not r['qualified_negative']:
        e=load(EXTENSION/(r['key']+'.json'))
        if e['query_sha256']!=r['spec']['sha256'] or not e['qualified_negative']:
            raise ValueError('Unqualified parent exclusion')
        r={**r,'qualified_negative':True,'proof_check':e['proof_check']};folder=EXTENSION
    proof(r,folder)
    return {'raw_file':str(path.relative_to(REPO)),'key':r['key'],
            'query_sha256':r['spec']['sha256'],'proof_phase':folder.name,
            'proof_file':str((folder/r['second']['proof_file']).relative_to(REPO)),
            'proof_sha256':r['proof_check']['proof_sha256'],'query':r['spec']['query']}


def parent_outer(context,ceiling,parent_summary):
    row=next(r for r in parent_summary['targets'] if r['context']==context and r['absolute_ceiling']==ceiling)
    outer=set(row['participants'])|set(row['unresolved'])
    if row['closed'] and not row['empty_family']:
        raw=load(OLD/(context+'_C'+str(ceiling)+'.json'))
        last=raw['queries'][-1]
        certificate=old_negative(REPO/last['raw_file'])
        parent=load(OLD/'frozen'/(context+'.json.gz'))
        q=certificate['query']
        if q['counted']!=sorted(parent['counted']) or q['ceiling']!=ceiling or q['fixed_support'] is not None:
            raise ValueError('Parent residual changes the target')
        for positive in raw['witnesses']:
            point={v['name']:positive['point'][v['name']] for v in parent['untightened_data']['variables']}
            a=audit_point(parent['untightened_data'],point,parent['counted'],Fraction(q['epsilon']),ceiling=ceiling)
            if not a['valid']:raise ValueError('Parent residual union lacks valid witnesses')
        variables={v['name']:v for v in parent['data']['variables']}
        possible={j for j in parent['counted'] if (variables[j]['lb'],variables[j]['ub'])!=(0.,0.)}
        if possible-outer != set(q['unseen']):raise ValueError('Parent exclusion coverage changed')
        return outer,certificate
    return outer,{'basis':'Replayed parent native bounds; no residual exclusion is inherited'}


def main():
    base=load(CAMPAIGN/'summary.json');parent=load(REPO/'results/census/exact_summary/summary.json')
    if not base['qualification_passed'] or not parent['qualification_passed']:raise ValueError('Parent analysis failed')
    errors=[];changes=[];ledgers=[];translations=points=0
    for folder in [BOOLEAN,TARGETED]:
        for name,expected in load(folder/'protocol.json')['source_sha256'].items():
            if not (REPO/name).is_file() or sha(REPO/name)!=expected:changes.append(name)
        r=ledger(folder);ledgers.append(r)
        if not r['complete']:errors.append('Incomplete ledger: '+folder.name)
        for p in sorted((folder/'requests').glob('*.json.gz')):
            req=load(p);key=req['key'];result=load(folder/'raw'/(key+'_worker.json.gz'))
            if req['kind']!='smt':
                for update in result.get('updates',[]):
                    a=audit_point(req['data'],update['point'],req['counted'],req['epsilon'],ceiling=req['ceiling'])
                    if a!=update['audit'] or not a['valid']:errors.append('Invalid qualified brave control point: '+key)
                    points+=1
                continue
            spec=req['spec'];q=spec['query']
            rebuilt=prepare(req['data'],q['counted'],Fraction(q['epsilon']),ceiling=q['ceiling'],unseen=q['unseen'],fixed_support=q['fixed_support'])
            if rebuilt!=spec:errors.append('Changed Boolean query: '+key)
            exported=folder/result['smt_file'] if result.get('smt_file') else folder/'artifacts'/(key+'_'+req['engine']+'.smt2')
            if exported.exists():
                audit_smt(spec,exported.read_text());translations+=1
                if result.get('smt_sha256') and sha(exported)!=result['smt_sha256']:errors.append('Changed SMT export: '+key)
            if result.get('point'):
                a=audit_point(req['data'],result['point'],q['counted'],Fraction(q['epsilon']),ceiling=q['ceiling'],unseen=q['unseen'],fixed_support=q['fixed_support'])
                if not a['valid'] or a!=result['audit']:errors.append('Invalid exact point: '+key)
                points+=1
    qualification=load(BOOLEAN/'verification.json')
    if not qualification['qualification_passed'] or not qualification['weakened_reference_rejected']:
        errors.append('Boolean qualification failed')
    for p in BOOLEAN.glob('*.json'):
        r=load(p)
        if r.get('qualified_negative'):proof(r,BOOLEAN)
    conditioning={}
    for p in sorted((TARGETED/'conditioning').glob('*.json.gz')):
        r=load(p)
        replayed=replay(r['untightened_data'],r['zero_certificate'])
        conditioning[p.stem.removesuffix('.json')]=(r,replayed)
    queries=[];qualified_bio=[]
    for p in sorted((TARGETED/'queries').glob('*.json.gz')):
        r=load(p);spec=r['spec'];q=spec['query'];b=load(REPO/r['family_file'])
        if prepare(r['data'],q['counted'],Fraction(q['epsilon']),ceiling=q['ceiling'],unseen=q['unseen'],fixed_support=q['fixed_support'])!=spec:
            errors.append('Changed report specification: '+r['key'])
        if r['conditioned']:
            certificate_key='core_tfa_recorded_binary_state' if r['key']=='core_tfa_recorded_binary_state_C34' else r['key'].split('_eps')[0]
            certificate,replayed=conditioning[certificate_key]
            if replayed!=r['data']:errors.append('Conditioning does not replay: '+r['key'])
            oldvars={v['name']:v for v in b['data']['variables']}
            d=certificate['untightened_data']
            if d['constraints']!=b['data']['constraints'] or d.get('indicators',[])!=b['data'].get('indicators',[]):
                errors.append('Conditioning changed a native row: '+r['key'])
            for v in d['variables']:
                w=oldvars[v['name']]
                if v['name'] not in certificate['fixed_variables']:
                    if v!=w:errors.append('Unexpected conditioned variable: '+v['name'])
                elif v['lb']!=v['ub'] or (w['lb'] is not None and rat(v['lb'])<rat(w['lb'])) or (w['ub'] is not None and rat(v['ub'])>rat(w['ub'])):
                    errors.append('Conditioning did not restrict a native bound: '+v['name'])
        if r['qualified_negative']:
            proof(r,TARGETED);qualified_bio.append(r['key'])
        for positive in r['positives']:
            point=positive['point']
            a=audit_point(r['data'],point,q['counted'],Fraction(q['epsilon']),ceiling=q['ceiling'],unseen=q['unseen'],fixed_support=q['fixed_support'])
            if not a['valid']:errors.append('Conditioned positive not valid: '+r['key'])
            if not q['counted']:
                for name in ['untightened_data','original_data']:
                    d=b[name];x={v['name']:point[v['name']] for v in d['variables']}
                    if not audit_point(d,x,[],Fraction(q['epsilon']))['valid']:errors.append('Base-only point fails original family')
            elif lift(b,point,Fraction(q['epsilon']),q['ceiling'],q['unseen'])!=positive['support']:
                errors.append('Positive does not lift: '+r['key'])
        row={'key':r['key'],'context':r['context'],'conditioned':r['conditioned'],'ceiling':q['ceiling'],
             'epsilon':q['epsilon'],'unseen':q['unseen'],'first_status':r['first']['status'],
             'second_status':r['second']['status'] if r['second'] else None,
             'qualified_negative':r['qualified_negative'],'negative_scope':r['negative_scope'],
             'n_positive_points':len(r['positives']),'support_sizes':[len(w['support']) for w in r['positives']],
             'raw_file':str(p.relative_to(REPO)),
             'process_and_check_sec':sum(s.get('process_wall_sec',0) for s in [r['first'],r['second']] if s)+(r['proof_check']['wall_sec'] if r['proof_check'] else 0),
             'proof_bytes':(TARGETED/r['second']['proof_file']).stat().st_size if r['second'] and r['second'].get('proof_file') else 0}
        queries.append(row)
    robust=[];projections={}
    for context in ['native','glcd_unavailable']:
        p=load(OLD/'frozen'/(context+'.json.gz'))
        minimum=max(r['lower'] for r in parent['minima'] if r['context']==context)
        # Native minimum 10 is certified at C9. The blocked lower bound 14
        # uses the separately completed checker pass at C13.
        minpath=next(path for path in (OLD/'raw').glob(context+'_min_*.json.gz') if load(path)['spec']['query']['ceiling']==minimum-1)
        min_certificate=old_negative(minpath)
        for layer,epsilons in [('fba',[1e-6]),('loopless',[1e-7,1e-6]),('tfa',[1e-7,1e-6])]:
            name='atp_'+context+('' if layer=='fba' else '_'+layer)
            b=load(CAMPAIGN/'frozen'/(name+'.json.gz'));projections[name]=projection(b,p)
            ceilings=[10,15] if context=='native' else [15,16]
            for epsilon in epsilons:
                if rat(epsilon)<Fraction(min_certificate['query']['epsilon']):raise ValueError('Floor weakens parent projection')
                for ceiling in ceilings:
                    outer,certificate=parent_outer(context,ceiling,parent)
                    witnesses=[]
                    share_blocked_tfa=context=='native' and layer=='tfa'
                    contexts={name,'atp_glcd_unavailable_tfa'} if share_blocked_tfa else {name}
                    if layer=='fba':
                        parent_contexts=['native','glcd_unavailable'] if context=='native' else ['glcd_unavailable']
                        contexts={'atp_'+arm+suffix for arm in parent_contexts for suffix in ['', '_loopless','_tfa']}
                    for r in base['targets']:
                        if r['context'] in contexts:
                            witnesses+=load(REPO/r['raw_file'])['witnesses']
                    for r in queries:
                        if r['context'] in contexts and r['ceiling'] is not None:
                            witnesses+=load(REPO/r['raw_file'])['positives']
                    known=set();eligible=[]
                    for w in witnesses:
                        d=b['untightened_data'];point={v['name']:w['point'][v['name']] for v in d['variables']}
                        a=audit_point(d,point,b['counted'],epsilon,ceiling=ceiling)
                        if not a['valid']:continue
                        lift(b,w['point'],epsilon,ceiling)
                        known.update(a['support']);eligible.append(len(a['support']))
                    if known-outer:errors.append('Inherited absence contradicts a new point: '+name)
                    robust.append({'context':context,'layer':layer,'epsilon':epsilon,'ceiling':ceiling,
                                   'inner_size':len(known),'outer_size':len(outer),'union_closed':known==outer,
                                   'participants':sorted(known),'unresolved':sorted(outer-known),
                                   'minimum_lower':minimum,'feasible_minimum_upper':min(eligible) if eligible else None,
                                   'minimum_closed':bool(eligible and min(eligible)==minimum),
                                   'parent_minimum_certificate':min_certificate,'parent_union_certificate':certificate,
                                   'projection_context':name,
                                   'basis':'Exact witnesses in child family and inherited parent exclusions after checked family projection. Additional witnesses pooled only after an exact audit at this floor and ceiling.'})
    followup_core=[]
    residual=next(r for r in queries if r['key']=='core_fba_C34_residual')
    reference=load(CAMPAIGN/'targets/core_fba_C34_s0_census_expansion.json.gz')
    core_bundle=load(CAMPAIGN/'frozen/core_fba.json.gz')
    inner=set(reference['a_minus'])
    for w in load(REPO/residual['raw_file'])['positives']:inner.update(w['support'])
    outer=set(reference['a_plus'])
    if residual['qualified_negative']:
        if outer-inner!=set(residual['unseen']):errors.append('Core residual does not cover unknown participants')
        outer=inner
    followup_core.append({'context':'core_fba','ceiling':34,'epsilon':1e-6,'inner_size':len(inner),'outer_size':len(outer),
                          'union_closed':inner==outer,'participants':sorted(inner),'unresolved':sorted(outer-inner),
                          'basis':'Separate Boolean-counter follow-up; not substituted into the original matched comparison'})
    ineligible=[{'raw_file':str(p.relative_to(REPO)),**load(p)} for p in sorted((TARGETED/'conditioning').glob('*ineligible.json'))]
    aggregate_transfer=[];transfer_minima=[]
    for context in ['atp_expanded','atp_full','lysine_candidate','lysine_full']:
        b=load(CAMPAIGN/'frozen'/(context+'.json.gz'))
        task_contexts={'lysine_candidate','lysine_full'} if context.startswith('lysine') else {'atp_expanded','atp_full'}
        allwitnesses=[]
        for r in base['targets']:
            if r['context'] in task_contexts:allwitnesses+=load(REPO/r['raw_file'])['witnesses']
        for r in queries:
            if r['context'] in task_contexts and not r['conditioned']:
                allwitnesses+=load(REPO/r['raw_file'])['positives']
        supports=[]
        for w in allwitnesses:
            a=audit_point(b['data'],w['point'],b['counted'],1e-7)
            if a['valid']:
                lift(b,w['point'],1e-7,len(a['support']));supports.append(a['support'])
        lower=0
        for r in base['minimum_checks']:
            if r['context']==context and r['qualified_negative']:lower=max(lower,r['tested_ceiling']+1)
        for r in queries:
            if r['context']==context and '_minimum_C' in r['key'] and r['qualified_negative'] and not r['conditioned']:
                lower=max(lower,r['ceiling']+1)
        upper=min(map(len,supports)) if supports else None
        if upper is not None and lower>upper:errors.append('Contradictory transfer minimum bounds: '+context)
        transfer_minima.append({'context':context,'qualified_minimum_lower':lower,'feasible_minimum_upper':upper,
                                'minimum_closed':upper==lower if upper is not None else False,
                                'basis':'All compatible full-row points reaudited in this family; unqualified statuses never increase the lower bound.'})
        for original in [r for r in base['targets'] if r['stage']=='transfer' and r['context']==context]:
            known=set().union(*(set(s) for s in supports if len(s)<=original['absolute_ceiling']))
            outer=set(original['a_plus'])
            if known-outer:errors.append('Aggregate transfer contradicts an exclusion: '+original['key'])
            aggregate_transfer.append({**original,'a_minus':sorted(known),'a_plus':sorted(outer),
                                       'inner_size':len(known),'outer_size':len(outer),'union_closed':known==outer,
                                       'original_campaign_inner_size':original['inner_size'],
                                       'basis':'Separate focused results and compatible task points pooled after exact audit. Does not alter the original campaign or its timing comparison.'})
    core_base=load(TARGETED/'queries/core_tfa_base_only.json.gz')
    core_feasibility=[]
    core_bundle=load(CAMPAIGN/'frozen/core_tfa.json.gz')
    for w in core_base['positives']:
        a=audit_point(core_bundle['data'],w['point'],core_bundle['counted'],1e-6)
        if a['valid']:
            lift(core_bundle,w['point'],1e-6,len(a['support']))
            core_feasibility.append({'activity_floor':1e-6,'support_size':len(a['support']),
                                     'support':a['support'],'audit':a,
                                     'basis':'Independent counted-universe audit of the saved base-only point; supplies a feasible upper bound only'})
    allledgers=base['ledgers']+ledgers
    summary={'qualification_passed':not errors and not changes,'errors':errors,'source_changes':sorted(set(changes)),
             'matched_comparison':base['comparison_summary'],'matched_target_runs':16,'campaign_target_runs':36,
             'transfer_targets':[r for r in base['targets'] if r['stage']=='transfer'],
             'aggregate_transfer_targets':aggregate_transfer,'transfer_minimum_bounds':transfer_minima,
             'targeted_queries':queries,'n_targeted_queries':len(queries),'qualified_targeted_negatives':qualified_bio,
             'conditioned_negative_count':sum(r['qualified_negative'] and r['conditioned'] for r in queries),
             'unconditioned_negative_count':sum(r['qualified_negative'] and not r['conditioned'] for r in queries),
             'family_projections':projections,'robustness_targets':robust,'core_followup':followup_core,
             'core_tfa_counted_feasibility':core_feasibility,
             'ineligible_conditionings':ineligible,'ledgers':allledgers,
             'reserved_operations':sum(r['reserved_operations'] for r in allledgers),
             'native_solver_api_calls':sum(r['native_solver_api_calls'] for r in allledgers),
             'external_proof_checks':sum(r['external_proof_checks'] for r in allledgers),
             'pre_api_attempts':sum(r['pre_api_attempts'] for r in allledgers),
             'deadline_kills':sum(r['deadline_kills'] for r in allledgers),
             'exported_smt_queries_checked':base['exported_smt_queries_checked']+translations,
             'exact_points_checked':base['exact_points_checked']+points,
             'all_ledgers_closed':all(r['complete'] for r in allledgers),
             'solver_library_required_for_reanalysis':False,
             'scope':'A bounded validation study, not physiological evidence or a universal speed claim. Failed setup, deadlines and conditioned refutations are retained. Exclusions are relative to exact frozen binary-rational coefficients and the pinned CPC calculus.'}
    OUT.mkdir(exist_ok=True);save(OUT/'summary.json',summary)
    with (OUT/'targeted_queries.tsv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(queries[0]),delimiter='\t');writer.writeheader();writer.writerows(queries)
    print('targeted',len(queries),'robustness',len(robust),'errors',errors,'source_changes',changes)
    if errors or changes:raise RuntimeError('Validation-publication reanalysis failed')


if __name__=='__main__':main()
