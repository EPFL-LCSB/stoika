#!/usr/bin/env python3
"""Offline C2 input/parity/witness qualification and descriptive timing analysis."""
from __future__ import annotations
import argparse
from collections import Counter,defaultdict
import csv
import io
import json
from pathlib import Path
import statistics as stats
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import run_pilot as R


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


def describe(values):
    return {'median':stats.median(values),'min':min(values),'max':max(values),'n':len(values)}


def csv_write(path,rows):
    if not rows:return
    stream=io.StringIO();writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    path.write_text(stream.getvalue())


def analyze(phase,report=False):
    import numpy as np
    policy_path=R.CFG/'pilot_policy.json';policy=json.loads(policy_path.read_text());R.verify_policy(policy)
    target=R.OUT/phase;out=target/'analysis';out.mkdir(exist_ok=True)
    manifest_path=target/'manifest.json';manifest=json.loads(manifest_path.read_text())
    assert manifest['state']=='completed','No partial-campaign scientific analysis'
    policy_hash=R.sha(policy_path);assert manifest['policy_sha256']==policy_hash
    expected={(a['framework'],a['strategy'],b['block']) for b in policy['execution_blocks'][phase] for a in b['arms']}
    observed=[(a['framework'],a['strategy'],a['block']) for a in manifest['trials']]
    assert len(observed)==len(set(observed)) and set(observed)==expected,'Incomplete/duplicated arm-block grid'
    if phase=='smoke':policy['models']=policy['models'][:4]
    models,condition_models,matrices,bounds=R.load_inputs(policy)
    entries={e['model_id']:e for e in policy['models']}
    groups=defaultdict(list);trials=[];trial_metrics=[];errors=[];inputs={R.relative(policy_path):policy_hash,R.relative(manifest_path):R.sha(manifest_path)}
    for item in policy['source_files']:inputs[item['path']]=item['sha256']
    for item in policy['models']:inputs[item['canonical_path']]=item['canonical_sha256']
    for path,digest in policy['script_sha256'].items():inputs[path]=digest
    counts=Counter();worst_witness=0.0;outcomes=[]
    for entry in manifest['trials']:
        path=_in_archive(R.ROOT, entry['file']);inputs[entry['file']]=R.sha(path);trial=json.loads(path.read_text());trials.append(trial)
        assert entry['exit_code']==0 and trial['state']=='completed'
        assert trial['policy_sha256']==policy_hash
        assert (trial['framework'],trial['strategy'],trial['block'])==(entry['framework'],entry['strategy'],entry['block'])
        schedule=policy['execution_blocks'][phase][trial['block']]
        assert trial['condition_order']==list(schedule['condition_order'])
        assert trial['model_order']==[n for n in schedule['model_order'] if n in models]
        seen=[(r['model_id'],r['condition']) for r in trial['records']]
        expected_records={(n,c['id']) for n in models for c in policy['conditions']}
        assert len(seen)==len(set(seen)) and set(seen)==expected_records,'Bad member-condition grid'
        memo=set()
        for record in trial['records']:
            name,condition=record['model_id'],record['condition'];entry=entries[name]
            assert record['pass']==trial['condition_order'].index(condition)
            memo_key=(name,policy['condition_mapping'][name][condition]['final_bound_sha256'])
            assert record['memoized']==(memo_key in memo),'Memoization is not applied identically'
            memo.add(memo_key)
            assert [q['query'] for q in record['answers']]==[q['name'] for q in entry['queries']]
            S,lb,ub=matrices[(name,condition)];data=models[name];rindex={r['id']:i for i,r in enumerate(data['reactions'])}
            growth_answer=record['answers'][0]
            for query,answer in zip(entry['queries'],record['answers']):
                counts[answer['state']]+=1
                if answer.get('executed'):counts['executed_solves']+=1
                elif answer.get('memoized') and answer['state']=='accepted_optimal':counts['reused_accepted_answers']+=1
                signature=(answer['state'],answer.get('status'),answer.get('reason'))
                groups[(name,condition,query['name'])].append((trial['framework'],trial['strategy'],trial['block'],signature,answer.get('objective')))
                independent=None
                if answer['state']=='accepted_optimal':
                    assert answer.get('status')==2
                    v=np.asarray(answer['net_flux_source_reaction_order']);assert len(v)==len(data['reactions']) and np.isfinite(v).all()
                    c=np.zeros(len(v))
                    for rid,value in query['coefficients'].items():c[rindex[rid]]=value
                    g=np.zeros(len(v))
                    for rid,value in entry['queries'][0]['coefficients'].items():g[rindex[rid]]=value
                    floor=0 if query['name']=='growth' else max(0,policy['growth_fraction']*growth_answer['objective']-policy['growth_floor_allowance'])
                    independent=max(float(np.max(np.abs(S@v),initial=0)),float(np.max(lb-v,initial=0)),float(np.max(v-ub,initial=0)),
                      abs(float(c@v)-answer['objective']),max(0,floor-float(g@v)))
                    worst_witness=max(worst_witness,independent)
                    if independent>policy['audit_absolute_tolerance']:errors.append({'type':'independent_witness','trial':path.name,'member':name,'condition':condition,'query':query['name'],'error':independent})
                    if max(answer['audit'].values())>policy['audit_absolute_tolerance']:errors.append({'type':'recorded_audit','trial':path.name})
                    if answer['objective_at_box_ceiling']:counts['box_ceiling_hits']+=1
                elif answer['state']=='unavailable':
                    assert query['state']=='unavailable' and not answer.get('executed')
                elif answer['state']=='not_run':
                    if answer.get('reason')!='qualified_nonpositive_growth':errors.append({'type':'unqualified_not_run','trial':path.name,'record':(name,condition,query['name'])})
                elif answer['state']=='no_accepted_solution' and answer.get('status')==3:
                    counts['native_infeasible']+=1
                else:errors.append({'type':'unqualified_answer','trial':path.name,'record':(name,condition,query['name']),'state':answer['state']})
                outcomes.append({'framework':trial['framework'],'strategy':trial['strategy'],'block':trial['block'],'model_id':name,'condition':condition,
                  'query':query['name'],'state':answer['state'],'status':answer.get('status'),'objective':answer.get('objective'),
                  'executed':answer.get('executed',False),'memoized':answer.get('memoized',False),'independent_max_violation':independent,
                  'objective_at_box_ceiling':answer.get('objective_at_box_ceiling')})
        if trial['framework']=='native':
            apath=target/f"artifacts_b{trial['block']}"/'manifest.json';inputs[R.relative(apath)]=R.sha(apath)
            assert trial['artifact_manifest_sha256']==R.sha(apath)
            artifacts=json.loads(apath.read_text());assert artifacts['policy_sha256']==policy_hash
            for artifact in list(artifacts['members'].values())+[artifacts['union']['artifact']]:
                for pkey,hkey in [('mps_path','mps_sha256'),('sidecar_path','sidecar_sha256')]:
                    assert R.sha(R.ROOT/artifact[pkey])==artifact[hkey];inputs[artifact[pkey]]=artifact[hkey]
            u=artifacts['union'];assert R.sha(_in_archive(R.ROOT, u['coordinates_path']))==u['coordinates_sha256'];inputs[u['coordinates_path']]=u['coordinates_sha256']
        answers=[a for r in trial['records'] for a in r['answers']]
        metrics={'total_seconds':trial['cohort_total_seconds'],'setup_seconds':trial['setup_seconds'],
          'checkpoint_1_seconds':trial['checkpoints'][0]['cumulative_seconds'],'checkpoint_3_seconds':trial['checkpoints'][2]['cumulative_seconds'],
          'resident_later_two_conditions_seconds':sum(trial['pass_seconds'][1:]),'second_condition_seconds':trial['pass_seconds'][1],
          'third_condition_seconds':trial['pass_seconds'][2],'cleanup_seconds':trial['final_cleanup_seconds'],
          'construction_or_reload_seconds':trial.get('union_construction_seconds',0)+sum(r['construction_seconds'] for r in trial['records']),
          'native_input_gate_seconds':trial.get('union_input_gate_seconds',0)+sum(r['input_gate_seconds'] for r in trial['records']),
          'switch_seconds':sum(r['switch_seconds'] for r in trial['records']),
          'solve_seconds':sum(a.get('solve_wall_seconds',0) for a in answers),
          'extraction_audit_seconds':sum(a.get('extraction_and_audit_seconds',0) for a in answers),
          'process_peak_rss_mib':trial['process_peak_rss_bytes']/2**20,'baseline_rss_mib':trial['baseline_rss_bytes']/2**20,
          'artifact_preparation_seconds':trial.get('artifact_preparation_seconds',0),
          'first_use_derived_seconds':trial['cohort_total_seconds']+trial.get('artifact_preparation_seconds',0),
          'first_use_sequential_peak_rss_mib':max(trial['process_peak_rss_bytes'],trial.get('artifact_preparation_peak_rss_bytes',0))/2**20}
        trial_metrics.append(dict(framework=trial['framework'],strategy=trial['strategy'],block=trial['block'],**metrics))
    maximum_spread=0.0
    for key,rows in groups.items():
        assert len(rows)==len(trials),'Missing outcome group'
        signatures={row[3] for row in rows}
        if len(signatures)!=1:errors.append({'type':'state_disagreement','group':key,'states':list(signatures)})
        values=[row[4] for row in rows if row[4] is not None]
        if values:
            spread=max(values)-min(values);maximum_spread=max(maximum_spread,spread)
            if spread>policy['comparison_absolute_tolerance']:errors.append({'type':'objective_disagreement','group':key,'spread':spread})
    parity={'state':'failed' if errors else 'passed','policy_sha256':policy_hash,'phase':phase,'trials':len(trials),'models':len(models),
      'conditions':3,'outcome_groups':len(groups),'counts':dict(counts),'maximum_objective_spread':maximum_spread,
      'maximum_independent_witness_violation':worst_witness,'errors':errors}
    R.write_json(out/'parity.json',parity);csv_write(out/'model_outcomes.csv',outcomes)
    if errors:raise RuntimeError('Parity failed; no scientific timing figure/report generated')
    by_arm=defaultdict(list)
    for row in trial_metrics:by_arm[(row['framework'],row['strategy'])].append(row)
    summary_rows=[];summaries=[]
    for (fw,strategy),rows in sorted(by_arm.items()):
        values={key:describe([r[key] for r in rows]) for key in metrics}
        summaries.append({'framework':fw,'strategy':strategy,'metrics':values})
        for key,value in values.items():summary_rows.append(dict(framework=fw,strategy=strategy,metric=key,**value))
    comparisons=[]
    for metric in ['total_seconds','checkpoint_1_seconds','resident_later_two_conditions_seconds','first_use_derived_seconds']:
        def best(frameworks):
            return min((k for k in by_arm if k[0] in frameworks),key=lambda k:stats.median(r[metric] for r in by_arm[k]))
        strata=best(['strata'])
        for label,frameworks in [('fastest_cobra',['cobra']),('strongest_other_including_native_reload',['cobra','native'])]:
            comparator=best(frameworks);sr={r['block']:r[metric] for r in by_arm[strata]};cr={r['block']:r[metric] for r in by_arm[comparator]}
            ratios=[cr[b]/sr[b] for b in sorted(sr)]
            comparisons.append({'metric':metric,'comparator_scope':label,'comparator':list(comparator),'strata':list(strata),
              'ratio_of_arm_medians':stats.median(cr.values())/stats.median(sr.values()),'paired_block_ratios':ratios,'paired_ratio_summary':describe(ratios)})
    reference=[o for o in outcomes if (o['framework'],o['strategy'],o['block'])==('cobra','cache',0)]
    phenotype={}
    for condition in [c['id'] for c in policy['conditions']]:
        growth=[o for o in reference if o['condition']==condition and o['query']=='growth']
        phenotype[condition]={'positive_growth_models':sum(o['objective'] is not None and o['objective']>policy['positive_growth_threshold'] for o in growth),
          'nonpositive_growth_models':sum(o['objective'] is not None and o['objective']<=policy['positive_growth_threshold'] for o in growth),
          'unqualified_growth_models':sum(o['state']!='accepted_optimal' for o in growth),
          'growth_min':min((o['objective'] for o in growth if o['objective'] is not None),default=None),
          'growth_max':max((o['objective'] for o in growth if o['objective'] is not None),default=None)}
    summary={'phase':phase,'policy_sha256':policy_hash,'parity':parity,'arm_summaries':summaries,'comparisons':comparisons,'phenotypes':phenotype,
      'requested_member_conditions_per_trial':len(models)*3,'novel_member_conditions_per_trial':sum(policy['distinct_conditions_per_member'][n] for n in models),
      'checkpoint_scope':policy['checkpoint_scope'],'ten_condition_gate':policy['ten_condition_gate']}
    R.write_json(out/'summary.json',summary);csv_write(out/'summary.csv',summary_rows);csv_write(out/'trial_metrics.csv',trial_metrics)
    if report:
        render(summary,phase)
        write_report(summary,policy,phase)
    inputs[R.relative(Path(__file__))]=R.sha(Path(__file__))
    paths=list(out.glob('*.json'))+list(out.glob('*.csv'))
    paths=[p for p in paths if p.name!='analysis_manifest.json']
    if report:
        paths+=list((R.ROOT/'figures/strata/cohort/amortization'/phase).glob('*'))
        paths+=[R.ROOT/'docs/strata/evidence/cohort_amortization_v1'/f'{phase.upper()}_REPORT.md']
    R.write_json(out/'analysis_manifest.json',{'inputs':inputs,'outputs':{R.relative(p):R.sha(p) for p in sorted(paths)},'solver_calls':0})
    print(json.dumps({'phase':phase,'parity':parity['state'],'trials':len(trials),'max_objective_spread':maximum_spread,'comparisons':comparisons},indent=2))


def render(summary,phase):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    dest=R.ROOT/'figures/strata/cohort/amortization'/phase;dest.mkdir(parents=True,exist_ok=True)
    order=[('cobra','reconstruct'),('strata','reconstruct'),('cobra','cache'),('strata','cache'),('cobra','union'),('strata','union'),('native','artifact_members'),('native','artifact_union')]
    rows={(r['framework'],r['strategy']):r['metrics'] for r in summary['arm_summaries']}
    labels=['COBRA reconstruct','STRATA reconstruct','COBRA cache','STRATA cache','COBRA union','STRATA union','Native member reload','Native union reload']
    colors=['#b96645','#247b83']*3+['#666477','#666477']
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axs=plt.subplots(2,2,figsize=(11.5,8.3),layout='constrained')
    for ax,metric,title in zip(axs.flat,['checkpoint_1_seconds','total_seconds','resident_later_two_conditions_seconds','process_peak_rss_mib'],
      ['First cumulative condition checkpoint','Fresh job, all three conditions + cleanup','Later two conditions in resident job','Fresh-job whole-process peak RSS']):
        vals=[rows[k][metric]['median'] for k in order]
        errors=np.array([[v-rows[k][metric]['min'] for k,v in zip(order,vals)],[rows[k][metric]['max']-v for k,v in zip(order,vals)]])
        y=np.arange(len(order));ax.barh(y,vals,color=colors,xerr=errors,capsize=2)
        ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_title(title,fontsize=11)
        ax.set_xlabel('MiB' if 'rss' in metric else 'seconds')
        for i,v in enumerate(vals):ax.text(v+max(vals)*.015,i,f'{v:.2f}' if v<100 else f'{v:.0f}',va='center',fontsize=8)
        ax.set_xlim(0,max(vals)*1.25)
    n=next(iter(rows.values()))['total_seconds']['n']
    fig.suptitle(f'C2: 25 original AGORA2 models, three documented conditions\n{n} technical blocks; bars medians, whiskers observed min–max',fontsize=13)
    fig.text(.5,-.013,'Native reload excludes separately measured one-time artifact preparation. Checkpoint 1 includes all-condition input setup.\nLater conditions are different problems; reference auxiliary-source allowances are retained.',ha='center',fontsize=9)
    fig.savefig(dest/'amortization.png',dpi=190,bbox_inches='tight');fig.savefig(dest/'amortization.pdf',bbox_inches='tight',metadata={'CreationDate':None,'ModDate':None});plt.close(fig)


def write_report(summary,policy,phase):
    dest=R.ROOT/'docs/strata/evidence/cohort_amortization_v1';dest.mkdir(parents=True,exist_ok=True)
    parity=summary['parity'];lines=[f'# C2 cohort amortization: {phase}', '',
      f"Completed {parity['trials']} trials on {parity['models']} original AGORA2 models. Input hashes, the full expected trial/member/condition grids, statuses, scalar outcomes and independently recomputed source-matrix flux audits passed. Maximum scalar spread: {parity['maximum_objective_spread']:.6g}; maximum independent witness violation: {parity['maximum_independent_witness_violation']:.6g} (predeclared absolute tolerance 1e-6).",'',
      f"There are {summary['requested_member_conditions_per_trial']} requested and {summary['novel_member_conditions_per_trial']} mathematically distinct member-condition pairs per trial. Exact repeats are memoized in every arm, retaining full returned answers and charging lookup/copy time. Counts across trials: `{json.dumps(parity['counts'],sort_keys=True)}`.",'',
      '## Workload and limits','',
      'The conditions are the pinned author-maintained WesternDietAGORA2 and HighFiberDietAGORA2 resources under anoxic bounds, plus Western with the published individual-model tutorial oxygen allowance EX_o2(e) >= -10. The latter transfers the documented perturbation to the unchanged original AGORA2 cohort; it is not a new diet or experimental validation. Exact reaction IDs are used; missing oxygen exchange stays unavailable. The author tutorial and diet resources retain hashes in the policy.', '',
      'Growth is maximized first; available acetate and butyrate secretion capacities are maximized subject to >=90% of each condition-specific growth optimum (minus the registered 1e-7 numerical allowance). These are capacity calculations, not predicted secretion. All models/outcomes remain. Original non-exchange auxiliary uptake allowances remain; these conditions do not assert strict nutrient/carbon closure. The separate allowance-sensitivity experiment addresses that issue. No ten-condition panel was source-qualified, so none was manufactured or executed.', '',
      f"Condition-specific growth summary: `{json.dumps(summary['phenotypes'],sort_keys=True)}`.",'',
      '## Timing boundaries and controls','',
      policy['timing_boundary'], '',policy['checkpoint_scope'], '',policy['resident_scope'], '',policy['order_scope'], '',
      'The common native controls directly assemble source-derived compact split LPs and serialize MPS plus coordinate sidecars in separate producer processes for member and union packages. They save no basis or solution. Every fresh-job reload pays hash/read/mapping and independent full matrix/bounds/objective audits (MPS roundtrip coefficient tolerance 1e-12), with exact solver-profile readback; final full-flux feasibility uses 1e-6. These controls are available to either framework and are not attributed to STRATA. First-use derived totals add one measured preparation to one measured reload job; they are sums across independent processes, not a single wall timer. Artifact preparation is repeated only to measure technical variation, not charged afresh per condition. Memory is whole-process RSS; sequential preparation/reload peaks combine by maximum, not summation.', '',
      '| Framework / strategy | Fresh job median [min, max], s | Preparation median, s | Derived first use, s | Later two resident conditions, s | Fresh-job peak, MiB |',
      '|---|---:|---:|---:|---:|---:|']
    for row in summary['arm_summaries']:
        m=row['metrics'];t=m['total_seconds'];lines.append(f"| {row['framework']} / {row['strategy']} | {t['median']:.3f} [{t['min']:.3f}, {t['max']:.3f}] | {m['artifact_preparation_seconds']['median']:.3f} | {m['first_use_derived_seconds']['median']:.3f} | {m['resident_later_two_conditions_seconds']['median']:.3f} | {m['process_peak_rss_mib']['median']:.1f} |")
    lines+=['','## Comparisons','', 'Comparator selection uses the lowest arm median at each reported boundary. Ratios of arm medians and ratios paired within technical block are reported separately; there are no confidence intervals or population/significance claims. A ratio above one favors the selected STRATA arm. The strongest alternative includes framework-neutral artifact reload, so its interpretation differs from an own-framework construction comparison.','']
    for c in summary['comparisons']:
        p=c['paired_ratio_summary'];lines.append(f"- {c['metric']}, {c['comparator_scope']}: {'/'.join(c['comparator'])} versus {'/'.join(c['strata'])}; ratio of medians {c['ratio_of_arm_medians']:.3f}; paired median {p['median']:.3f}, range {p['min']:.3f}–{p['max']:.3f}.")
    lines+=['','## Reproduction','',f'`python scripts/strata/cohort/amortization_analysis.py --phase {phase} --report`','',
      f'Frozen policy: `configs/strata/cohort/amortization/pilot_policy.json` ({summary["policy_sha256"]}). Raw records and artifact manifests: `results/strata/cohort/amortization/{phase}/`. The analysis manifest hashes every used source and resulting artifact. No solvers are invoked by analysis.','']
    (dest/f'{phase.upper()}_REPORT.md').write_text('\n'.join(lines))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--phase',choices=['smoke','screen','confirm'],required=True);p.add_argument('--report',action='store_true')
    a=p.parse_args();analyze(a.phase,a.report)
