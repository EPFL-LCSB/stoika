#!/usr/bin/env python3
"""Independently replay saved witnesses and compare every new framework arm."""
from __future__ import annotations
from datetime import datetime,timezone
import importlib.util
import json
import math
from pathlib import Path
import statistics as st
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import run_cohort as D
Q=D.Q
# The immutable audit implementation imports run_pilot; bind it only while loading.
previous=sys.modules.get('run_pilot');sys.modules['run_pilot']=Q
spec=importlib.util.spec_from_file_location('v10_historical_witness_audit',D.ROOT/'scripts/strata/cohort/query_budget_analysis.py')
OLD=importlib.util.module_from_spec(spec);spec.loader.exec_module(OLD)
if previous is None:del sys.modules['run_pilot']
else:sys.modules['run_pilot']=previous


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


def timing_components(data,total,pass_ids=None):
 records=[r for r in data['records']if pass_ids is None or r['pass_id']in pass_ids]
 answers=[a for r in records for a in r['answers']]
 first=pass_ids is None
 components={
  'source_and_condition_setup_s':data['common_input_and_audit_setup_seconds']+data.get('union_coordinates_and_serialization_seconds',0.0)if first else 0.0,
  'framework_load_formulate_construct_s':(data.get('union_construction_seconds',0.0)if first else 0.0)+sum(r['construction_seconds']for r in records),
  'input_checks_and_updates_s':sum(r['input_gate_seconds']+r['switch_seconds']for r in records)+sum(a.get('checked_answer_seconds',0.0)-a.get('solve_wall_seconds',0.0)-a.get('extraction_and_audit_seconds',0.0)for a in answers),
  'optimization_wall_s':sum(a.get('solve_wall_seconds',0.0)for a in answers),
  'flux_retrieval_and_source_checks_s':sum(a.get('extraction_and_audit_seconds',0.0)for a in answers),
  'full_witness_writing_s':sum(r.get('witness_write_seconds',0.0)for r in records if not r['memoized'])}
 components['other_overhead_residual_s']=total-sum(components.values())
 assert min(components.values())>=-1e-6,components
 assert abs(sum(components.values())-total)<1e-7
 return components


def analyze(phase):
 policy=D.verify(True);path=D.OUT/phase/'manifest.json';manifest=json.loads(path.read_text())
 assert manifest['state']=='completed'and manifest['policy_sha256']==D.sha(D.policy_path())
 p=dict(policy)
 if phase=='smoke':p['models']=p['models'][:p['smoke_first_members']]
 models,_,matrices,_=Q.R.load_inputs(p);entries={e['model_id']:e for e in p['models']}
 expected_sequence=[(s['block'],q,a['framework'],a['strategy'])for s in p['execution_blocks'][phase]for q in s['budgets']for a in s['arms_by_budget'][str(q)]]
 actual_sequence=[(e['block'],e['budget'],e['framework'],e['strategy'])for e in manifest['trials']]
 assert actual_sequence==expected_sequence and len(set(actual_sequence))==len(expected_sequence)
 rows=[];grids={};counts_by_budget={};max_errors={};raw=[]
 for event in manifest['trials']:
  assert event['exit_code']==0 and event['worker_subprocess_seconds']>0
  rp=D._in_archive(ROOT, event['output']);assert D.sha(rp)==event['output_sha256']
  data,grid,counts,errors=OLD.audit_trial(rp,p,models,matrices,entries,set(entries),phase)
  assert data['framework']in {'strata','cobra'}and data['strategy']in {'cache','union'}
  assert data['cohort_total_seconds']<=event['worker_subprocess_seconds']
  identity=(event['block'],event['budget'],event['framework'],event['strategy']);grids[identity]=grid
  counts_by_budget.setdefault(event['budget'],counts);assert counts_by_budget[event['budget']]==counts
  for k,v in errors.items():max_errors[k]=max(max_errors.get(k,0),v)
  total=event['worker_subprocess_seconds'];later=sum(data['pass_seconds'][1:])
  row=dict(event,arm=event['framework']+'__'+event['strategy'],first_use_s=total,worker_s=total,
   internal_job_s=data['cohort_total_seconds'],construction_s=data.get('union_construction_seconds',0)+sum(r['construction_seconds']for r in data['records']),
   construction_fraction_of_firstuse=(data.get('union_construction_seconds',0)+sum(r['construction_seconds']for r in data['records']))/total,
   later_two_conditions_s=later,peak_rss_mib=data['execution_local_memory_before_final_write']['VmHWM_bytes']/2**20,
   first_use_components_s=timing_components(data,total),later_two_components_s=timing_components(data,later,{1,2}),
   **counts)
  rows.append(row);raw.append({'path':event['output'],'sha256':D.sha(rp),'witness_path':data['witness_archive']['path'],'witness_sha256':data['witness_archive']['sha256']})
 max_scalar=0.;comparisons={'cross_arm':0,'cross_budget':0,'cross_block':0}
 for schedule in p['execution_blocks'][phase]:
  b=schedule['block']
  for budget in p['budgets']:
   ref=grids[b,budget,'strata','cache']
   for arm in p['arms']:
    if arm=={'framework':'strata','strategy':'cache'}:continue
    cand=grids[b,budget,arm['framework'],arm['strategy']]
    max_scalar=max(max_scalar,OLD.compare_outcomes(ref,cand,p['comparison_absolute_tolerance']));comparisons['cross_arm']+=len(ref)
  for arm in p['arms']:
   full=grids[b,30,arm['framework'],arm['strategy']]
   for budget in [1,3,10]:
    smaller=grids[b,budget,arm['framework'],arm['strategy']];subset={k:full[k]for k in smaller}
    max_scalar=max(max_scalar,OLD.compare_outcomes(smaller,subset,p['comparison_absolute_tolerance']));comparisons['cross_budget']+=len(smaller)
 first_block=p['execution_blocks'][phase][0]['block']
 for s in p['execution_blocks'][phase][1:]:
  for budget in p['budgets']:
   for arm in p['arms']:
    a=grids[first_block,budget,arm['framework'],arm['strategy']];b=grids[s['block'],budget,arm['framework'],arm['strategy']]
    max_scalar=max(max_scalar,OLD.compare_outcomes(a,b,p['comparison_absolute_tolerance']));comparisons['cross_block']+=len(a)
 by_budget={};paired=[]
 for budget in p['budgets']:
  by_budget[str(budget)]={}
  for arm in p['arms']:
   label=arm['framework']+'__'+arm['strategy'];cell=[r for r in rows if r['budget']==budget and r['arm']==label]
   by_budget[str(budget)][label]={k:{'median':st.median(r[k]for r in cell),'minimum':min(r[k]for r in cell),'maximum':max(r[k]for r in cell)}for k in ['first_use_s','internal_job_s','construction_s','construction_fraction_of_firstuse','later_two_conditions_s','peak_rss_mib']}
  best_cobra=min(['cobra__cache','cobra__union'],key=lambda a:by_budget[str(budget)][a]['first_use_s']['median'])
  best_strata=min(['strata__cache','strata__union'],key=lambda a:by_budget[str(budget)][a]['first_use_s']['median'])
  for s in p['execution_blocks'][phase]:
   b=s['block'];c=next(r for r in rows if r['block']==b and r['budget']==budget and r['arm']==best_cobra);t=next(r for r in rows if r['block']==b and r['budget']==budget and r['arm']==best_strata)
   paired.append({'budget':budget,'block':b,'best_cobra_arm_by_cell_median':best_cobra,'best_strata_arm_by_cell_median':best_strata,'best_cobra_over_best_strata':c['first_use_s']/t['first_use_s'],'absolute_seconds_saved':c['first_use_s']-t['first_use_s']})
 parity={'state':'passed','campaign':p['campaign'],'phase':phase,'policy_sha256':D.sha(D.policy_path()),'manifest_sha256':D.sha(path),'models':len(models),'conditions':3,'technical_blocks':len(p['execution_blocks'][phase]),'trials':len(rows),'source_witness_maximum_errors':max_errors,'maximum_scalar_absolute_difference':max_scalar,'answer_comparisons':comparisons,'all_four_arms_compared_including_strata_union':True,'all_requested_states_retained':True,'counts_per_budget':counts_by_budget,'audited_unique_full_flux_vectors':sum(r['executed_solves']for r in rows),'raw_results':raw}
 result={'state':'passed','created_utc':datetime.now(timezone.utc).isoformat(),'campaign':p['campaign'],'phase':phase,'policy_sha256':D.sha(D.policy_path()),'parity':parity,'rows':rows,'by_budget_arm':by_budget,'paired_best_framework_ratios':paired,'budgets':p['budgets'],'arms':p['arms'],'timing_boundaries':{k:p[k]for k in ['timing_boundary','external_timing','memory_primary','budget_scope','technical_scope']},'component_scope':'Source/condition setup is a joint input/audit preparation timer. Framework construction combines its own loading, mathematical formulation and native construction. Input checks/updates also includes answer-handling residual inside checked_answer_seconds. The legacy numerical worker does not serialize a separate union input-gate duration; that cost remains in other overhead. No fabricated seven-phase split. Components sum to each actual full/later timer; medians are not independently stacked.','historical_rows_pooled':False,'new_solver_calls_by_analyzer':0}
 D.write_json(D.OUT/phase/'parity.json',parity);D.write_json(D.OUT/phase/'summary.json',result)
 print(json.dumps({'state':'passed','phase':phase,'trials':len(rows),'audited_unique_full_flux_vectors':parity['audited_unique_full_flux_vectors'],'maximum_scalar_absolute_difference':max_scalar,'source_witness_maximum_errors':max_errors},indent=2),flush=True)

if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--phase',choices=['smoke','confirm'],required=True);analyze(parser.parse_args().phase)
