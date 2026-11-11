#!/usr/bin/env python3
"""Fresh paired four-framework cohort campaign; historical producers stay unchanged.

prepare/verify are solver-free. run-all requires an explicit root review gate,
runs one worker at a time, and preserves every completed or interrupted attempt.
"""
from __future__ import annotations
import argparse
import copy
from datetime import datetime, timezone
import fcntl
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import time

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
OUT=ROOT/'results/strata/cohort/cohort'
CFG=OUT/'config'
OLD_POLICY=ROOT/'configs/strata/cohort/query_budget/pilot_policy.json'
OLD_DRIVER=ROOT/'scripts/strata/cohort/query_budget.py'
ARMS=[{'framework':'strata','strategy':'cache'}, {'framework':'strata','strategy':'union'},
      {'framework':'cobra','strategy':'cache'}, {'framework':'cobra','strategy':'union'}]
BUDGETS=[1,3,10,30]

def module(name,path):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec)
 sys.modules[name]=m;spec.loader.exec_module(m);return m

Q=module('v10_frozen_query_worker',OLD_DRIVER)
Q.CFG=CFG;Q.OUT=OUT;Q.ARMS=copy.deepcopy(ARMS)
Q.R.CFG=CFG;Q.R.OUT=OUT
sha,write_json,relative=Q.sha,Q.write_json,Q.relative

def policy_path():return CFG/'pilot_policy.json'

def versions():
 result={}
 for name in ['gurobipy','cobra','optlang','scipy','numpy','pydantic']:
  try:result[name]=importlib.metadata.version(name)
  except importlib.metadata.PackageNotFoundError:result[name]='not-distribution-installed'
 return result

def prepare():
 assert not policy_path().exists(),'Preserve frozen v10 campaign'
 old=json.loads(OLD_POLICY.read_text())
 assert len(old['models'])==100 and old['budgets']==BUDGETS
 # Source identity, objective panel and condition policy are inherited exactly.
 for item in old['source_files']:assert sha(_in_archive(ROOT, item['path']))==item['sha256'],item['path']
 policy=copy.deepcopy(old);names=[e['model_id']for e in old['models']]
 schedules={}
 conds=[c['id']for c in old['conditions']]
 for phase,blocks in [('smoke',1),('confirm',3)]:
  schedules[phase]=[]
  for block in range(blocks):
   order=names.copy();random.Random(10261000+block).shuffle(order)
   budgets=BUDGETS.copy();random.Random(10262000+block).shuffle(budgets)
   conditions=conds[block%3:]+conds[:block%3]
   by_budget={}
   for position,budget in enumerate(budgets):
    offset=(block+position)%len(ARMS)
    by_budget[str(budget)]=copy.deepcopy(ARMS[offset:]+ARMS[:offset])
   schedules[phase].append({'block':block,'model_order':order,'condition_order':conditions,
       'budgets':budgets,'arms':copy.deepcopy(ARMS),'arms_by_budget':by_budget})
 deps={}
 production_changes={}
 for rel,wanted in old['script_sha256'].items():
  p=_in_archive(ROOT, rel);actual=sha(p)
  if actual!=wanted:
   assert rel.startswith('src/stoika/')or rel in {'pyproject.toml','poetry.lock'},'Historical producer changed: '+rel
   production_changes[rel]={'historical_sha256':wanted,'current_sha256':actual}
  deps[rel]=actual
 for p in (ROOT/'src/stoika').rglob('*.py'):deps[relative(p)]=sha(p)
 for p in [Path(__file__),HERE/'analyze_cohort.py',HERE/'COHORT_PROTOCOL.txt',OLD_DRIVER,
           ROOT/'scripts/strata/cohort/query_budget_analysis.py']:
  deps[relative(p)]=sha(p)
 sources={x['path']:x['sha256']for x in old['source_files']}
 sources[relative(OLD_POLICY)]=sha(OLD_POLICY)
 policy.update(campaign='pi_revision_v10_four_framework_cohort',schema_version=3,
   created_utc=datetime.now(timezone.utc).isoformat(),state='frozen_before_native_execution',
   arms=copy.deepcopy(ARMS),budgets=BUDGETS,technical_blocks=3,execution_blocks=schedules,
   smoke_first_members=4,script_sha256=deps,
   source_files=[{'path':p,'sha256':h}for p,h in sorted(sources.items())],
   historical_query_budget_policy=relative(OLD_POLICY),historical_query_budget_policy_sha256=sha(OLD_POLICY),
   historical_source_changes=production_changes,software_distribution_versions=versions(),
   technical_scope='Fresh48-job paired technical workload characterization; no historical timing rows pooled. Native-file arm omitted prospectively. Three technical blocks, not biological replicates.',
   order_scope='Seeded model/budget order; three Latin condition rotations. Four arm positions balanced over four budget positions within each block; per-budget three-block order remains partial.',
   external_timing='Single worker subprocess launch-to-exit timer for EVERY arm, including imports, frozen verification and final result metadata write. No external preparation or derived sums.',
   artifact_control={'used_in_this_campaign':False,'scope':'Historical native-file results remain separate, not pooled with new paired framework trials.'},
   memory_primary='Fresh worker execution-local /proc VmHWM through cleanup and witness close, before final metadata serialization. No additive memory phases.',
   resume_policy='Skip hash-verified completed jobs. Explicit --resume may restart an unfinished attempt after technical interruption in a fresh attempt filename. Any nonzero completed worker failure stops for review; no automatic retries.',
   figure5_source='q3cells from this same fresh paired campaign; no older five-block trial substitution.')
 # Fresh solver-free original-MAT/canonical gates and endpoint identity checks.
 S=module('v10_frozen_source_gates',ROOT/'scripts/strata/cohort/scaling.py')
 registry=json.loads((_in_archive(ROOT, old['source_registry'])).read_text());entries={e['model_id']:e for e in registry['models']}
 raw={}
 for entry in policy['models']:
  data=json.loads((_in_archive(ROOT, entry['canonical_path'])).read_text())
  raw[entry['model_id']]=S.raw_source_gate(entries[entry['model_id']],data)
  assert Q.select_queries(data)==entry['queries'],'Changed selected query identities'
 Q.R.load_inputs(policy)
 availability={q['name']:sum(e['queries'][i]['state']=='selected'for e in policy['models'])for i,q in enumerate(policy['models'][0]['queries'])}
 preflight={'state':'passed_solver_free','created_utc':datetime.now(timezone.utc).isoformat(),
  'models':100,'conditions':3,'requested_member_conditions':300,'distinct_member_conditions':298,
  'arms':ARMS,'budgets':BUDGETS,'full_jobs':48,'smoke_jobs':16,'raw_source_gates':raw,
  'endpoint_availability_models':availability,'source_query_panel_identical_to_historical':True,
  'source_conditions_identical_to_historical':True,'solver_profile':Q.R.PROFILE,
  'new_native_models':0,'new_optimizations':0,'runtime_estimate_seconds':[3000,4500],
  'software_distribution_versions':versions(),'historical_source_changes':production_changes,
  'new_driver_sha256':sha(Path(__file__)),'new_analyzer_sha256':sha(HERE/'analyze_cohort.py')}
 OUT.mkdir(parents=True,exist_ok=True);CFG.mkdir(parents=True,exist_ok=True)
 write_json(OUT/'preflight.json',preflight);policy['preflight_sha256']=sha(OUT/'preflight.json')
 write_json(policy_path(),policy)
 write_json(CFG/'review_gate.json',{'state':'awaiting_root_review','policy_sha256':sha(policy_path()),'native_execution_permitted':False})
 print(json.dumps({'state':preflight['state'],'policy':relative(policy_path()),'policy_sha256':sha(policy_path()),
  'preflight_sha256':sha(OUT/'preflight.json'),'planned_full_workers':48,'planned_smoke_workers':16,
  'launch_command':'python scripts/strata/cohort/run_cohort.py run-all',
  'runtime_estimate_minutes':[50,75],'native_execution':'not_started_requires_root_gate'},indent=2))

def verify(review=False):
 policy=Q.verify(review)
 assert policy['arms']==ARMS and policy['budgets']==BUDGETS
 assert policy['software_distribution_versions']==versions()
 assert policy['solver_profile']==Q.R.PROFILE and Q.R.PROFILE['Threads']==1
 return policy

def run_phase(phase,resume=False):
 policy=verify(True)
 if phase=='confirm':
  parity=json.loads((OUT/'smoke/parity.json').read_text())
  assert parity['state']=='passed'and parity['policy_sha256']==sha(policy_path()),'Require independent smoke witness parity first'
 target=OUT/phase;target.mkdir(parents=True,exist_ok=True);mp=target/'manifest.json'
 if mp.exists():
  assert resume,'Existing campaign requires explicit --resume'
  manifest=json.loads(mp.read_text());assert manifest['policy_sha256']==sha(policy_path())
  assert not any(e.get('exit_code')not in (None,0)for e in manifest['attempts']),'A nonzero worker failure requires review; no automatic retry'
 else:manifest={'state':'running','campaign':policy['campaign'],'phase':phase,'policy_sha256':sha(policy_path()),'trials':[],'attempts':[],'created_utc':datetime.now(timezone.utc).isoformat(),'artifact_preparations':[]}
 completed={(e['block'],e['budget'],e['framework'],e['strategy']):e for e in manifest['trials']}
 for e in completed.values():
  assert e['exit_code']==0 and sha(_in_archive(ROOT, e['output']))==e['output_sha256']
  data=json.loads((_in_archive(ROOT, e['output'])).read_text());assert sha(_in_archive(ROOT, data['witness_archive'])['path'])==data['witness_archive']['sha256']
 if manifest.get('state')=='completed':return
 manifest['state']='running';write_json(mp,manifest)
 env=os.environ.copy()
 for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS']:env[key]='1'
 env['PYTHONHASHSEED']='0';env['STRATA_QUERY_BUDGET_LOCK_OWNER']=str(os.getpid())
 try:
  with Q.compute_lock():
   for schedule in policy['execution_blocks'][phase]:
    block=schedule['block']
    for budget in schedule['budgets']:
     for arm in schedule['arms_by_budget'][str(budget)]:
      identity=(block,budget,arm['framework'],arm['strategy'])
      if identity in completed:continue
      verify(True)
      previous=[e for e in manifest['attempts']if (e['block'],e['budget'],e['framework'],e['strategy'])==identity]
      attempt=len(previous)
      stem=f"{arm['framework']}__{arm['strategy']}__q{budget}__b{block}__attempt{attempt}"
      destination=target/(stem+'.json');log=target/(stem+'.log')
      assert not destination.exists()and not log.exists()
      event=dict(arm,block=block,budget=budget,attempt=attempt,output=relative(destination),log=relative(log),state='running',exit_code=None,machine_before=Q.machine_snapshot())
      manifest['attempts'].append(event);write_json(mp,manifest)
      command=[sys.executable,str(Path(__file__)),'worker','--phase',phase,'--framework',arm['framework'],'--strategy',arm['strategy'],'--block',str(block),'--budget',str(budget),'--destination',str(destination),'--lock-held']
      start=time.perf_counter()
      with log.open('w')as stream:result=subprocess.run(command,cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT,env=env)
      elapsed=time.perf_counter()-start
      event.update(exit_code=result.returncode,state='completed'if result.returncode==0 else'failed',worker_subprocess_seconds=elapsed,preparation_subprocess_seconds=0.0,preparation_inclusive_derived_seconds=elapsed,machine_after=Q.machine_snapshot(),timing_scope='single measured worker subprocess for all four framework arms')
      if destination.exists():event['output_sha256']=sha(destination)
      write_json(mp,manifest)
      assert result.returncode==0,f'Worker failed; preserve and review: {log}'
      Q.validate_states(destination);manifest['trials'].append(copy.deepcopy(event));completed[identity]=event
      write_json(mp,manifest)
      print(json.dumps({'phase':phase,'completed':len(completed),'total':len(policy['execution_blocks'][phase])*16,'arm':arm,'block':block,'budget':budget,'worker_seconds':elapsed}),flush=True)
  manifest['state']='completed';manifest['completed_utc']=datetime.now(timezone.utc).isoformat();write_json(mp,manifest)
 except BaseException as exc:
  manifest.update(state='interrupted'if isinstance(exc,KeyboardInterrupt)else'failed',error=f'{type(exc).__name__}: {exc}');write_json(mp,manifest);raise

def analyze(phase):
 obj=module('v10_saved_witness_analyzer',HERE/'analyze_cohort.py');obj.analyze(phase)

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','verify','run-all','run','worker','analyze'])
 parser.add_argument('--phase',choices=['smoke','confirm'],default='smoke');parser.add_argument('--resume',action='store_true')
 parser.add_argument('--framework',choices=['strata','cobra']);parser.add_argument('--strategy',choices=['cache','union'])
 parser.add_argument('--block',type=int,default=0);parser.add_argument('--budget',type=int,choices=BUDGETS);parser.add_argument('--destination',type=Path);parser.add_argument('--lock-held',action='store_true')
 args=parser.parse_args()
 if args.action=='prepare':prepare()
 elif args.action=='verify':print(json.dumps({'state':'verified','policy_sha256':sha(policy_path()),'new_native_models':0,'new_optimizations':0}))if verify()else None
 elif args.action=='worker':verify(True);Q.worker(args.framework,args.strategy,args.phase,args.block,args.budget,args.destination,args.lock_held)
 elif args.action=='analyze':analyze(args.phase)
 else:
  with open('/tmp/strata_v10_cohort_coordinator.lock','a')as lock:
   fcntl.flock(lock,fcntl.LOCK_EX)
   for phase in ['smoke','confirm']if args.action=='run-all'else[args.phase]:run_phase(phase,args.resume);analyze(phase)
