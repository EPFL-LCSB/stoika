#!/usr/bin/env python3
"""Framework-neutral native split-LP artifacts, checked against canonical sources.

MPS stores the mathematical problem only (no basis, solution, or warm state).
Every reload pays read/hash/coordinate mapping and a full independent LP audit.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import amortization as R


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


def validate(lp,tolerance=1e-12):
    import numpy as np
    from scipy.sparse import coo_matrix
    gm=lp.gm;gm.update();rows=gm.getConstrs()
    names={r.ConstrName:r.index for r in rows};assert len(names)==len(rows)
    assert set(names)=={m['id'] for m in lp.source['metabolites']}
    rr=[];cc=[];vv=[];expected_obj=np.zeros(gm.NumVars);bound_error=0.0
    for reaction,f,r in zip(lp.source['reactions'],lp.forward,lp.reverse):
        lo,hi=reaction['lower_bound'],reaction['upper_bound']
        expected=[max(0,lo),max(0,hi),max(0,-hi),max(0,-lo)]
        actual=[f.LB,f.UB,r.LB,r.UB]
        bound_error=max(bound_error,max(abs(a-b) for a,b in zip(expected,actual)))
        assert f.VType==r.VType=='C'
        c=float(reaction.get('objective_coefficient',0));expected_obj[f.index]=c;expected_obj[r.index]=-c
        for mid,value in reaction['metabolites'].items():
            if value:
                rr.extend([names[mid],names[mid]]);cc.extend([f.index,r.index]);vv.extend([value,-value])
    expected=coo_matrix((vv,(rr,cc)),shape=(gm.NumConstrs,gm.NumVars)).tocsr();delta=gm.getA()-expected
    coefficient_error=float(np.max(np.abs(delta.data),initial=0))
    objective_error=float(np.max(np.abs(np.asarray(gm.getAttr('Obj',gm.getVars()))-expected_obj),initial=0))
    assert max(coefficient_error,bound_error,objective_error)<=tolerance
    assert all(row.Sense=='=' and row.RHS==0 for row in rows)
    assert gm.NumVars==2*len(lp.ids) and gm.NumGenConstrs==gm.NumSOS==0
    assert gm.ModelSense==-1 and gm.ObjCon==0
    assert lp.profile_readback==R.PROFILE
    lp.input_gate={'state':'passed_source_split_lp_artifact_tolerance','variables':gm.NumVars,'rows':gm.NumConstrs,
      'nonzeros':gm.NumNZs,'matrix_max_absolute_error':coefficient_error,'bound_max_absolute_error':bound_error,
      'objective_max_absolute_error':objective_error,'absolute_tolerance':tolerance,'solver_profile_readback':lp.profile_readback}


class ArtifactLP(R.NativeLP):
    def __init__(self,artifact,data,policy):
        import gurobipy as gp
        import numpy as np
        self.source=data;self.framework='native';t=time.perf_counter()
        mpath=_in_archive(R.ROOT, artifact['mps_path']);spath=_in_archive(R.ROOT, artifact['sidecar_path'])
        assert R.sha(mpath)==artifact['mps_sha256'] and R.sha(spath)==artifact['sidecar_sha256']
        side=json.loads(spath.read_text());assert side['source_sha256']==R.digest_object(data)
        self.gm=gp.read(str(mpath))
        for key,value in R.PROFILE.items():self.gm.setParam(key,value)
        self.profile_readback={key:self.gm.getParamInfo(key)[2] for key in R.PROFILE}
        self.ids=[r['id'] for r in data['reactions']];assert self.ids==side['reaction_ids']
        self.rindex={name:i for i,name in enumerate(self.ids)}
        self.forward=[self.gm.getVarByName(name) for name in side['forward_names']]
        self.reverse=[self.gm.getVarByName(name) for name in side['reverse_names']]
        assert all(x is not None for x in self.forward+self.reverse)
        self.variables=self.forward+self.reverse
        self.construction_seconds=time.perf_counter()-t;tgate=time.perf_counter()
        validate(self,policy['artifact_control']['matrix_roundtrip_absolute_tolerance'])
        self.input_gate_seconds=time.perf_counter()-tgate
        self.floor=self.gm.addConstr(gp.LinExpr()>=0,name='COHORT_GROWTH_FLOOR')
        self.floor_vector=np.zeros(len(self.ids));self.gm.update();self.build_seconds=time.perf_counter()-t


def build_artifact(data,destination):
    import gurobipy as gp
    import numpy as np
    from scipy.sparse import hstack
    t=time.perf_counter();n=len(data['reactions']);gm=gp.Model('common_native_split_lp')
    for key,value in R.PROFILE.items():gm.setParam(key,value)
    S,lb,ub=R.shared.source_matrix(data)
    lower=np.concatenate([np.maximum(lb,0),np.maximum(-ub,0)])
    upper=np.concatenate([np.maximum(ub,0),np.maximum(-lb,0)])
    c=np.asarray([r.get('objective_coefficient',0) for r in data['reactions']],dtype=float)
    names=[f'f_{i}' for i in range(n)]+[f'r_{i}' for i in range(n)]
    variables=gm.addMVar(2*n,lb=lower,ub=upper,obj=np.concatenate([c,-c]),name=np.asarray(names))
    gm.addMConstr(hstack([S,-S],format='csr'),variables,'=',np.zeros(S.shape[0]),name=np.asarray([m['id'] for m in data['metabolites']]))
    gm.ModelSense=-1;gm.update();columns=gm.getVars()
    from types import SimpleNamespace
    obj=SimpleNamespace(gm=gm,source=data,ids=[r['id'] for r in data['reactions']],
      forward=columns[:n],reverse=columns[n:],profile_readback={key:gm.getParamInfo(key)[2] for key in R.PROFILE})
    construction=time.perf_counter()-t;tgate=time.perf_counter();validate(obj,0.0);gate=time.perf_counter()-tgate
    mpath=destination.with_suffix('.mps');spath=destination.with_suffix('.json');ts=time.perf_counter();gm.write(str(mpath))
    R.write_json(spath,{'source_sha256':R.digest_object(data),'reaction_ids':obj.ids,
      'forward_names':[v.VarName for v in columns[:n]],'reverse_names':[v.VarName for v in columns[n:]],
      'scope':'Pure mathematical split LP; no growth floor, saved basis or solved state.'})
    artifact={'mps_path':R.relative(mpath),'mps_sha256':R.sha(mpath),'sidecar_path':R.relative(spath),'sidecar_sha256':R.sha(spath),
      'construction_seconds':construction,'input_gate_seconds':gate,'serialization_seconds':time.perf_counter()-ts,
      'input_gate':obj.input_gate,'mps_bytes':mpath.stat().st_size,'sidecar_bytes':spath.stat().st_size}
    tclose=time.perf_counter();gm.dispose();artifact['cleanup_seconds']=time.perf_counter()-tclose
    artifact['total_seconds']=time.perf_counter()-t
    return artifact


def prepare_one(kind,destination,limit):
    R.import_numerics('native')
    import psutil
    policy=json.loads((R.CFG/'pilot_policy.json').read_text());R.verify_policy(policy)
    if limit:policy['models']=policy['models'][:limit]
    baseline=psutil.Process().memory_info().rss;t=time.perf_counter()
    models={e['model_id']:json.loads((_in_archive(R.ROOT, e['canonical_path'])).read_text()) for e in policy['models']}
    common=time.perf_counter()-t
    if kind=='members':
        artifacts={name:build_artifact(data,destination/name) for name,data in models.items()}
        out={'members':artifacts,'common_source_read_seconds':common}
    else:
        tu=time.perf_counter();union=R.union_shared.build_union(models);union_seconds=time.perf_counter()-tu
        coordinates=destination/'union_coordinates.json';ts=time.perf_counter();R.write_json(coordinates,union)
        serialize=time.perf_counter()-ts
        artifact=build_artifact(union['union_model'],destination/'union')
        out={'artifact':artifact,'coordinates_path':R.relative(coordinates),'coordinates_sha256':R.sha(coordinates),
          'union_and_masks_seconds':union_seconds,'union_coordinates_serialization_seconds':serialize,'common_source_read_seconds':common}
    out.update({'state':'completed','preparation_total_seconds':time.perf_counter()-t,
      'baseline_rss_bytes':baseline,'process_peak_rss_bytes':int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)})
    R.write_json(destination/(kind+'_preparation.json'),out)


def prepare_packages(policy,destination,policy_hash):
    for kind in ['members','union']:
        command=[sys.executable,str(Path(__file__)),'--kind',kind,'--destination',str(destination),'--limit',str(len(policy['models']))]
        with (destination/(kind+'_preparation.log')).open('w') as stream:
            subprocess.run(command,cwd=R.ROOT,stdout=stream,stderr=subprocess.STDOUT,check=True)
    members=json.loads((destination/'members_preparation.json').read_text())
    union=json.loads((destination/'union_preparation.json').read_text())
    R.write_json(destination/'manifest.json',{'state':'completed','policy_sha256':policy_hash,
      'members':members['members'],'member_package':{k:v for k,v in members.items() if k!='members'},'union':union})


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--kind',choices=['members','union'],required=True)
    p.add_argument('--destination',type=Path,required=True);p.add_argument('--limit',type=int)
    a=p.parse_args();prepare_one(a.kind,a.destination,a.limit)
