#!/usr/bin/env python3
"""Bounded cohort feasibility experiment, with independent LP checks.

Use python from the repository root. prepare freezes the available canonical
models and query choices before timing. run executes order-rotated fresh
processes; workers share a compute lock with the yeast diagnostic. This is
an own-framework workflow comparison, not the frozen-matrix architecture test.
No engine or previous campaign output is modified.
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import hashlib
import importlib.metadata
import json
import logging
import os
from pathlib import Path

from stoika.repo_root import source_revision
import platform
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
CFG = ROOT / 'configs/strata/cohort/original'
OUT = ROOT / 'results/strata/cohort/original'
PROFILE = {'Threads': 1, 'Method': 1, 'Presolve': -1, 'Seed': 0,
           'FeasibilityTol': 1e-7, 'OptimalityTol': 1e-7,
           'LPWarmStart': 2, 'TimeLimit': 30.0, 'OutputFlag': 0}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def relative(path):
    return str(Path(path).resolve().relative_to(ROOT))


def environment():
    packages = {}
    for name in ('cobra', 'stoika', 'optlang', 'gurobipy', 'numpy', 'scipy', 'psutil'):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = None
    engine_hashes = {relative(p): sha(p) for p in sorted((ROOT / 'src/stoika').rglob('*.py'))}
    return {'python': sys.version, 'executable': sys.executable,
            'platform': platform.platform(), 'cpu_count': os.cpu_count(),
            'affinity': sorted(os.sched_getaffinity(0)), 'packages': packages,
            'git_head': source_revision(ROOT),
            'engine_source_tree_sha256': hashlib.sha256(json.dumps(engine_hashes, sort_keys=True).encode()).hexdigest(),
            'tracked_worktree_diff_sha256': (hashlib.sha256(subprocess.check_output(['git', 'diff', '--', 'src'], cwd=ROOT)).hexdigest()
                                             if source_revision(ROOT) else None)}


def prepare(registry):
    from union_model import build_union
    if (CFG / 'pilot_policy.json').exists():
        raise RuntimeError('Frozen pilot_policy.json already exists; preserve this version.')
    registry = Path(registry).resolve()
    source = json.loads(registry.read_text())
    if isinstance(source, dict) and source.get('acquisition_complete') is False:
        raise ValueError('Acquisition is incomplete; do not freeze a partially acquired cohort.')
    entries = source['models'] if isinstance(source, dict) else source
    selected, exclusions, models = [], [], {}
    for entry in entries:
        name = entry['model_id']
        if entry.get('acquisition_status', 'ready') != 'ready':
            exclusions.append({'model_id': name, 'reasons': ['source_acquisition_or_format_failure'],
                               'acquisition_status': entry.get('acquisition_status'),
                               'detail': entry.get('error', entry.get('acquisition_error', entry.get('load_error')))})
            continue
        path = _in_archive(ROOT, entry['canonical_path'])
        model = json.loads(path.read_text())
        reasons = []
        objective = {r['id']: float(r.get('objective_coefficient', 0))
                     for r in model['reactions'] if r.get('objective_coefficient', 0)}
        if not objective:
            reasons.append('source_has_no_objective')
        if model.get('objective_direction', 'max') != 'max':
            reasons.append('source_objective_not_maximization')
        tiny = [(r['id'], m, c) for r in model['reactions']
                for m, c in r['metabolites'].items() if 0 < abs(c) <= 1e-9]
        if tiny:
            reasons.append('source_coefficients_at_or_below_STRATA_pruning_threshold')
        queries = [{'name': 'growth', 'coefficients': objective, 'state': 'selected'}]
        for target, aliases in [('acetate', ['EX_ac(e)', 'EX_ac_e', 'EX_ac[e]', 'EX_ac_e_']),
                                ('butyrate', ['EX_but(e)', 'EX_but_e', 'EX_but[e]', 'EX_but_e_'])]:
            candidates = [r for r in model['reactions'] if r['id'] in aliases
                          and len(r['metabolites']) == 1]
            if len(candidates) == 1:
                rxn = candidates[0]
                stoich = float(next(iter(rxn['metabolites'].values())))
                if stoich == 0:
                    queries.append({'name': target, 'state': 'unavailable', 'reason': 'zero_exchange_stoichiometry'})
                else:
                    queries.append({'name': target, 'state': 'selected',
                                    'coefficients': {rxn['id']: -stoich},
                                    'reaction': rxn['id'], 'exchange_coefficient': stoich})
            else:
                queries.append({'name': target, 'state': 'unavailable',
                                'reason': 'no_unique_prespecified_exchange', 'candidate_ids': aliases})
        if reasons:
            exclusions.append({'model_id': name, 'reasons': reasons, 'tiny_coefficients': tiny})
            continue
        selected.append({'model_id': name, 'canonical_path': relative(path),
                         'canonical_sha256': sha(path), 'queries': queries,
                         'reactions': len(model['reactions']), 'metabolites': len(model['metabolites'])})
        models[name] = model
    if not selected:
        raise ValueError(f'No qualified models: {exclusions}')
    union = build_union(models)
    policy = {'schema_version': 1, 'state': 'frozen_before_timing',
              'purpose': 'feasibility of distinct-model LP capability screening; no clinical or experimental validation claim',
              'source_registry': relative(registry), 'source_registry_sha256': sha(registry),
              'models': selected, 'exclusions': exclusions,
              'source_conditions': 'source canonical bounds and biomass objective unchanged; source conversion excluded',
              'query_budgets': [1, 3], 'growth_fraction': 0.9,
              'growth_floor_allowance': 1e-7,
              'repetitions': 3, 'passes': 2,
              'frameworks': ['cobra', 'strata'],
              'strategies': ['reconstruct', 'cache', 'union'], 'solver_profile': PROFILE,
              'representation': 'compact split forward/reverse fluxes in both frameworks',
              'return_contract': 'status, scalar objective, complete active member net flux and common source-matrix audit',
              'audit_absolute_tolerance': 1e-6,
              'timing_boundary': 'in-process cohort after framework imports; includes canonical reads, union/mask construction, builds, switches, solves, active-flux extraction and independent checking',
              'compute_lock': '/tmp/strata_pilot_compute.lock',
              'selection_note': 'all acquired models qualified structurally before solves; failed or unavailable outcomes retained',
              'execution_order': 'frameworks interleaved within strategy; two-position rotation by repetition, reversed in odd repetitions',
              'negative_growth_policy': 'growth LP has disabled floor; product queries skipped if maximal growth is negative',
              'union_diagnostics': union['diagnostics'],
              'script_sha256': {relative(p): sha(p) for p in [Path(__file__), HERE / 'union_model.py']}}
    write_json(CFG / 'pilot_policy.json', policy)
    write_json(OUT / 'qualification.json', {'models': selected, 'exclusions': exclusions,
                                          'union_diagnostics': union['diagnostics']})
    print(json.dumps({'selected': len(selected), 'excluded': len(exclusions),
                      'union_reactions': len(union['reaction_ids']), 'policy': relative(CFG / 'pilot_policy.json')}))


class NativeLP:
    """Own-framework construction; common native operations and output contract."""

    def __init__(self, framework, path, data):
        import gurobipy as gp
        import numpy as np
        self.framework = framework
        self.source = data
        t = time.perf_counter()
        if framework == 'cobra':
            import cobra
            cobra.Configuration().solver = 'gurobi'
            self.owner = cobra.io.load_json_model(str(path))
            self.gm = self.owner.solver.problem
            self.gm.update()
            handles = {r.id: (r.forward_variable.name, r.reverse_variable.name)
                       for r in self.owner.reactions}
        else:
            from stoika.io.json_importer import load_model_from_json
            from stoika.optim.problem_builder import ProblemBuilder
            from stoika.solvers import GurobiInterface
            from stoika.solvers.config import SolverConfig
            self.biology = load_model_from_json(str(path))
            problem = ProblemBuilder().build_fba_problem(self.biology, representation='expression_net')
            self.owner = GurobiInterface(model_name='cohort_pilot')
            self.owner.build_problem_from_abstract(problem, config=SolverConfig(
                solver_specific_params={'gurobi': PROFILE}, output_verbosity_level=0))
            self.gm = self.owner._solver_problem
            self.gm.update()
            handles = {r.id: (r.forward_variable_name, r.reverse_variable_name) for r in self.biology.reactions}
        for key, value in PROFILE.items():
            self.gm.setParam(key, value)
        self.profile_readback = {key: self.gm.getParamInfo(key)[2] for key in PROFILE}
        if self.profile_readback != PROFILE:
            raise ValueError('Native solver profile read-back mismatch')
        self.ids = [r['id'] for r in data['reactions']]
        self.rindex = {rid: i for i, rid in enumerate(self.ids)}
        self.forward = [self.gm.getVarByName(handles[rid][0]) for rid in self.ids]
        self.reverse = [self.gm.getVarByName(handles[rid][1]) for rid in self.ids]
        self.variables = self.forward + self.reverse
        self.construction_seconds = time.perf_counter() - t
        tgate = time.perf_counter()
        self.validate_input()
        self.input_gate_seconds = time.perf_counter() - tgate
        self.floor = self.gm.addConstr(gp.LinExpr() >= 0, name='COHORT_GROWTH_FLOOR')
        self.floor_vector = np.zeros(len(self.ids))
        self.gm.update()
        self.build_seconds = time.perf_counter() - t

    def validate_input(self):
        """Check full finite-bounded split LP against source, independent of solving."""
        import numpy as np
        from scipy.sparse import coo_matrix
        gm = self.gm
        rows = gm.getConstrs()
        row_names = {r.ConstrName: r.index for r in rows}
        ri, ci, values = [], [], []
        expected_obj = np.zeros(gm.NumVars)
        for reaction, f, r in zip(self.source['reactions'], self.forward, self.reverse):
            lo, hi = reaction['lower_bound'], reaction['upper_bound']
            assert [f.LB, f.UB, r.LB, r.UB] == [max(0, lo), max(0, hi), max(0, -hi), max(0, -lo)]
            assert f.VType == r.VType == 'C'
            c = float(reaction.get('objective_coefficient', 0))
            expected_obj[f.index], expected_obj[r.index] = c, -c
            for mid, coefficient in reaction['metabolites'].items():
                if coefficient == 0:
                    continue
                name = mid if self.framework == 'cobra' else f'stoich_{mid}'
                idx = row_names[name]
                ri.extend([idx, idx]); ci.extend([f.index, r.index]); values.extend([coefficient, -coefficient])
        expected = coo_matrix((values, (ri, ci)), shape=(gm.NumConstrs, gm.NumVars)).tocsr()
        delta = gm.getA() - expected
        assert not delta.nnz or np.max(np.abs(delta.data)) == 0, 'Native/source coefficient mismatch'
        assert all(row.Sense == '=' and row.RHS == 0 for row in rows), 'Unexpected native row'
        assert gm.NumVars == 2 * len(self.ids) and gm.NumGenConstrs == gm.NumSOS == 0
        assert np.array_equal(gm.getAttr('Obj', gm.getVars()), expected_obj), 'Objective mismatch'
        assert gm.ModelSense == -1 and gm.ObjCon == 0
        self.input_gate = {'state': 'passed_exact_source_split_lp', 'variables': gm.NumVars,
                           'rows': gm.NumConstrs, 'nonzeros': gm.NumNZs,
                           'solver_profile_readback': self.profile_readback}

    def switch(self, bounds, growth):
        import gurobipy as gp
        import numpy as np
        a = np.asarray(bounds, dtype=float)
        lower = np.concatenate([np.maximum(a[:, 0], 0), np.maximum(-a[:, 1], 0)])
        upper = np.concatenate([np.maximum(a[:, 1], 0), np.maximum(-a[:, 0], 0)])
        self.gm.setAttr('LB', self.variables, lower.tolist())
        self.gm.setAttr('UB', self.variables, upper.tolist())
        new = np.asarray(growth, dtype=float)
        changed = np.flatnonzero(new != self.floor_vector)
        if len(changed):
            for i in changed:
                self.gm.chgCoeff(self.floor, self.forward[i], new[i])
                self.gm.chgCoeff(self.floor, self.reverse[i], -new[i])
        self.floor_vector = new
        self.floor.RHS = -gp.GRB.INFINITY
        self.gm.update()
        assert np.array_equal(self.gm.getAttr('LB', self.variables), lower), 'Switched lower bound mismatch'
        assert np.array_equal(self.gm.getAttr('UB', self.variables), upper), 'Switched upper bound mismatch'
        row = self.gm.getRow(self.floor)
        actual = {row.getVar(i).index: row.getCoeff(i) for i in range(row.size())}
        expected = {}
        for i in np.flatnonzero(new):
            expected[self.forward[i].index], expected[self.reverse[i].index] = new[i], -new[i]
        assert actual == expected and self.floor.RHS <= -gp.GRB.INFINITY, 'Switched floor mismatch'
        self.switch_gate = 'passed_exact_all_columns_and_floor'

    def objective(self, coefficients):
        import numpy as np
        c = np.asarray(coefficients, dtype=float)
        self.gm.setAttr('Obj', self.variables, np.concatenate([c, -c]).tolist())
        self.gm.ModelSense = -1
        self.gm.update()
        assert np.array_equal(self.gm.getAttr('Obj', self.variables), np.concatenate([c, -c]))

    def close(self):
        self.gm.dispose()


def source_matrix(data):
    import numpy as np
    from scipy.sparse import coo_matrix
    mids = {m['id']: i for i, m in enumerate(data['metabolites'])}
    rr, cc, vv = [], [], []
    for j, reaction in enumerate(data['reactions']):
        for mid, value in reaction['metabolites'].items():
            rr.append(mids[mid]); cc.append(j); vv.append(value)
    return (coo_matrix((vv, (rr, cc)), shape=(len(mids), len(data['reactions']))).tocsr(),
            np.array([r['lower_bound'] for r in data['reactions']]),
            np.array([r['upper_bound'] for r in data['reactions']]))


def evaluate(lp, entry, data, mapping, budget, policy, matrix):
    import gurobipy as gp
    import numpy as np
    queries = entry['queries'][:budget]
    indices = [lp.rindex[mapping[r['id']]] for r in data['reactions']]
    growth = np.zeros(len(lp.ids))
    for rid, coefficient in entry['queries'][0]['coefficients'].items():
        growth[lp.rindex[mapping[rid]]] = coefficient
    lp.floor.RHS = -gp.GRB.INFINITY
    lp.gm.update()
    results = []
    accepted_growth = None
    S, lower, upper = matrix
    for query in queries:
        if query['state'] != 'selected':
            results.append({'query': query['name'], 'state': 'unavailable', 'reason': query['reason']})
            continue
        if query['name'] != 'growth' and accepted_growth is None:
            results.append({'query': query['name'], 'state': 'not_run', 'reason': 'growth_not_qualified'})
            continue
        started = time.perf_counter()
        c = np.zeros(len(lp.ids))
        for rid, coefficient in query['coefficients'].items():
            c[lp.rindex[mapping[rid]]] = coefficient
        lp.objective(c)
        t = time.perf_counter()
        lp.gm.optimize()
        solve_wall = time.perf_counter() - t
        record = {'query': query['name'], 'status': int(lp.gm.Status),
                  'solver_seconds': lp.gm.Runtime, 'solve_wall_seconds': solve_wall,
                  'iterations': lp.gm.IterCount, 'state': 'no_accepted_solution'}
        if lp.gm.SolCount:
            t = time.perf_counter()
            f = np.asarray(lp.gm.getAttr('X', [lp.forward[i] for i in indices]))
            r = np.asarray(lp.gm.getAttr('X', [lp.reverse[i] for i in indices]))
            flux = f - r
            coefficients = c[indices]
            biological_growth = float(growth[indices] @ flux)
            floor_value = None if query['name'] == 'growth' else lp.floor.RHS
            audit = {'row_residual': float(np.max(np.abs(S @ flux), initial=0)),
                     'bound_violation': float(max(0, np.max(lower - flux, initial=0), np.max(flux - upper, initial=0))),
                     'native_bound_violation_all_columns': lp.gm.BoundVio,
                     'objective_error': abs(float(coefficients @ flux) - lp.gm.ObjVal),
                     'growth_floor_violation': 0.0 if floor_value is None else max(0.0, floor_value - biological_growth)}
            accepted = lp.gm.Status == gp.GRB.OPTIMAL and max(audit.values()) <= policy['audit_absolute_tolerance']
            record.update({'objective': lp.gm.ObjVal, 'biomass_value': biological_growth,
                           'floor': floor_value, 'audit': audit,
                           'returned_flux_count': len(flux),
                           'net_flux_source_reaction_order': flux.tolist(),
                           'extraction_and_audit_seconds': time.perf_counter() - t,
                           'state': 'accepted_optimal' if accepted else 'unqualified_solution'})
            if query['name'] == 'growth' and accepted and lp.gm.ObjVal >= 0:
                accepted_growth = lp.gm.ObjVal
                lp.floor.RHS = max(0.0, policy['growth_fraction'] * accepted_growth - policy['growth_floor_allowance'])
                lp.gm.update()
        record['checked_answer_seconds'] = time.perf_counter() - started
        results.append(record)
    return results


def worker(framework, strategy, repetition, budget, destination):
    logging.basicConfig(level=logging.ERROR)
    import_start = time.perf_counter()
    import numpy as np
    import psutil
    import gurobipy as gp
    if framework == 'cobra':
        import cobra
        cobra.Configuration().solver = 'gurobi'
    else:
        from stoika.io.json_importer import load_model_from_json
        from stoika.optim.problem_builder import ProblemBuilder
        from stoika.solvers import GurobiInterface
    imports_s = time.perf_counter() - import_start
    policy = json.loads((CFG / 'pilot_policy.json').read_text())
    for path, digest in policy['script_sha256'].items():
        if sha(_in_archive(ROOT, path)) != digest:
            raise ValueError(f'Experiment script changed after freeze: {path}')
    out = {'framework': framework, 'strategy': strategy, 'repetition': repetition,
           'query_budget': budget, 'policy_sha256': sha(CFG / 'pilot_policy.json'),
           'environment': environment(), 'imports_seconds': imports_s, 'records': [],
           'state': 'running', 'solver_profile': PROFILE}
    out['source_hashes'] = {relative(Path(__file__)): sha(Path(__file__)),
                            relative(HERE / 'union_model.py'): sha(HERE / 'union_model.py')}
    # The lock prevents our two concurrent investigations from contaminating
    # each other's timed solver/build windows; waiting is outside all timers.
    with open(policy['compute_lock'], 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        out['baseline_rss_bytes'] = psutil.Process().memory_info().rss
        start = time.perf_counter()
        models, matrices = {}, {}
        for entry in policy['models']:
            path = _in_archive(ROOT, entry['canonical_path'])
            if sha(path) != entry['canonical_sha256']:
                raise ValueError('Canonical source changed after freeze')
            models[entry['model_id']] = json.loads(path.read_text())
            matrices[entry['model_id']] = source_matrix(models[entry['model_id']])
        out['common_input_and_audit_setup_seconds'] = time.perf_counter() - start
        cache, union, union_lp = {}, None, None
        try:
            if strategy == 'union':
                from union_model import build_union
                t = time.perf_counter()
                union = build_union(models)
                out['union_and_masks_seconds'] = time.perf_counter() - t
                union_path = destination.parent / f'{destination.stem}_union.json'
                t = time.perf_counter()
                write_json(union_path, union['union_model'])
                out['union_serialization_seconds'] = time.perf_counter() - t
                union_lp = NativeLP(framework, union_path, union['union_model'])
                out['union_build_seconds'] = union_lp.build_seconds
                out['union_construction_seconds'] = union_lp.construction_seconds
                out['union_input_gate_seconds'] = union_lp.input_gate_seconds
                out['union_input_gate'] = union_lp.input_gate
                out['union_diagnostics'] = {key: union['diagnostics'][key] for key in
                                            ['member_count', 'union_reactions', 'union_metabolites', 'union_nonzeros']}
            out['setup_seconds'] = time.perf_counter() - start
            for pass_id in range(policy['passes']):
                tpass = time.perf_counter()
                for entry in policy['models']:
                    name = entry['model_id']; data = models[name]
                    tmodel = time.perf_counter()
                    build_s = 0.0
                    construction_s = gate_s = 0.0
                    if strategy == 'union':
                        lp = union_lp
                        member = union['members'][name]
                        mapping = member['reaction_map']
                        bounds, growth = member['bounds'], member['objective']
                    else:
                        mapping = {r['id']: r['id'] for r in data['reactions']}
                        bounds = [[r['lower_bound'], r['upper_bound']] for r in data['reactions']]
                        growth = [r.get('objective_coefficient', 0) for r in data['reactions']]
                        if strategy == 'cache' and name in cache:
                            lp = cache[name]
                        else:
                            lp = NativeLP(framework, _in_archive(ROOT, entry['canonical_path']), data)
                            build_s = lp.build_seconds
                            construction_s, gate_s = lp.construction_seconds, lp.input_gate_seconds
                            if strategy == 'cache':
                                cache[name] = lp
                    t = time.perf_counter()
                    lp.switch(bounds, growth)
                    switch_s = time.perf_counter() - t
                    answers = evaluate(lp, entry, data, mapping, budget, policy, matrices[name])
                    out['records'].append({'pass': pass_id, 'model_id': name,
                                           'build_seconds': build_s, 'switch_seconds': switch_s,
                                           'construction_seconds': construction_s, 'input_gate_seconds': gate_s,
                                           'switch_gate': lp.switch_gate,
                                           'model_total_seconds': time.perf_counter() - tmodel,
                                           'input_gate': lp.input_gate, 'answers': answers})
                    if strategy == 'reconstruct':
                        lp.close(); del lp
                out.setdefault('pass_seconds', []).append(time.perf_counter() - tpass)
            out['cohort_resident_seconds'] = time.perf_counter() - start
            out['state'] = 'completed'
            out['rss_after_cohort_bytes'] = psutil.Process().memory_info().rss
            out['process_peak_rss_bytes'] = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)
        except Exception as exc:
            out['state'] = 'failed'
            out['error'] = type(exc).__name__ + ': ' + str(exc)
            out['traceback'] = traceback.format_exc()
            out['failed_member'] = locals().get('name')
            out['failed_pass'] = locals().get('pass_id')
        finally:
            cleanup_start = time.perf_counter()
            for lp in cache.values():
                with contextlib.suppress(Exception):
                    lp.close()
            if union_lp is not None:
                with contextlib.suppress(Exception):
                    union_lp.close()
            out['final_cleanup_seconds'] = time.perf_counter() - cleanup_start
            out['cohort_total_seconds'] = time.perf_counter() - start
    write_json(destination, out)
    print(json.dumps({'state': out['state'], 'file': relative(destination),
                      'seconds': out.get('cohort_total_seconds'), 'error': out.get('error')}), flush=True)
    return 0 if out['state'] == 'completed' else 1


def run(smoke=False):
    policy = json.loads((CFG / 'pilot_policy.json').read_text())
    output = OUT / ('smoke' if smoke else 'raw')
    output.mkdir(parents=True, exist_ok=True)
    manifest = output / 'manifest.json'
    if manifest.exists():
        print('Manifest exists; preserving completed campaign:', manifest)
        return
    tasks = []
    arms = [(f, s) for s in policy['strategies'] for f in policy['frameworks']]
    for repetition in range(1 if smoke else policy['repetitions']):
        offset = 2 * repetition % len(arms)
        ordered = arms[offset:] + arms[:offset]
        if repetition % 2:
            ordered = list(reversed(ordered))
        for budget in ([1] if smoke else policy['query_budgets']):
            for framework, strategy in ordered:
                tasks.append((framework, strategy, repetition, budget))
    failures = []
    for framework, strategy, repetition, budget in tasks:
        path = output / f'{framework}__{strategy}__q{budget}__r{repetition}.json'
        if path.exists():
            record = json.loads(path.read_text())
            if record.get('state') == 'completed':
                print('Preserved existing completed trial:', path.name, flush=True)
                continue
            raise RuntimeError(f'Existing incomplete trial must be reviewed before retry: {path}')
        cmd = [sys.executable, str(Path(__file__).resolve()), 'worker',
               '--framework', framework, '--strategy', strategy, '--repetition', str(repetition),
               '--budget', str(budget), '--out', str(path)]
        print('START', path.name, flush=True)
        with path.with_suffix('.log').open('w') as log:
            result = subprocess.run(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT,
                                    env={**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'})
        print('END', path.name, 'exit', result.returncode, flush=True)
        if result.returncode:
            failures.append(path.name)
            if smoke:
                break
    write_json(manifest, {'state': 'completed' if not failures else 'completed_with_failures',
                          'policy_sha256': sha(CFG / 'pilot_policy.json'),
                          'planned_trials': len(tasks), 'failed_trials': failures,
                          'raw_files': [p.name for p in sorted(output.glob('*__*.json')) if not p.stem.endswith('_union')]})


def selfcheck():
    """Small solver integration check, independent of cohort selection/results."""
    import copy
    from union_model import build_union
    models = {}
    base = {'id': 'fixture_a', 'name': 'diagnostic fixture', 'version': '1', 'genes': [],
            'compartments': {'c': 'cytosol', 'e': 'extracellular'},
            'metabolites': [{'id': 'a_c', 'name': 'a', 'compartment': 'c'},
                            {'id': 'ac_e', 'name': 'acetate', 'compartment': 'e'}],
            'reactions': [
                {'id': 'SRC', 'metabolites': {'a_c': 1}, 'lower_bound': 0, 'upper_bound': 10},
                {'id': 'BIO', 'metabolites': {'a_c': -1}, 'lower_bound': 0, 'upper_bound': 100, 'objective_coefficient': 1},
                {'id': 'AC', 'metabolites': {'a_c': -1, 'ac_e': 1}, 'lower_bound': 0, 'upper_bound': 100},
                {'id': 'EX_ac[e]', 'metabolites': {'ac_e': -1}, 'lower_bound': 0, 'upper_bound': 100}]}
    for reaction in base['reactions']:
        reaction.update({'name': reaction['id'], 'gene_reaction_rule': ''})
    models['a'] = base
    models['b'] = copy.deepcopy(base)
    models['b']['id'] = 'fixture_b'
    models['b']['reactions'][0].update({'lower_bound': 1, 'upper_bound': 6})
    models['b']['reactions'][1]['metabolites']['a_c'] = -2
    directory = OUT / 'selfcheck'
    for name, data in models.items():
        write_json(directory / f'{name}.json', data)
    union = build_union(models)
    write_json(directory / 'union.json', union['union_model'])
    policy = {'growth_fraction': 0.9, 'growth_floor_allowance': 1e-7, 'audit_absolute_tolerance': 1e-6}
    records = []
    with open('/tmp/strata_pilot_compute.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for framework in ['cobra', 'strata']:
            for shared in [False, True]:
                lp = NativeLP(framework, directory / 'union.json', union['union_model']) if shared else None
                for name in ['b', 'a', 'b']:
                    data = models[name]
                    if shared:
                        member = union['members'][name]
                        mapping, bounds, growth = member['reaction_map'], member['bounds'], member['objective']
                    else:
                        lp = NativeLP(framework, directory / f'{name}.json', data)
                        mapping = {r['id']: r['id'] for r in data['reactions']}
                        bounds = [[r['lower_bound'], r['upper_bound']] for r in data['reactions']]
                        growth = [r.get('objective_coefficient', 0) for r in data['reactions']]
                    lp.switch(bounds, growth)
                    entry = {'queries': [{'name': 'growth', 'state': 'selected', 'coefficients': {'BIO': 1}},
                                         {'name': 'acetate', 'state': 'selected', 'coefficients': {'EX_ac[e]': 1}}]}
                    answers = evaluate(lp, entry, data, mapping, 2, policy, source_matrix(data))
                    expected = [10, 1.0000001] if name == 'a' else [3, 0.6000002]
                    for answer, value in zip(answers, expected):
                        assert answer['state'] == 'accepted_optimal' and abs(answer['objective'] - value) < 1e-6, answer
                    records.append({'framework': framework, 'union': shared, 'model': name, 'answers': answers})
                    if not shared:
                        lp.close()
                if shared:
                    lp.close()
    write_json(directory / 'checks.json', {'state': 'passed', 'cases': records})
    print(json.dumps({'state': 'passed', 'cases': len(records), 'output': relative(directory / 'checks.json')}))


def preflight(limit):
    """Check real source import/matrix identity before freezing; no optimizations."""
    registry = json.loads((_in_archive(ROOT, (CFG / 'cohort_registry.json').relative_to(ROOT))).read_text())
    entries = [e for e in registry['models'] if e.get('acquisition_status') == 'ready'][:limit]
    checks = []
    with open('/tmp/strata_pilot_compute.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for entry in entries:
            path = _in_archive(ROOT, entry['canonical_path'])
            data = json.loads(path.read_text())
            for framework in ['cobra', 'strata']:
                lp = NativeLP(framework, path, data)
                checks.append({'model_id': entry['model_id'], 'framework': framework, 'gate': lp.input_gate})
                lp.close()
    write_json(OUT / 'selfcheck/source_input_gates.json', {'state': 'passed', 'checks': checks, 'numerical_optimizations': 0})
    print(json.dumps({'state': 'passed', 'checks': len(checks), 'numerical_optimizations': 0}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('selfcheck')
    p = sub.add_parser('preflight'); p.add_argument('--limit', type=int, default=4)
    p = sub.add_parser('prepare'); p.add_argument('--registry', default=str(_in_archive(ROOT, (CFG / 'cohort_registry.json').relative_to(ROOT))))
    p = sub.add_parser('run'); p.add_argument('--smoke', action='store_true')
    p = sub.add_parser('worker')
    p.add_argument('--framework', choices=['cobra', 'strata'], required=True)
    p.add_argument('--strategy', choices=['reconstruct', 'cache', 'union'], required=True)
    p.add_argument('--repetition', type=int, required=True)
    p.add_argument('--budget', type=int, required=True)
    p.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.command == 'selfcheck':
        selfcheck()
    elif args.command == 'preflight':
        preflight(args.limit)
    elif args.command == 'prepare':
        prepare(args.registry)
    elif args.command == 'run':
        run(args.smoke)
    else:
        return worker(args.framework, args.strategy, args.repetition, args.budget, args.out)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
