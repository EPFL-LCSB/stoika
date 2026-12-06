#!/usr/bin/env python
"""Count distinct counted supports N(C) versus the participation union.

N(C) is the number of distinct supports (sets of counted reactions active at
|v| >= epsilon) of feasible points with at most C counted active reactions.
It counts every such support, minimal or not.

* ``enumerate``: one OS process per (family, C). Builds the sanctioned linear
  two-way activity model (LinearActivityBackend), drops certified zero
  columns, runs a same-engine union-expansion loop, then a Gurobi solution
  pool (PoolSearchMode=2). Every pool member is audited numerically and
  projected to its support. All counts are NUMERICAL.
* ``audit``: exact Z3 + Fraction audit of counted supports in a spawn pool.
  Only these are exact positives.
* ``spectrum``: numerical min sum z subject to z_j = 1 per candidate.
* ``schedule``: launches the above as separate OS processes inside the CPU
  budget and deadline, recording every PID.
* ``summarize``: summary.json and README.md.

Gurobi runs only in ``enumerate``/``spectrum`` processes; audit workers are
spawned (never forked) and never create a Gurobi environment.
"""
from __future__ import annotations

import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import datetime as dt
from fractions import Fraction
import gzip
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
CONFIG = REPO / 'configs/census/support_count.json'


# ---------------------------------------------------------------- utilities
def load(path):
    path = Path(path)
    if path.name.endswith('.gz'):
        with gzip.open(path, 'rt') as stream:
            return json.load(stream)
    return json.loads(path.read_text())


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(value, indent=1, sort_keys=True, default=str) + '\n').encode()
    temp = path.with_name(path.name + '.tmp')
    if path.name.endswith('.gz'):
        with temp.open('wb') as stream, gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0) as gz:
            gz.write(raw)
    else:
        temp.write_bytes(raw)
    temp.replace(path)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def utc():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def plan():
    return load(CONFIG)


def out_dir(cfg):
    return REPO / cfg['out']


def deadline_ts(cfg):
    return dt.datetime.fromisoformat(cfg['resources']['deadline_local']).timestamp()


def support_key(support):
    return '|'.join(sorted(support))


def free_disk_gb():
    return shutil.disk_usage(REPO).free / 1e9


# ------------------------------------------------- certified zero columns
def reduce_columns(data):
    """Drop columns fixed at [0, 0]; refuse if an emptied row excludes 0."""
    if data.get('indicators'):
        raise ValueError('Indicators are not expected in these FBA families')
    zero = {v['name'] for v in data['variables'] if v['lb'] == 0 and v['ub'] == 0}
    rows, emptied = [], []
    for row in data['constraints']:
        expression = {j: c for j, c in row['expression'].items() if j not in zero and c}
        if not expression:
            if (row['lb'] is not None and row['lb'] > 0) or (row['ub'] is not None and row['ub'] < 0):
                raise ValueError('Emptied row excludes zero: ' + row['name'])
            emptied.append(row['name'])
            continue
        rows.append({'name': row['name'], 'expression': expression, 'lb': row['lb'], 'ub': row['ub']})
    variables = [dict(v) for v in data['variables'] if v['name'] not in zero]
    reduced = {'name': data['name'] + '__zero_columns_dropped', 'variables': variables,
               'constraints': rows, 'indicators': []}
    from census_union_thermo import digest as frozen_digest
    reduced['sha256'] = frozen_digest(reduced)
    info = {'source_sha256': data['sha256'], 'dropped_zero_columns': len(zero),
            'emptied_rows_zero_feasible': len(emptied), 'kept_variables': len(variables),
            'kept_rows': len(rows), 'reduced_sha256': reduced['sha256']}
    return reduced, info


def family_model_inputs(cfg, family):
    bundle = load(REPO / cfg['families'][family]['bundle'])
    reduced, info = reduce_columns(bundle['data'])
    kept = {v['name'] for v in reduced['variables']}
    counted = [j for j in bundle['counted'] if j in kept]
    info['possible_counted'] = len(counted)
    return bundle, reduced, counted, info


def make_policy(cfg, threads):
    from census_linear_activity import LinearNumericalPolicy
    g = cfg['gurobi']
    return LinearNumericalPolicy(feasibility_tol=g['FeasibilityTol'], optimality_tol=g['OptimalityTol'],
                                 integrality_tol=g['IntFeasTol'], mip_gap=g['MIPGap'], mip_gap_abs=g['MIPGapAbs'],
                                 threads=threads, seed=g['Seed'], presolve=g['Presolve'],
                                 numeric_focus=g['NumericFocus'], activity_eps=cfg['epsilon'], output_flag=0)


def build_model(reduced, counted, policy, env, case_id):
    """The sanctioned linear two-way activity formulation, built by its own backend."""
    from census_linear_activity import LinearActivityBackend
    from census_reference import Case
    bounds = {v['name']: (v['lb'], v['ub']) for v in reduced['variables']}
    case = Case(case_id, {j: ({}, float(bounds[j][0]), float(bounds[j][1])) for j in counted},
                tuple(counted), ('none', 0.0))
    backend = LinearActivityBackend(reduced, arm='fba')
    m, v, z = backend.build(case, policy, env)
    if m.getGenConstrs():
        raise RuntimeError('Activity indicator constraints remain in the model')
    return m, v, z, case


class NumericalAuditor:
    """Vectorised numerical audit of one model point (tolerance-based, not exact)."""

    def __init__(self, cfg, reduced, counted, m, z):
        import numpy as np
        import scipy.sparse as sp
        self.np = np
        self.eps = cfg['epsilon']
        self.tol = cfg['numerical_audit']['row_and_bound_residual_max']
        self.act_tol = cfg['numerical_audit']['activity_row_violation_max']
        self.int_tol = cfg['numerical_audit']['integrality_max']
        names = [v['name'] for v in reduced['variables']]
        index = {j: i for i, j in enumerate(names)}
        r, c, d = [], [], []
        for i, row in enumerate(reduced['constraints']):
            for j, coefficient in row['expression'].items():
                r.append(i); c.append(index[j]); d.append(coefficient)
        self.A = sp.csr_matrix((d, (r, c)), shape=(len(reduced['constraints']), len(names)))
        inf = float('inf')
        self.row_lb = np.array([-inf if q['lb'] is None else q['lb'] for q in reduced['constraints']])
        self.row_ub = np.array([inf if q['ub'] is None else q['ub'] for q in reduced['constraints']])
        self.var_lb = np.array([-inf if q['lb'] is None else q['lb'] for q in reduced['variables']])
        self.var_ub = np.array([inf if q['ub'] is None else q['ub'] for q in reduced['variables']])
        self.counted = list(counted)
        self.cidx = np.array([index[j] for j in counted])
        self.lbj = self.var_lb[self.cidx]
        self.ubj = self.var_ub[self.cidx]
        self.nbase = len(names)
        self.n = len(counted)
        self.vars = ([m.getVarByName(j) for j in names] + [z[j] for j in counted] +
                     [m.getVarByName('f_' + j) for j in counted] + [m.getVarByName('b_' + j) for j in counted])
        if any(x is None for x in self.vars):
            raise RuntimeError('Missing model variable')

    def read(self, m, attribute):
        return self.np.array(m.getAttr(attribute, self.vars))

    def audit(self, values, ceiling=None):
        np = self.np
        x = values[:self.nbase]
        zv = values[self.nbase:self.nbase + self.n]
        fv = values[self.nbase + self.n:self.nbase + 2 * self.n]
        bv = values[self.nbase + 2 * self.n:]
        ax = self.A @ x
        row = float(max(0., np.max(self.row_lb - ax), np.max(ax - self.row_ub)))
        bound = float(max(0., np.max(self.var_lb - x), np.max(x - self.var_ub)))
        vj = x[self.cidx]
        activity = float(max(0., np.max(self.eps * fv + self.lbj * bv - vj), np.max(vj - self.ubj * fv + self.eps * bv)))
        link = float(np.max(np.abs(zv - fv - bv))) if self.n else 0.
        integrality = float(np.max(np.abs(np.concatenate([zv, fv, bv]) - np.round(np.concatenate([zv, fv, bv])))))
        zsupp = zv > .5
        vsupp = np.abs(vj) >= self.eps - self.act_tol
        failures = []
        if row > self.tol: failures.append('row residual')
        if bound > self.tol: failures.append('bound residual')
        if activity > self.act_tol: failures.append('activity row')
        if link > self.act_tol: failures.append('activity link')
        if integrality > self.int_tol: failures.append('integrality')
        if bool(np.any(zsupp != vsupp)): failures.append('support mismatch')
        size = int(zsupp.sum())
        if ceiling is not None and size > ceiling: failures.append('cardinality')
        return {'valid': not failures, 'failures': failures, 'row': row, 'bound': bound,
                'activity': activity, 'link': link, 'integrality': integrality,
                'mask': zsupp, 'size': size}

    def names(self, mask):
        return [j for j, on in zip(self.counted, mask) if on]


class Polisher:
    """Judge integer patterns on exactly rounded LP completions.

    With ub = 100 and IntFeasTol = 1e-9 a binary at 1e-9 (accepted as 0 by
    the solver) still admits |v| <= ub * 1e-9 = 1e-7 = epsilon: a big-M leak
    of a full floor. Every MILP point is therefore re-solved as an LP with its
    (z, f, b) pattern fixed exactly; LP infeasibility marks it spurious.
    """

    def __init__(self, cfg, reduced, counted, policy, env, case_id, log_path, ledger, time_limit=120.):
        import gurobipy as gp
        from gurobipy import GRB
        self.GRB = GRB
        mb, vb, zb, _ = build_model(reduced, counted, policy, env, case_id + '_polish_base')
        mb.setObjective(gp.LinExpr(0.0), GRB.MINIMIZE)
        mb.update()
        self.lp = mb.relax()
        self.lp.update()
        apply_params(self.lp, policy, time_limit, log_path)
        self.lp.Params.OutputFlag = 0
        zl = {j: self.lp.getVarByName(zb[j].VarName) for j in counted}
        self.auditor = NumericalAuditor(cfg, reduced, counted, self.lp, zl)
        self.int_vars = self.auditor.vars[self.auditor.nbase:]
        self.ub0 = [x.UB for x in self.int_vars]
        self.n = len(counted)
        self.ledger = ledger
        self.calls = 0
        self.mb = mb

    def _solve(self, stage):
        with self.ledger.call(stage=stage, kind='lp') as rec:
            self.lp.optimize()
            rec.done(status=str(self.lp.Status), runtime_sec=self.lp.Runtime)
        self.calls += 1
        return self.lp.Status

    def polish(self, int_values, ceiling=None):
        import numpy as np
        r = np.round(np.asarray(int_values)).tolist()
        self.lp.setAttr('LB', self.int_vars, r)
        self.lp.setAttr('UB', self.int_vars, r)
        if self._solve('polish_fixed_pattern') != self.GRB.OPTIMAL:
            return None, None
        values = self.auditor.read(self.lp, 'X')
        return self.auditor.audit(values, ceiling), values

    def subset_feasible(self, zmask):
        """Is there any flux with v_j = 0 for every counted j outside S (no floors)?"""
        on = list(zmask) * 3
        self.lp.setAttr('LB', self.int_vars, [0.] * len(self.int_vars))
        self.lp.setAttr('UB', self.int_vars, [u if keep else 0. for u, keep in zip(self.ub0, on)])
        status = self._solve('subset_lp')
        # Only a definitive INFEASIBLE licenses the subset cut; anything else is
        # treated as feasible, which only weakens the cut to a single pattern.
        return status != self.GRB.INFEASIBLE


class CutEngine:
    """One MILP on the sanctioned model plus globally valid numerical cuts.

    * pattern cut: excludes one rounded (f, b) pattern whose exact LP completion fails;
    * subset cut: sum of z outside S >= 1 when no flux at all has support within S;
    * support cut: excludes exactly one enumerated support S.
    """

    def __init__(self, cfg, reduced, counted, policy, env, case_id, log_path, ledger, *, ceiling, objective):
        import gurobipy as gp
        from gurobipy import GRB
        self.gp, self.GRB = gp, GRB
        self.cfg, self.policy, self.log_path, self.ledger = cfg, policy, log_path, ledger
        self.counted = list(counted)
        self.m, self.v, self.z, _ = build_model(reduced, counted, policy, env, case_id)
        if ceiling is not None:
            self.m.addConstr(gp.quicksum(self.z[j] for j in counted) <= ceiling, name='support_count_ceiling')
        self.m.setObjective(gp.quicksum(self.z[j] for j in counted) if objective == 'min_count' else gp.LinExpr(0.0),
                            GRB.MINIMIZE)
        self.auditor = NumericalAuditor(cfg, reduced, counted, self.m, self.z)
        self.fb = self.auditor.vars[self.auditor.nbase + self.auditor.n:]
        self.polisher = Polisher(cfg, reduced, counted, policy, env, case_id, log_path, ledger)
        self.counts = {'milp': 0, 'iis_cuts': 0, 'pattern_cuts': 0, 'subset_cuts': 0, 'support_cuts': 0}
        self.iis_sizes = []
        self.recheck_events = []
        self.int_milp = self.auditor.vars[self.auditor.nbase:]
        self.milp_sec = 0.

    RECHECK_ROUTES = [{'Cuts': 0}, {'NumericFocus': 0, 'Presolve': -1}]

    def solve(self, time_limit, stage, detail=None):
        """Prescribed settings first; an INFEASIBLE verdict is accepted only if
        every recheck route agrees (the prescribed Presolve=0/NumericFocus=3
        route was observed to return INFEASIBLE on models with feasible points)."""
        from census_reference import STATUS
        apply_params(self.m, self.policy, time_limit, self.log_path)
        self.m.Params.Cuts = -1          # undo any recheck route
        with self.ledger.call(stage=stage, kind='milp', detail=detail or {}) as rec:
            self.m.optimize()
            status = STATUS.get(self.m.Status, f'gurobi_{self.m.Status}')
            rec.done(status=status, runtime_sec=self.m.Runtime)
        self.counts['milp'] += 1
        self.milp_sec += self.m.Runtime
        if self.m.Status == self.GRB.INFEASIBLE:
            for route in self.RECHECK_ROUTES:
                self.m.reset()
                apply_params(self.m, self.policy, time_limit, self.log_path)
                for k, v in route.items():
                    self.m.setParam(k, v)
                with self.ledger.call(stage=stage + '_infeasible_recheck', kind='milp', detail=route) as rec:
                    self.m.optimize()
                    st2 = STATUS.get(self.m.Status, f'gurobi_{self.m.Status}')
                    rec.done(status=st2, runtime_sec=self.m.Runtime)
                self.counts['milp'] += 1
                self.counts['recheck_milp'] = self.counts.get('recheck_milp', 0) + 1
                self.milp_sec += self.m.Runtime
                if self.m.Status != self.GRB.INFEASIBLE:
                    self.counts['wrong_infeasible_prescribed'] = self.counts.get('wrong_infeasible_prescribed', 0) + 1
                    self.recheck_events.append({'stage': stage, 'route': route, 'status': st2,
                                                'sol_count': self.m.SolCount})
                    status = st2 + '_after_recheck'
                    break
        return status

    def classify(self, ceiling):
        """Return ('valid', names, mask, |v| list) or (cut kind, None, None, None)."""
        import numpy as np
        a_ = self.auditor
        raw = a_.read(self.m, 'X')
        a, pv = self.polisher.polish(raw[a_.nbase:], ceiling)
        if a is not None and a['valid']:
            mask = a['mask']
            mags = [abs(float(x)) for x, on in zip(pv[self.polisher.auditor.cidx], mask) if on]
            return 'valid', self.polisher.auditor.names(mask), mask, mags
        if self.polisher.lp.Status == self.GRB.INFEASIBLE:
            terms = self.iis_terms(raw[a_.nbase:])
            if terms:
                self.m.addConstr(self.gp.quicksum(terms) >= 1, name='iis_cut')
                self.counts['iis_cuts'] += 1
                self.iis_sizes.append(len(terms))
                return 'iis_cut', None, None, None
        zmask = np.round(raw[a_.nbase:a_.nbase + a_.n]) > .5
        if not self.polisher.subset_feasible(zmask):
            outside = [self.z[j] for j, on in zip(self.counted, zmask) if not on]
            self.m.addConstr(self.gp.quicksum(outside) >= 1, name='subset_cut')
            self.counts['subset_cuts'] += 1
            return 'subset_cut', None, None, None
        terms = [(1 - w) if val > .5 else w for w, val in zip(self.fb, raw[a_.nbase + a_.n:])]
        self.m.addConstr(self.gp.quicksum(terms) >= 1, name='pattern_cut')
        self.counts['pattern_cuts'] += 1
        return 'pattern_cut', None, None, None

    def iis_terms(self, int_values):
        """Combinatorial cut from an IIS of the infeasible fixed-pattern LP.

        Only the fixed integer bounds that belong to the IIS enter the cut, so
        it excludes every integer pattern that agrees with this one on them
        (each such pattern has the same infeasible LP subsystem).
        """
        import gurobipy as gp
        lp = self.polisher.lp
        try:
            with self.ledger.call(stage='iis', kind='lp_iis') as rec:
                lp.computeIIS()
                rec.done(status='iis', runtime_sec=lp.Runtime)
            lbs = lp.getAttr('IISLB', self.polisher.int_vars)
            ubs = lp.getAttr('IISUB', self.polisher.int_vars)
        except gp.GurobiError:
            return []
        terms = []
        for var, value, il, iu in zip(self.int_milp, int_values, lbs, ubs):
            # Only pattern-specific bounds enter: x <= 0 for a variable fixed
            # at 0 and x >= 1 for one fixed at 1. The natural bounds x >= 0
            # and x <= 1 hold for every pattern and must not enter the cut.
            if round(value) > .5:
                if il:
                    terms.append(1 - var)
            elif iu:
                terms.append(var)
        return terms

    def add_support_cut(self, mask):
        terms = [(1 - self.z[j]) if on else self.z[j] for j, on in zip(self.counted, mask)]
        self.m.addConstr(self.gp.quicksum(terms) >= 1, name='support_cut')
        self.counts['support_cuts'] += 1


def gurobi_env(log_path, cfg):
    import gurobipy as gp
    env = gp.Env(empty=True)
    env.setParam('OutputFlag', 0)
    env.setParam('LogToConsole', 0)
    env.setParam('LogFile', str(log_path))
    env.start()
    return env


def apply_params(m, policy, time_limit, log_path):
    policy.apply(m, time_limit)
    m.Params.DualReductions = 0
    m.Params.OutputFlag = 1
    m.Params.LogToConsole = 0
    m.Params.LogFile = str(log_path)


def to_int(mask):
    return sum(1 << i for i, on in enumerate(mask) if on)


def minimal_count(masks):
    """Inclusion-minimal members of a family of bit masks (python ints)."""
    minimal = []
    for mask in sorted(masks, key=lambda b: (bin(b).count('1'), b)):
        if not any(m & mask == m for m in minimal):
            minimal.append(mask)
    return minimal


def family_summary(counted, found, exhaustive):
    """found: {int mask: |v| list}. Histogram, union, minimal supports, flux profile."""
    masks = sorted(found, key=lambda b: (bin(b).count('1'), b))
    supports = [[counted[i] for i in range(len(counted)) if (b >> i) & 1] for b in masks]
    hist = {}
    for s in supports:
        hist[len(s)] = hist.get(len(s), 0) + 1
    union = sorted(set().union(*map(set, supports))) if supports else []
    profile = {}
    for s, b in zip(supports, masks):
        for j, x in zip(s, found[b]):
            profile[j] = max(profile.get(j, 0.), x)
    out = {'n_supports': len(supports), 'histogram': hist, 'union': union, 'union_size': len(union),
           'min_size': len(supports[0]) if supports else None, 'supports': supports,
           'support_abs_flux_numerical': [found[b] for b in masks],
           'participant_max_abs_flux_numerical': profile, 'minimal_supports': None}
    if exhaustive:
        mins = minimal_count(masks)
        min_union = sorted({counted[i] for b in mins for i in range(len(counted)) if (b >> i) & 1})
        mh = {}
        for b in mins:
            c = bin(b).count('1'); mh[c] = mh.get(c, 0) + 1
        out['minimal_supports'] = {'count': len(mins), 'histogram': mh, 'union': min_union,
                                   'union_size': len(min_union),
                                   'union_reactions_not_in_any_minimal_support': sorted(set(union) - set(min_union)),
                                   'supports': [[counted[i] for i in range(len(counted)) if (b >> i) & 1] for b in mins]}
    return out


# --------------------------------------------------------------- enumerate
def run_enumerate(cfg, family, ceiling, time_limit, expansion_wall, enumeration_wall):
    import gurobipy as gp
    from gurobipy import GRB
    from census_ledger import CensusLedger
    from census_reference import STATUS
    out = out_dir(cfg)
    tag = f'{family}_C{ceiling}'
    dest = out / 'enum' / (tag + '.json.gz')
    if dest.exists():
        print('exists', dest, flush=True); return
    t_wall0 = time.time()
    bundle, reduced, counted, info = family_model_inputs(cfg, family)
    log_path = out / 'gurobi_logs' / (tag + '.log')
    log_path.parent.mkdir(parents=True, exist_ok=True)
    g = cfg['gurobi']
    per_call = cfg['expansion']['per_call_time_limit_sec']
    ledger = CensusLedger.open(out / 'ledgers' / ('enum_' + tag + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__enum__' + tag, call_cap=10 ** 7,
                               wall_cap_sec=max(60., time_limit + expansion_wall + enumeration_wall + 3600))
    record = {'family': family, 'ceiling': ceiling, 'epsilon': cfg['epsilon'], 'reduction': info,
              'bundle': cfg['families'][family]['bundle'], 'bundle_sha256': sha(REPO / cfg['families'][family]['bundle']),
              'formulation': 'LinearActivityBackend (z = f + b; v >= eps f + lb b; v <= ub f - eps b) on the zero-column-reduced frozen data; sum z <= C',
              'labels': {'all_counts': 'NUMERICAL (Gurobi, tolerance-audited fixed-pattern LP completions)',
                         'cut_loop_exhaustive': 'NUMERICAL: the cut-loop MILP became INFEASIBLE',
                         'pool_exhaustive': 'NUMERICAL: pool status OPTIMAL and SolCount < PoolSolutions',
                         'N(C)': 'all distinct supports with at most C counted active reactions, minimal and non-minimal'},
              'started_utc': utc(), 'pid': os.getpid()}
    try:
        env = gurobi_env(log_path, cfg)
        policy = make_policy(cfg, g['Threads'])
        # ------------------------- same-engine expansion loop (objective 0)
        eng = CutEngine(cfg, reduced, counted, policy, env, tag + '_expansion', log_path, ledger,
                        ceiling=ceiling, objective='zero')
        seen, calls, closed, t_exp0 = set(), [], False, time.time()
        unseen_row, t_last_new = None, None
        while True:
            unseen = [j for j in counted if j not in seen]
            if not unseen:
                closed = True; break
            left = expansion_wall - (time.time() - t_exp0)
            if left <= 5:
                break
            if unseen_row is not None:
                eng.m.remove(unseen_row)
            unseen_row = eng.m.addConstr(gp.quicksum(eng.z[j] for j in unseen) >= 1, name='unseen_participant')
            status = eng.solve(min(per_call, left), 'expansion', {'unseen': len(unseen)})
            entry = {'call': len(calls) + 1, 'status': status, 'runtime_sec': eng.m.Runtime,
                     'unseen_before': len(unseen), 'elapsed_sec': time.time() - t_exp0}
            if eng.m.Status == GRB.INFEASIBLE:
                calls.append(entry); closed = True; break
            if eng.m.SolCount == 0:
                calls.append(entry); break
            kind, support, mask, mags = eng.classify(ceiling)
            entry['outcome'] = kind
            if kind == 'valid':
                new = sorted(set(support) - seen)
                entry.update({'support_size': len(support), 'new': new})
                if new:
                    t_last_new = time.time() - t_exp0
                seen |= set(support)
            calls.append(entry)
        record['expansion'] = {'milp_calls': len(calls), 'calls': calls, 'union': sorted(seen),
                               'union_size': len(seen), 'closed_numerically': closed,
                               'discovery_calls': sum(1 for c in calls if c.get('new')),
                               'cut_counts': dict(eng.counts), 'lp_calls': eng.polisher.calls,
                               'time_to_last_new_sec': t_last_new,
                               'time_to_closure_sec': (time.time() - t_exp0) if closed else None,
                               'total_wall_sec': time.time() - t_exp0, 'milp_solver_sec': eng.milp_sec}
        record['expansion']['iis_cut_sizes'] = eng.iis_sizes
        record['expansion']['recheck_events'] = eng.recheck_events
        print(tag, 'expansion', len(calls), 'calls union', len(seen), 'closed', closed, eng.counts, flush=True)
        del eng
        # -------------------------- prescribed solution pool (comparator), plus a Cuts=0 replica
        for pool_key, pool_extra in [('pool', {}), ('pool_cuts0', {'Cuts': 0})]:
            m, v, z, case = build_model(reduced, counted, policy, env, tag)
            m.addConstr(gp.quicksum(z[j] for j in counted) <= ceiling, name='support_count_ceiling')
            m.setObjective(gp.quicksum(z[j] for j in counted), GRB.MINIMIZE)
            auditor = NumericalAuditor(cfg, reduced, counted, m, z)
            apply_params(m, policy, time_limit, log_path)
            m.Params.PoolSearchMode = g['PoolSearchMode']
            m.Params.PoolSolutions = g['PoolSolutions']
            m.Params.PoolGapAbs = float(ceiling)
            m.Params.SoftMemLimit = g['SoftMemLimit_GB']
            for k_, v_ in pool_extra.items():
                m.setParam(k_, v_)
            params = {**policy.read_back(m), 'PoolSearchMode': m.Params.PoolSearchMode,
                      'PoolSolutions': m.Params.PoolSolutions, 'PoolGapAbs': m.Params.PoolGapAbs,
                      'DualReductions': m.Params.DualReductions, 'SoftMemLimit': m.Params.SoftMemLimit,
                      'OptimalityTol': m.Params.OptimalityTol, 'IntegralityFocus': m.Params.IntegralityFocus}
            t_pool0 = time.time()
            with ledger.call(stage='pool', kind='milp_pool', detail={'family': family, 'ceiling': ceiling}) as rec:
                m.optimize()
                status = STATUS.get(m.Status, f'gurobi_{m.Status}')
                rec.done(status=status, runtime_sec=m.Runtime, sol_count=m.SolCount)
            pool_sec = time.time() - t_pool0
            sol_count = m.SolCount
            polisher = Polisher(cfg, reduced, counted, policy, env, tag + '_' + pool_key, log_path, ledger)
            found_pool, raw_valid, raw_fail, pol_fail, lp_bad = {}, 0, {}, {}, 0
            t_read0 = time.time()
            for k in range(sol_count):
                m.Params.SolutionNumber = k
                raw = auditor.read(m, 'Xn')
                ra = auditor.audit(raw, ceiling)
                raw_valid += ra['valid']
                for f in ra['failures']:
                    raw_fail[f] = raw_fail.get(f, 0) + 1
                a, pv = polisher.polish(raw[auditor.nbase:], ceiling)
                if a is None:
                    lp_bad += 1; continue
                if not a['valid']:
                    for f in a['failures']:
                        pol_fail[f] = pol_fail.get(f, 0) + 1
                    continue
                b = to_int(a['mask'])
                mags = [abs(float(x)) for x, on in zip(pv[polisher.auditor.cidx], a['mask']) if on]
                found_pool[b] = [max(p, q) for p, q in zip(found_pool[b], mags)] if b in found_pool else mags
            pool_exh = m.Status == GRB.OPTIMAL and sol_count < g['PoolSolutions']
            ps = family_summary(counted, found_pool, False)
            record[pool_key] = {'status': status, 'extra_params': pool_extra, 'sol_count': sol_count, 'cap': g['PoolSolutions'],
                              'exhaustive_numerical_flag': pool_exh, 'runtime_sec': m.Runtime, 'wall_sec': pool_sec,
                              'read_polish_sec': time.time() - t_read0, 'params': params, 'time_limit': time_limit,
                              'raw_valid_members': raw_valid, 'raw_audit_failures': raw_fail,
                              'polish_lp_not_optimal': lp_bad, 'polished_audit_failures': pol_fail,
                              'n_supports': ps['n_supports'], 'histogram': ps['histogram'],
                              'union': ps['union'], 'union_size': ps['union_size'],
                              'support_keys': [support_key(s) for s in ps['supports']]}
            print(tag, pool_key, status, sol_count, 'raw_valid', raw_valid, 'supports', ps['n_supports'],
                  'union', ps['union_size'], flush=True)
            del m
        # --------------------- method of record: support cut loop (objective 0)
        eng = CutEngine(cfg, reduced, counted, policy, env, tag + '_cutloop', log_path, ledger,
                        ceiling=ceiling, objective='zero')
        found, exhaustive, t_en0, end_status = {}, False, time.time(), None
        progress = []
        while True:
            left = enumeration_wall - (time.time() - t_en0)
            if left <= 5:
                end_status = 'wall_cap'; break
            st = eng.solve(min(per_call, left), 'cut_loop')
            if eng.m.Status == GRB.INFEASIBLE:
                exhaustive, end_status = True, 'infeasible'; break
            if eng.m.SolCount == 0:
                end_status = st; break
            kind, support, mask, mags = eng.classify(ceiling)
            if kind == 'valid':
                b = to_int(mask)
                if b in found:
                    raise RuntimeError('Support cut failed to exclude a found support')
                found[b] = mags
                eng.add_support_cut(mask)
                if len(found) % 50 == 0:
                    progress.append({'supports': len(found), 'elapsed_sec': time.time() - t_en0, **eng.counts})
        fs = family_summary(counted, found, exhaustive)
        pool_keys = set(record['pool']['support_keys'])
        pool0_keys = set(record['pool_cuts0']['support_keys'])
        loop_keys = {support_key(s) for s in fs['supports']}
        record.update(fs)
        record.update({'cut_loop': {'exhaustive_numerical': exhaustive, 'end_status': end_status,
                                    'wall_sec': time.time() - t_en0, 'milp_solver_sec': eng.milp_sec,
                                    'cut_counts': dict(eng.counts), 'lp_calls': eng.polisher.calls,
                                    'iis_cut_sizes': eng.iis_sizes, 'recheck_events': eng.recheck_events,
                                    'progress': progress},
                       'pool_vs_cut_loop': {'in_pool_not_loop': len(pool_keys - loop_keys),
                                            'in_loop_not_pool': len(loop_keys - pool_keys),
                                            'pool_missing_examples': sorted(loop_keys - pool_keys)[:20],
                                            'cuts0_pool_in_pool_not_loop': len(pool0_keys - loop_keys),
                                            'cuts0_pool_in_loop_not_pool': len(loop_keys - pool0_keys)},
                       'finished_utc': utc(), 'total_wall_sec': time.time() - t_wall0})
        print(tag, 'cut loop', end_status, 'supports', fs['n_supports'], 'union', fs['union_size'], eng.counts, flush=True)
    except Exception as exc:
        import traceback
        record.update({'error': repr(exc), 'traceback': traceback.format_exc(), 'finished_utc': utc()})
        print(tag, 'ERROR', repr(exc), flush=True)
    finally:
        ledger.close()
    save(dest, record)

# ------------------------------------------------------------- exact audit
_BUNDLE = None


def _init_worker(bundle_path, deps):
    global _BUNDLE
    from census_toolchain import folder  # docs/census/TOOLCHAIN.md
    for d in reversed([str(folder(d)) for d in deps]):
        if Path(d).is_dir() and any(Path(d).iterdir()):
            sys.path.insert(0, d)
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    _BUNDLE = load(bundle_path)


def _audit_support(support, epsilon, timeout_sec, seed):
    """Module-level spawn worker: exact Z3 query with support exactly S, Fraction-audited."""
    t0 = time.perf_counter()
    support = sorted(support)
    result = {'support': support, 'size': len(support)}
    try:
        import z3
        from census_boolean_cardinality import prepare
        from census_rational_smt import _z3_compile, digest
        from census_maintenance_application import checked_point
        b = _BUNDLE
        spec = prepare(b['data'], b['counted'], epsilon, fixed_support=support)
        missing = [j for j in support if j not in spec['active_names']]
        if missing:
            result.update({'status': 'error', 'error': 'support reaction has no activity bit: ' + ','.join(missing)})
            return result
        spec.pop('sha256')
        spec['assertions'] = spec['assertions'] + [['boolvar', j] for j in support]
        spec['support_count_assertion'] = {'kind': 'support subset of S (fixed_support) and every j in S active',
                                           'reactions': support}
        spec['sha256'] = digest(spec)
        ctx = z3.Context()
        solver = z3.SolverFor('QF_LRA', ctx=ctx)
        solver.set(timeout=int(timeout_sec * 1000), random_seed=seed, threads=1)
        x, a, assertions = _z3_compile(spec, ctx)
        solver.add(*assertions)
        t1 = time.perf_counter()
        answer = solver.check()
        native = time.perf_counter() - t1
        status = str(answer)
        result.update({'status': status, 'native_sec': native, 'query_sha256': spec['sha256'],
                       'z3_version': z3.get_version_string()})
        if status == 'sat':
            model = solver.model()
            point = {j: str(model.eval(v, model_completion=True).as_fraction()) for j, v in x.items()}
            point.update(spec['fixed'])
            try:
                checked = checked_point(b, point, epsilon, ceiling=len(support), fixed_support=support)
            except ValueError as exc:
                result.update({'exact_positive': False, 'error': 'checked_point: ' + str(exc)})
            else:
                same = checked['support'] == support
                result.update({'exact_positive': same, 'checked_support_equals_S': same,
                               'audits_valid': {k: a_['valid'] for k, a_ in checked['audits'].items()},
                               'point_nonzero': {j: p for j, p in point.items() if p not in ('0', '0/1')}})
        elif status == 'unknown':
            result['reason_unknown'] = solver.reason_unknown()
            result['exact_positive'] = False
        else:
            result['exact_positive'] = False
    except Exception as exc:
        import traceback
        result.update({'status': 'error', 'error': repr(exc), 'traceback': traceback.format_exc(),
                       'exact_positive': False})
    result['worker_wall_sec'] = time.perf_counter() - t0
    return result


def bottom_k(supports, k, seed, family):
    def rank(s):
        return hashlib.sha256(f'{seed}:{family}:{support_key(s)}'.encode()).hexdigest()
    return sorted(supports, key=rank)[:k]


def read_cache(path):
    cache = {}
    if path.exists():
        for line in path.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                cache[support_key(r['support'])] = r
    return cache


def run_audit_supports(cfg, family, supports, workers, label, deadline):
    """Audit supports (cached per family); returns the per-support results."""
    from census_ledger import CensusLedger
    out = out_dir(cfg)
    ea = cfg['exact_audit']
    cache_path = out / 'audit_cache' / (family + '.jsonl')
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache = read_cache(cache_path)
    todo = [s for s in supports if support_key(s) not in cache]
    todo = list({support_key(s): sorted(s) for s in todo}.values())
    print(label, 'supports', len(supports), 'cached', len(supports) - len(todo), 'todo', len(todo), flush=True)
    ledger = CensusLedger.open(out / 'ledgers' / ('audit_' + label + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__audit__' + label, call_cap=len(todo) + 10,
                               wall_cap_sec=max(60., deadline - time.time() + 600))
    interrupted = 0
    try:
        if todo:
            ctx = multiprocessing.get_context('spawn')
            bundle_path = str(REPO / cfg['families'][family]['bundle'])
            with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_init_worker,
                                     initargs=(bundle_path, ea['deps'])) as ex, cache_path.open('a') as cache_stream:
                pending, it = {}, iter(todo)
                stop = False
                while True:
                    while not stop and len(pending) < 2 * workers:
                        if time.time() > deadline - ea['z3_timeout_sec'] - 60:
                            stop = True; break
                        s = next(it, None)
                        if s is None:
                            stop = True; break
                        rec = ledger.reserve(stage='exact_audit', kind='smt_z3', detail={'support': s})
                        fut = ex.submit(_audit_support, s, cfg['epsilon'], ea['z3_timeout_sec'], ea['z3_seed'])
                        pending[fut] = rec
                    if not pending:
                        break
                    done, _ = wait(list(pending), return_when=FIRST_COMPLETED)
                    for fut in done:
                        rec = pending.pop(fut)
                        try:
                            r = fut.result()
                        except Exception as exc:
                            r = {'support': rec and [], 'status': 'error', 'error': repr(exc), 'exact_positive': False}
                            rec.interrupted(repr(exc)); continue
                        rec.done(status=r.get('status', 'error'), runtime_sec=r.get('worker_wall_sec'),
                                 exact_positive=r.get('exact_positive'))
                        r['audited_utc'] = utc()
                        cache[support_key(r['support'])] = r
                        cache_stream.write(json.dumps(r, sort_keys=True) + '\n'); cache_stream.flush()
            interrupted = sum(1 for s in todo if support_key(s) not in cache)
    finally:
        ledger.close()
    return [cache.get(support_key(s)) for s in supports], interrupted


def run_audit(cfg, family, ceiling, workers):
    out = out_dir(cfg)
    tag = f'{family}_C{ceiling}'
    dest = out / 'audit' / (tag + '.json.gz')
    if dest.exists():
        print('exists', dest, flush=True); return
    enum = load(out / 'enum' / (tag + '.json.gz'))
    supports = list(enum.get('supports') or [])
    keys = {support_key(s_) for s_ in supports}
    for pk in ('pool', 'pool_cuts0'):
        for k_ in (enum.get(pk) or {}).get('support_keys', []):
            if k_ not in keys:
                keys.add(k_); supports.append(k_.split('|'))
    for c_ in (enum.get('expansion') or {}).get('calls', []):
        pass
    ea = cfg['exact_audit']
    k = ea['max_supports_per_ceiling']
    if len(supports) <= k:
        chosen, rule = supports, 'all supports'
    else:
        smallest = min(len(s) for s in supports)
        sample = bottom_k(supports, k, ea['seed'], family)
        keys = {support_key(s) for s in sample}
        chosen = sample + [s for s in supports if len(s) == smallest and support_key(s) not in keys]
        rule = f'bottom-{k} SHA-256 seeded sample plus every minimum-size support (size {smallest})'
    t0 = time.time()
    results, interrupted = run_audit_supports(cfg, family, chosen, workers, tag, deadline_ts(cfg))
    done = [r for r in results if r is not None]
    passed = [r for r in done if r.get('exact_positive')]
    failed = [r for r in done if r.get('status') == 'unsat' or (r.get('status') == 'sat' and not r.get('exact_positive'))]
    undecided = [r for r in done if r.get('status') not in ('sat', 'unsat')]
    hist = {}
    for r in passed:
        hist[r['size']] = hist.get(r['size'], 0) + 1
    report = {'family': family, 'ceiling': ceiling, 'sample_rule': rule, 'n_supports_numerical': len(supports),
              'selected': len(chosen), 'audited': len(done), 'not_reached_before_deadline': interrupted,
              'passed_exact': len(passed), 'failed_exact': len(failed), 'undecided': len(undecided),
              'failed_supports': [{'support': r['support'], 'status': r.get('status'), 'error': r.get('error')} for r in failed],
              'undecided_supports': [{'support': r['support'], 'status': r.get('status'), 'error': r.get('error'),
                                      'reason': r.get('reason_unknown')} for r in undecided],
              'passed_histogram': hist,
              'passed_union': sorted(set().union(*(set(r['support']) for r in passed))) if passed else [],
              'z3_native_sec_total': sum(r.get('native_sec', 0.) for r in done),
              'worker_wall_sec_total': sum(r.get('worker_wall_sec', 0.) for r in done),
              'wall_sec': time.time() - t0, 'workers': workers,
              'label': 'EXACT positives: Z3 rational point lifted and Fraction-checked on data, untightened_data and original_data with support equal to S',
              'finished_utc': utc()}
    save(dest, report)
    print(tag, 'audit passed', len(passed), 'failed', len(failed), 'undecided', len(undecided), flush=True)


# ------------------------------------------------- exact Z3 enumeration
def _z3_setup(deps):
    from census_toolchain import folder  # docs/census/TOOLCHAIN.md
    for d in reversed([str(folder(d)) for d in deps]):
        if Path(d).is_dir() and any(Path(d).iterdir()):
            sys.path.insert(0, d)


def _z3_point(model, x, spec):
    point = {j: str(model.eval(v, model_completion=True).as_fraction()) for j, v in x.items()}
    point.update(spec['fixed'])
    return point


def run_z3enum(cfg, family, ceiling, wall_sec, union_wall_sec):
    """Exact enumeration of every support with at most C counted active reactions.

    Z3 QF_LRA over exact rationals with the archived Boolean prefix-counter
    cardinality encoding; each model is lifted to a Fraction point and checked
    with checked_point (ceiling C); a blocking clause then excludes exactly that
    support. The loop is exhaustive when Z3 answers UNSAT (exact arithmetic,
    not independently proof-checked). A CENSUS-style union loop (fresh Z3 query
    per unseen-participant question) is timed on the same encoding first.
    """
    _z3_setup(cfg['exact_audit']['deps'])
    import z3
    from census_boolean_cardinality import prepare
    from census_rational_smt import _z3_compile
    from census_maintenance_application import checked_point, possible
    from census_ledger import CensusLedger
    out = out_dir(cfg)
    tag = f'{family}_C{ceiling}'
    dest = out / 'z3enum' / (tag + '.json.gz')
    if dest.exists():
        print('exists', dest, flush=True); return
    progress_path = out / 'z3enum' / (tag + '.progress.jsonl')
    progress_path.parent.mkdir(parents=True, exist_ok=True)
    eps = cfg['epsilon']
    bundle = load(REPO / cfg['families'][family]['bundle'])
    data, counted = bundle['data'], bundle['counted']
    ledger = CensusLedger.open(out / 'ledgers' / ('z3enum_' + tag + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__z3enum__' + tag, call_cap=10 ** 7,
                               wall_cap_sec=wall_sec + union_wall_sec + 1800)
    timeout_ms = int(cfg['z3_enumeration']['per_check_timeout_sec'] * 1000)
    record = {'family': family, 'ceiling': ceiling, 'epsilon': eps, 'bundle': cfg['families'][family]['bundle'],
              'bundle_sha256': sha(REPO / cfg['families'][family]['bundle']), 'started_utc': utc(), 'pid': os.getpid(),
              'z3_version': z3.get_version_string(),
              'labels': {'supports': 'EXACT positives: every support has a Z3 rational point that passed checked_point (data, untightened_data, original_data; ceiling C) with support equal to the blocked support',
                         'exhaustive': 'Z3 exact-arithmetic UNSAT after blocking every found support; not independently proof-checked',
                         'N(C)': 'all distinct supports with at most C counted active reactions, minimal and non-minimal'}}
    try:
        # ---------------- CENSUS-style union loop on the same encoding (fresh query each)
        seen, uq, t_u0, closed = set(), [], time.time(), False
        cand = possible(bundle)
        while True:
            unseen = sorted(cand - seen)
            if not unseen:
                closed = True; break
            if time.time() - t_u0 > union_wall_sec:
                break
            spec = prepare(data, counted, eps, ceiling=ceiling, unseen=unseen)
            ctx = z3.Context(); s = z3.SolverFor('QF_LRA', ctx=ctx)
            s.set(timeout=timeout_ms, random_seed=0, threads=1)
            x, a, assertions = _z3_compile(spec, ctx); s.add(*assertions)
            t1 = time.perf_counter()
            with ledger.call(stage='union_query', kind='smt_z3', detail={'unseen': len(unseen)}) as rec:
                ans = str(s.check())
                rec.done(status=ans, runtime_sec=time.perf_counter() - t1)
            q = {'query': len(uq) + 1, 'status': ans, 'native_sec': time.perf_counter() - t1, 'unseen_before': len(unseen)}
            if ans == 'sat':
                point = _z3_point(s.model(), x, spec)
                cp = checked_point(bundle, point, eps, ceiling=ceiling, unseen=unseen)
                new = sorted(set(cp['support']) - seen)
                seen |= set(cp['support'])
                q.update({'support_size': len(cp['support']), 'new': new})
                uq.append(q)
                if not new:
                    raise RuntimeError('Unseen query returned no new participant')
                continue
            uq.append(q)
            if ans == 'unsat':
                closed = True
            break
        record['union_loop'] = {'queries': uq, 'n_queries': len(uq), 'discovery_queries': sum(1 for q in uq if q.get('new')),
                                'union': sorted(seen), 'union_size': len(seen), 'closed_by_z3_unsat': closed,
                                'wall_sec': time.time() - t_u0, 'native_sec': sum(q['native_sec'] for q in uq),
                                'label': 'Same Z3 encoding and floor as the enumeration; the final UNSAT is a Z3 decision, not the archived cvc5/Ethos-checked refutation'}
        print(tag, 'union loop', len(uq), 'queries union', len(seen), 'closed', closed, flush=True)
        # ---------------- incremental exact enumeration with blocking clauses
        spec = prepare(data, counted, eps, ceiling=ceiling)
        ctx = z3.Context(); s = z3.SolverFor('QF_LRA', ctx=ctx)
        s.set(timeout=timeout_ms, random_seed=0, threads=1)
        x, a, assertions = _z3_compile(spec, ctx); s.add(*assertions)
        names = [j for j in spec['active_names'] if not j.startswith('__census_counter_')]
        t_e0 = time.time()
        supports, flux, statuses = [], [], {}
        end_status, exhaustive = None, False
        native = 0.
        with progress_path.open('w') as prog:
            while True:
                if time.time() - t_e0 > wall_sec:
                    end_status = 'wall_cap'; break
                t1 = time.perf_counter()
                with ledger.call(stage='enumeration_check', kind='smt_z3', detail={'found': len(supports)}) as rec:
                    ans = str(s.check())
                    rec.done(status=ans, runtime_sec=time.perf_counter() - t1)
                native += time.perf_counter() - t1
                statuses[ans] = statuses.get(ans, 0) + 1
                if ans == 'unsat':
                    exhaustive, end_status = True, 'unsat'; break
                if ans != 'sat':
                    end_status = ans + ':' + s.reason_unknown(); break
                model = s.model()
                bits = {j: z3.is_true(model.eval(a[j], model_completion=True)) for j in names}
                support = sorted(j for j in names if bits[j])
                point = _z3_point(model, x, spec)
                cp = checked_point(bundle, point, eps, ceiling=ceiling)
                if cp['support'] != support:
                    raise RuntimeError('Checked support differs from the Boolean activity pattern')
                magnitudes = {j: point[j] for j in support}
                supports.append(support); flux.append(magnitudes)
                prog.write(json.dumps({'support': support, 'flux': magnitudes, 'elapsed_sec': time.time() - t_e0}) + '\n')
                prog.flush()
                s.add(z3.Or(*[z3.Not(a[j]) if bits[j] else a[j] for j in names]))
                if len(supports) >= cfg['z3_enumeration']['support_cap']:
                    end_status = 'support_cap'; break
        record['enumeration'] = {'exhaustive_z3_unsat': exhaustive, 'end_status': end_status, 'checks': statuses,
                                 'wall_sec': time.time() - t_e0, 'native_sec': native}
        masks = {}
        idx = {j: i for i, j in enumerate(counted)}
        for sup, fl in zip(supports, flux):
            masks[sum(1 << idx[j] for j in sup)] = [abs(float(Fraction(fl[j]))) for j in sorted(sup, key=lambda r: idx[r])]
        fs = family_summary(list(counted), masks, exhaustive)
        fs['participant_max_abs_flux_exact_witness'] = fs.pop('participant_max_abs_flux_numerical')
        fs['support_abs_flux_exact_witness'] = fs.pop('support_abs_flux_numerical')
        fs['support_flux_exact'] = {support_key(sup): fl for sup, fl in zip(supports, flux)}
        record.update(fs)
        record['finished_utc'] = utc()
        print(tag, 'enumeration', end_status, 'supports', len(supports), 'union', fs['union_size'], flush=True)
    except Exception as exc:
        import traceback
        record.update({'error': repr(exc), 'traceback': traceback.format_exc(), 'finished_utc': utc()})
        print(tag, 'ERROR', repr(exc), flush=True)
    finally:
        ledger.close()
    save(dest, record)


def run_z3union(cfg, family, ceiling, wall_sec):
    """CENSUS-style union loop on the archived exact encoding: one fresh Z3 query per question."""
    _z3_setup(cfg['exact_audit']['deps'])
    import z3
    from census_boolean_cardinality import prepare
    from census_rational_smt import _z3_compile
    from census_maintenance_application import checked_point, possible
    from census_ledger import CensusLedger
    out = out_dir(cfg)
    tag = f'{family}_C{ceiling}'
    dest = out / 'z3union' / (tag + '.json.gz')
    if dest.exists():
        print('exists', dest, flush=True); return
    eps = cfg['epsilon']
    bundle = load(REPO / cfg['families'][family]['bundle'])
    data, counted = bundle['data'], bundle['counted']
    ledger = CensusLedger.open(out / 'ledgers' / ('z3union_' + tag + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__z3union__' + tag, call_cap=10 ** 6,
                               wall_cap_sec=wall_sec + 1800)
    timeout_ms = int(cfg['z3_enumeration']['per_check_timeout_sec'] * 1000)
    record = {'family': family, 'ceiling': ceiling, 'epsilon': eps, 'started_utc': utc(), 'pid': os.getpid(),
              'z3_version': z3.get_version_string(),
              'label': 'Same Z3 encoding and floor as the enumeration; each positive passed checked_point; the final UNSAT is a Z3 decision, not the archived cvc5/Ethos-checked refutation'}
    try:
        seen, uq, t_u0, closed, end = set(), [], time.time(), False, None
        cand = possible(bundle)
        while True:
            unseen = sorted(cand - seen)
            if not unseen:
                closed, end = True, 'all candidates seen'; break
            if time.time() - t_u0 > wall_sec:
                end = 'wall_cap'; break
            t0 = time.perf_counter()
            spec = prepare(data, counted, eps, ceiling=ceiling, unseen=unseen)
            ctx = z3.Context(); s = z3.SolverFor('QF_LRA', ctx=ctx)
            s.set(timeout=timeout_ms, random_seed=0, threads=1)
            x, a, assertions = _z3_compile(spec, ctx); s.add(*assertions)
            t1 = time.perf_counter()
            with ledger.call(stage='union_query', kind='smt_z3', detail={'unseen': len(unseen)}) as rec:
                ans = str(s.check())
                rec.done(status=ans, runtime_sec=time.perf_counter() - t1)
            q = {'query': len(uq) + 1, 'status': ans, 'native_sec': time.perf_counter() - t1,
                 'unseen_before': len(unseen)}
            if ans == 'sat':
                point = _z3_point(s.model(), x, spec)
                cp = checked_point(bundle, point, eps, ceiling=ceiling, unseen=unseen)
                new = sorted(set(cp['support']) - seen)
                seen |= set(cp['support'])
                q.update({'support_size': len(cp['support']), 'new': new, 'wall_sec': time.perf_counter() - t0})
                uq.append(q)
                if not new:
                    raise RuntimeError('Unseen query returned no new participant')
                continue
            q['wall_sec'] = time.perf_counter() - t0
            uq.append(q)
            closed, end = ans == 'unsat', ans
            break
        record.update({'queries': uq, 'n_queries': len(uq), 'discovery_queries': sum(1 for q in uq if q.get('new')),
                       'union': sorted(seen), 'union_size': len(seen), 'closed_by_z3_unsat': closed, 'end': end,
                       'wall_sec': time.time() - t_u0, 'native_sec': sum(q['native_sec'] for q in uq),
                       'finished_utc': utc()})
        print(tag, 'union loop', len(uq), 'queries union', len(seen), 'closed', closed, flush=True)
    except Exception as exc:
        import traceback
        record.update({'error': repr(exc), 'traceback': traceback.format_exc(), 'finished_utc': utc()})
        print(tag, 'ERROR', repr(exc), flush=True)
    finally:
        ledger.close()
    save(dest, record)


def run_z3size(cfg, family, size, wall_sec):
    """Exact enumeration of every support with EXACTLY `size` counted active reactions.

    Archived Boolean prefix counter with ceiling = size, plus the counter's own
    helper 'at least size of all bits' asserted true. N(C) = sum over sizes <= C.
    """
    _z3_setup(cfg['exact_audit']['deps'])
    import z3
    from census_boolean_cardinality import prepare
    from census_rational_smt import _z3_compile, digest
    from census_maintenance_application import checked_point
    from census_ledger import CensusLedger
    out = out_dir(cfg)
    tag = f'{family}_S{size}'
    dest = out / 'z3size' / (tag + '.json.gz')
    if dest.exists():
        print('exists', dest, flush=True); return
    progress_path = out / 'z3size' / (tag + '.progress.jsonl')
    progress_path.parent.mkdir(parents=True, exist_ok=True)
    eps = cfg['epsilon']
    bundle = load(REPO / cfg['families'][family]['bundle'])
    data, counted = bundle['data'], bundle['counted']
    ledger = CensusLedger.open(out / 'ledgers' / ('z3size_' + tag + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__z3size__' + tag, call_cap=10 ** 7,
                               wall_cap_sec=wall_sec + 1800)
    timeout_ms = int(cfg['z3_enumeration']['per_check_timeout_sec'] * 1000)
    record = {'family': family, 'size': size, 'epsilon': eps, 'started_utc': utc(), 'pid': os.getpid(),
              'z3_version': z3.get_version_string(),
              'labels': {'supports': 'EXACT positives: each support has a Z3 rational point that passed checked_point (data, untightened_data, original_data; ceiling = size) with support equal to the blocked activity pattern',
                         'exhaustive': 'Z3 exact-arithmetic UNSAT after blocking every found support; not independently proof-checked'}}
    try:
        spec = prepare(data, counted, eps, ceiling=size)
        names = [j for j in spec['active_names'] if not j.startswith('__census_counter_')]
        if size < len(names):
            at_least = '__census_counter_' + str(len(names) - 1) + '_' + str(size)
            if at_least not in spec['active_names']:
                raise RuntimeError('Counter helper for the lower bound is missing')
            spec.pop('sha256')
            spec['assertions'] = spec['assertions'] + [['boolvar', at_least]]
            spec['exact_size_assertion'] = {'helper': at_least, 'meaning': 'at least size of all counted activity bits'}
            spec['sha256'] = digest(spec)
        ctx = z3.Context(); s = z3.SolverFor('QF_LRA', ctx=ctx)
        s.set(timeout=timeout_ms, random_seed=0, threads=1)
        x, a, assertions = _z3_compile(spec, ctx); s.add(*assertions)
        record['query_sha256'] = spec['sha256']
        t_e0 = time.time()
        supports, flux, statuses = [], [], {}
        end_status, exhaustive, native = None, False, 0.
        with progress_path.open('w') as prog:
            while True:
                if time.time() - t_e0 > wall_sec:
                    end_status = 'wall_cap'; break
                t1 = time.perf_counter()
                with ledger.call(stage='enumeration_check', kind='smt_z3', detail={'found': len(supports)}) as rec:
                    ans = str(s.check())
                    rec.done(status=ans, runtime_sec=time.perf_counter() - t1)
                native += time.perf_counter() - t1
                statuses[ans] = statuses.get(ans, 0) + 1
                if ans == 'unsat':
                    exhaustive, end_status = True, 'unsat'; break
                if ans != 'sat':
                    end_status = ans + ':' + s.reason_unknown(); break
                model = s.model()
                bits = {j: z3.is_true(model.eval(a[j], model_completion=True)) for j in names}
                support = sorted(j for j in names if bits[j])
                point = _z3_point(model, x, spec)
                cp = checked_point(bundle, point, eps, ceiling=size)
                if cp['support'] != support or len(support) != size:
                    raise RuntimeError('Checked support differs from the Boolean pattern or the size')
                magnitudes = {j: point[j] for j in support}
                supports.append(support); flux.append(magnitudes)
                prog.write(json.dumps({'support': support, 'flux': magnitudes, 'elapsed_sec': time.time() - t_e0,
                                       'native_sec': time.perf_counter() - t1}) + '\n')
                prog.flush()
                s.add(z3.Or(*[z3.Not(a[j]) if bits[j] else a[j] for j in names]))
                if len(supports) >= cfg['z3_enumeration']['support_cap']:
                    end_status = 'support_cap'; break
        record.update({'exhaustive_z3_unsat': exhaustive, 'end_status': end_status, 'checks': statuses,
                       'n_supports': len(supports), 'supports': supports, 'support_flux_exact': flux,
                       'wall_sec': time.time() - t_e0, 'native_sec': native, 'finished_utc': utc()})
        print(tag, 'enumeration', end_status, 'supports', len(supports), flush=True)
    except Exception as exc:
        import traceback
        record.update({'error': repr(exc), 'traceback': traceback.format_exc(), 'finished_utc': utc()})
        print(tag, 'ERROR', repr(exc), flush=True)
    finally:
        ledger.close()
    save(dest, record)


def run_z3cube(cfg, family, size, splits, cube, seed_path, wall_sec):
    """One cube of an exact-size enumeration: split literals fixed by the cube index.

    Supports already found by the interrupted whole-size run (seed file) that lie
    in this cube are blocked first; the cube then enumerates the rest. The union
    of the seed and all cubes is the size-s family; it is exhaustive when every
    cube ends in Z3 UNSAT.
    """
    _z3_setup(cfg['exact_audit']['deps'])
    import z3
    from census_boolean_cardinality import prepare
    from census_rational_smt import _z3_compile, digest
    from census_maintenance_application import checked_point
    from census_ledger import CensusLedger
    out = out_dir(cfg)
    tag = f'{family}_S{size}_cube{cube}of{2 ** len(splits)}'
    dest = out / 'z3size' / (tag + '.json.gz')
    if dest.exists():
        print('exists', dest, flush=True); return
    progress_path = out / 'z3size' / (tag + '.progress.jsonl')
    eps = cfg['epsilon']
    bundle = load(REPO / cfg['families'][family]['bundle'])
    data, counted = bundle['data'], bundle['counted']
    ledger = CensusLedger.open(out / 'ledgers' / ('z3size_' + tag + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__z3size__' + tag, call_cap=10 ** 7,
                               wall_cap_sec=wall_sec + 1800)
    timeout_ms = int(cfg['z3_enumeration']['per_check_timeout_sec'] * 1000)
    literals = {r: bool((cube >> i) & 1) for i, r in enumerate(splits)}
    record = {'family': family, 'size': size, 'cube': cube, 'splits': splits, 'literals': literals,
              'seed_file': str(Path(seed_path).relative_to(REPO)), 'epsilon': eps, 'started_utc': utc(),
              'pid': os.getpid(), 'z3_version': z3.get_version_string()}
    try:
        spec = prepare(data, counted, eps, ceiling=size)
        names = [j for j in spec['active_names'] if not j.startswith('__census_counter_')]
        spec.pop('sha256')
        if size < len(names):
            spec['assertions'] = spec['assertions'] + [['boolvar', '__census_counter_' + str(len(names) - 1) + '_' + str(size)]]
        for r, on in literals.items():
            spec['assertions'].append(['boolvar', r] if on else ['not', ['boolvar', r]])
        spec['cube'] = literals
        spec['sha256'] = digest(spec)
        seeds = []
        for line in Path(seed_path).read_text().splitlines():
            if line.strip():
                try:
                    seeds.append(json.loads(line)['support'])
                except json.JSONDecodeError:
                    pass
        mine = [s_ for s_ in seeds if all((r in s_) == on for r, on in literals.items())]
        ctx = z3.Context(); s = z3.SolverFor('QF_LRA', ctx=ctx)
        s.set(timeout=timeout_ms, random_seed=0, threads=1)
        x, a, assertions = _z3_compile(spec, ctx); s.add(*assertions)
        for sup in mine:
            S = set(sup)
            s.add(z3.Or(*[z3.Not(a[j]) if j in S else a[j] for j in names]))
        record.update({'query_sha256': spec['sha256'], 'seed_supports_total': len(seeds), 'seed_supports_in_cube': len(mine)})
        t_e0 = time.time()
        supports, flux, statuses, native = [], [], {}, 0.
        end_status, exhaustive = None, False
        with progress_path.open('w') as prog:
            while True:
                if time.time() - t_e0 > wall_sec:
                    end_status = 'wall_cap'; break
                t1 = time.perf_counter()
                with ledger.call(stage='enumeration_check', kind='smt_z3', detail={'found': len(supports)}) as rec:
                    ans = str(s.check())
                    rec.done(status=ans, runtime_sec=time.perf_counter() - t1)
                native += time.perf_counter() - t1
                statuses[ans] = statuses.get(ans, 0) + 1
                if ans == 'unsat':
                    exhaustive, end_status = True, 'unsat'; break
                if ans != 'sat':
                    end_status = ans + ':' + s.reason_unknown(); break
                model = s.model()
                bits = {j: z3.is_true(model.eval(a[j], model_completion=True)) for j in names}
                support = sorted(j for j in names if bits[j])
                point = _z3_point(model, x, spec)
                cp = checked_point(bundle, point, eps, ceiling=size)
                if cp['support'] != support or len(support) != size:
                    raise RuntimeError('Checked support differs from the Boolean pattern or the size')
                if any(set(support) == set(m_) for m_ in mine):
                    raise RuntimeError('Blocked seed support returned')
                magnitudes = {j: point[j] for j in support}
                supports.append(support); flux.append(magnitudes)
                prog.write(json.dumps({'support': support, 'flux': magnitudes, 'elapsed_sec': time.time() - t_e0,
                                       'native_sec': time.perf_counter() - t1}) + '\n')
                prog.flush()
                s.add(z3.Or(*[z3.Not(a[j]) if bits[j] else a[j] for j in names]))
        record.update({'exhaustive_z3_unsat': exhaustive, 'end_status': end_status, 'checks': statuses,
                       'n_supports': len(supports), 'supports': supports, 'support_flux_exact': flux,
                       'wall_sec': time.time() - t_e0, 'native_sec': native, 'finished_utc': utc()})
        print(tag, 'enumeration', end_status, 'supports', len(supports), flush=True)
    except Exception as exc:
        import traceback
        record.update({'error': repr(exc), 'traceback': traceback.format_exc(), 'finished_utc': utc()})
        print(tag, 'ERROR', repr(exc), flush=True)
    finally:
        ledger.close()
    save(dest, record)


def run_resplit(cfg, family, size, cube):
    """Refine one running cube once: stop it, seed its supports, launch two subcubes."""
    out = out_dir(cfg)
    pids = out / 'pids.txt'
    meta_path = out / 'z3size' / f'{family}_S{size}.cubes.json'
    meta = json.loads(meta_path.read_text())
    n = 2 ** len(meta['splits'])
    if str(cube) in meta.get('refined', {}):
        raise SystemExit('cube already refined')
    tag = f'{family}_S{size}_cube{cube}of{n}'
    if (out / 'z3size' / (tag + '.json.gz')).exists():
        raise SystemExit('cube already finished')
    name = f'z3cube_{family}_S{size}_cube{cube}'
    rows = [l.split('\t') for l in pids.read_text().splitlines() if l.strip()]
    for r in rows:
        if len(r) > 2 and r[2] == name and _alive(int(r[0])):
            os.kill(int(r[0]), signal.SIGTERM)
            with (out / 'pids_stopped.txt').open('a') as st:
                st.write(f'{utc()} stopped {r[0]} {name} to refine it into two subcubes\n')
    time.sleep(2)
    lines = []
    for src in [out / 'z3size' / f'{family}_S{size}.seed.jsonl', out / 'z3size' / (tag + '.progress.jsonl')]:
        for l in src.read_text().splitlines():
            try:
                json.loads(l); lines.append(l)
            except json.JSONDecodeError:
                pass
    seed = out / 'z3size' / (tag + '.seed.jsonl')
    seed.write_text('\n'.join(lines) + '\n')
    import collections
    own = [json.loads(l)['support'] for l in (out / 'z3size' / (tag + '.progress.jsonl')).read_text().splitlines() if l.strip()]
    count = collections.Counter(j for s_ in own for j in s_)
    m = max(1, len(own))
    extra = sorted([j for j in count if 0 < count[j] < m and j not in meta['splits']],
                   key=lambda j: (abs(count[j] / m - .5), j))[0]
    splits = meta['splits'] + [extra]
    subs = [cube, cube + n]
    meta.setdefault('refined', {})[str(cube)] = {'splits': splits, 'cubes': subs, 'seed': str(seed.relative_to(REPO)),
                                                 'cube_progress_supports': len(own), 'utc': utc()}
    meta_path.write_text(json.dumps(meta, indent=1) + '\n')
    wall = int(deadline_ts(cfg) - time.time() - cfg['z3_enumeration']['per_check_timeout_sec'] - 120)
    py, me = sys.executable, str(Path(__file__).resolve())
    for sub in subs:
        t = f'z3cube_{family}_S{size}_cube{sub}of{2 * n}'
        log = (out / 'logs' / (t + '.out')).open('a')
        proc = subprocess.Popen([py, me, 'z3cube', '--family', family, '--size', str(size), '--splits', ','.join(splits),
                                 '--cube', str(sub), '--seed', str(seed.relative_to(REPO)), '--wall', str(wall)],
                                stdout=log, stderr=subprocess.STDOUT, cwd=str(REPO), start_new_session=True,
                                env=dict(os.environ, OMP_NUM_THREADS='1', PYTHONUNBUFFERED='1'))
        with pids.open('a') as p:
            p.write(f'{proc.pid}\tz3cube\t{t}\t{utc()}\n')
        with (out / 'external_jobs.jsonl').open('a') as e:
            e.write(json.dumps({'pid': proc.pid, 'cores': 1, 'name': t}) + '\n')
        print('launched', t, proc.pid, flush=True)


def _cube_splits(meta, cube, n):
    """Split list and seed file of the cube `cube of n` (any refinement level)."""
    if n == 2 ** len(meta['splits']):
        return meta['splits'], None
    for entry in list(meta.get('refined', {}).values()) + list(meta.get('refined_tags', {}).values()):
        if len(entry['splits']) == int(n).bit_length() - 1 and cube in entry['cubes']:
            return entry['splits'], entry['seed']
    raise KeyError('unknown cube')


def run_resplit_tag(cfg, family, size, cube, n):
    """Refine a subcube at any level: stop it, seed its supports, launch two children."""
    out = out_dir(cfg)
    pids = out / 'pids.txt'
    meta_path = out / 'z3size' / f'{family}_S{size}.cubes.json'
    meta = json.loads(meta_path.read_text())
    tag = f'cube{cube}of{n}'
    if tag in meta.get('refined_tags', {}) or (n == 2 ** len(meta['splits']) and str(cube) in meta.get('refined', {})):
        raise SystemExit('already refined')
    full = f'{family}_S{size}_{tag}'
    if (out / 'z3size' / (full + '.json.gz')).exists():
        raise SystemExit('cube already finished')
    splits, parent_seed = _cube_splits(meta, cube, n)
    rows = [l.split('\t') for l in pids.read_text().splitlines() if l.strip()]
    names = {f'z3cube_{family}_S{size}_{tag}'} | ({f'z3cube_{family}_S{size}_cube{cube}'} if n == 2 ** len(meta['splits']) else set())
    for r in rows:
        if len(r) > 2 and r[2] in names and _alive(int(r[0])):
            os.kill(int(r[0]), signal.SIGTERM)
            with (out / 'pids_stopped.txt').open('a') as st:
                st.write(f'{utc()} stopped {r[0]} {r[2]} to refine it into two subcubes\n')
    time.sleep(2)
    sources = [REPO / parent_seed] if parent_seed else [out / 'z3size' / f'{family}_S{size}.seed.jsonl']
    sources.append(out / 'z3size' / (full + '.progress.jsonl'))
    lines = []
    for src in sources:
        for l in src.read_text().splitlines():
            try:
                json.loads(l); lines.append(l)
            except json.JSONDecodeError:
                pass
    seed = out / 'z3size' / (full + '.seed.jsonl')
    seed.write_text('\n'.join(lines) + '\n')
    import collections
    own = [json.loads(l)['support'] for l in (out / 'z3size' / (full + '.progress.jsonl')).read_text().splitlines() if l.strip()]
    count = collections.Counter(j for s_ in own for j in s_)
    m = max(1, len(own))
    extra = sorted([j for j in count if 0 < count[j] < m and j not in splits],
                   key=lambda j: (abs(count[j] / m - .5), j))[0]
    new_splits = splits + [extra]
    subs = [cube, cube + n]
    meta.setdefault('refined_tags', {})[tag] = {'splits': new_splits, 'cubes': subs, 'seed': str(seed.relative_to(REPO)),
                                                'cube_progress_supports': len(own), 'utc': utc()}
    meta_path.write_text(json.dumps(meta, indent=1) + '\n')
    wall = int(deadline_ts(cfg) - time.time() - cfg['z3_enumeration']['per_check_timeout_sec'] - 120)
    py, me = sys.executable, str(Path(__file__).resolve())
    for sub in subs:
        t = f'z3cube_{family}_S{size}_cube{sub}of{2 * n}'
        log = (out / 'logs' / (t + '.out')).open('a')
        proc = subprocess.Popen([py, me, 'z3cube', '--family', family, '--size', str(size), '--splits', ','.join(new_splits),
                                 '--cube', str(sub), '--seed', str(seed.relative_to(REPO)), '--wall', str(wall)],
                                stdout=log, stderr=subprocess.STDOUT, cwd=str(REPO), start_new_session=True,
                                env=dict(os.environ, OMP_NUM_THREADS='1', PYTHONUNBUFFERED='1'))
        with pids.open('a') as p:
            p.write(f'{proc.pid}\tz3cube\t{t}\t{utc()}\n')
        with (out / 'external_jobs.jsonl').open('a') as e:
            e.write(json.dumps({'pid': proc.pid, 'cores': 1, 'name': t}) + '\n')
        print('launched', t, proc.pid, flush=True)


def _read_cube_tree(out, family, size, meta, cube, n):
    """Supports and exhaustion of `cube of n`, following any refinement."""
    part = _read_size_file(out, f'{family}_S{size}_cube{cube}of{n}')
    tag = f'cube{cube}of{n}'
    ref = meta.get('refined_tags', {}).get(tag)
    if ref is None and n == 2 ** len(meta['splits']):
        ref = meta.get('refined', {}).get(str(cube))
    if ref is None:
        return [part], part['exhaustive']
    parts, exhaustive = [part], True
    for sub in ref['cubes']:
        p2, e2 = _read_cube_tree(out, family, size, meta, sub, 2 ** len(ref['splits']))
        parts += p2
        exhaustive = exhaustive and e2
    return parts, exhaustive


def run_qualify(cfg, family, size, solver_sec, checker_sec):
    """Qualify the exhaustion of one exact-size enumeration with the archived gate.

    Query: support size exactly `size` AND not equal to any enumerated support.
    Qualified only by matching Z3 and cvc5 UNSAT plus an Ethos-checked CPC
    refutation bound to the saved query (census_rational_smt.negative_qualified).
    A Z3 or cvc5 SAT answer would be a support the enumeration missed.
    """
    from census_boolean_cardinality import prepare
    from census_rational_smt import digest
    from census_process_queries import qualify_negative
    from census_maintenance_application import checked_point
    from census_ledger import CensusLedger
    out = out_dir(cfg)
    folder = out / 'qualification'
    folder.mkdir(parents=True, exist_ok=True)
    if not (folder / 'proof_tools').exists():
        shutil.copytree(REPO / 'results/census/maintenance_application/proof_tools', folder / 'proof_tools')
    dest = folder / f'{family}_S{size}.json'
    if dest.exists():
        print('exists', dest, flush=True); return
    eps = cfg['epsilon']
    bundle = load(REPO / cfg['families'][family]['bundle'])
    data, counted = bundle['data'], bundle['counted']
    found = _read_size(out, family, size)
    if not found['exhaustive']:
        raise SystemExit('size not exhaustively enumerated')
    spec = prepare(data, counted, eps, ceiling=size)
    names = [j for j in spec['active_names'] if not j.startswith('__census_counter_')]
    spec.pop('sha256')
    if size < len(names):
        spec['assertions'] = spec['assertions'] + [['boolvar', '__census_counter_' + str(len(names) - 1) + '_' + str(size)]]
    for sup in found['supports']:
        S = set(sup)
        spec['assertions'].append(['or', *[['not', ['boolvar', j]] if j in S else ['boolvar', j] for j in names]])
    spec['exhaustion_query'] = {'size': size, 'blocked_supports': len(found['supports']),
                                'meaning': 'some support of exactly this size differs from every enumerated support'}
    spec['sha256'] = digest(spec)
    tag = f'{family}_S{size}'
    ledger = CensusLedger.open(out / 'ledgers' / ('qualify_' + tag + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__qualify__' + tag, call_cap=10,
                               wall_cap_sec=2 * solver_sec + checker_sec + 900)
    t0 = time.time()
    try:
        r = qualify_negative(spec, data, ledger, folder=folder, key=tag + '_exhaustion',
                             solver_sec=solver_sec, checker_sec=checker_sec)
        missed = []
        for res in (r['first'], r['second']):
            if res.get('point'):
                try:
                    missed.append(checked_point(bundle, res['point'], eps, ceiling=size)['support'])
                except ValueError as exc:
                    missed.append({'unchecked_point_error': str(exc)})
        record = {'family': family, 'size': size, 'blocked_supports': len(found['supports']),
                  'query_sha256': spec['sha256'], 'qualified_negative': r['qualified_negative'],
                  'z3': {k: r['first'].get(k) for k in ['status', 'native_sec', 'process_wall_sec', 'killed_at_deadline']},
                  'cvc5': {k: r['second'].get(k) for k in ['status', 'native_sec', 'process_wall_sec', 'killed_at_deadline', 'proof_file', 'proof_export_error']},
                  'ethos': None if not r['proof_check'] else {k: r['proof_check'].get(k) for k in ['qualified', 'status', 'wall_sec', 'log_file']},
                  'missed_supports_found': missed, 'wall_sec': time.time() - t0, 'finished_utc': utc(),
                  'label': 'Qualified exhaustion: matching Z3/cvc5 UNSAT and a complete Ethos check of the cvc5 CPC refutation'}
    finally:
        ledger.close()
    save(dest, record)
    print(tag, 'qualified', record['qualified_negative'], record['z3']['status'], record['cvc5']['status'],
          (record['ethos'] or {}).get('status'), 'missed', len(missed), flush=True)


# ---------------------------------------------------------------- spectrum
def run_spectrum(cfg, family, shard, shards, deadline):
    from gurobipy import GRB
    from census_ledger import CensusLedger
    out = out_dir(cfg)
    tag = f'{family}_s{shard}of{shards}'
    dest = out / 'spectrum' / (tag + '.json.gz')
    if dest.exists():
        print('exists', dest, flush=True); return
    bundle, reduced, counted, info = family_model_inputs(cfg, family)
    targets = [j for i, j in enumerate(counted) if i % shards == shard]
    log_path = out / 'gurobi_logs' / ('spectrum_' + tag + '.log')
    log_path.parent.mkdir(parents=True, exist_ok=True)
    ledger = CensusLedger.open(out / 'ledgers' / ('spectrum_' + tag + '.jsonl'),
                               phase_id=cfg['phase_id'] + '__spectrum__' + tag, call_cap=10 ** 7,
                               wall_cap_sec=max(60., deadline - time.time() + 600))
    rows = {}
    per_reaction = cfg['spectrum'].get('per_reaction_wall_sec', 300)
    try:
        env = gurobi_env(log_path, cfg)
        policy = make_policy(cfg, cfg['spectrum']['threads'])
        # cuts are globally valid (they exclude only numerically impossible
        # patterns or supports), so they persist across reactions
        eng = CutEngine(cfg, reduced, counted, policy, env, tag, log_path, ledger, ceiling=None, objective='min_count')
        for j in targets:
            left = deadline - time.time()
            if left < 30:
                rows[j] = {'status': 'not_attempted_deadline'}; continue
            eng.z[j].LB = 1.0
            iterations, t_j0 = [], time.time()
            row = {'status': None}
            while True:
                budget = min(cfg['spectrum']['per_call_time_limit_sec'], left - 10, per_reaction - (time.time() - t_j0))
                if budget <= 1:
                    row['status'] = 'reaction_wall_cap'; break
                status = eng.solve(budget, 'spectrum', {'reaction': j, 'iteration': len(iterations)})
                it = {'status': status, 'runtime_sec': eng.m.Runtime, 'sol_count': eng.m.SolCount}
                try:
                    it['obj_bound'] = float(eng.m.ObjBound)
                except Exception:
                    it['obj_bound'] = None
                iterations.append(it)
                row.update({'status': status, 'obj_bound': it['obj_bound']})
                if not eng.m.SolCount:
                    break
                it['obj_val'] = float(eng.m.ObjVal)
                it['mip_gap'] = float(eng.m.MIPGap) if eng.m.ObjVal else 0.
                kind, support, mask, mags = eng.classify(None)
                it['outcome'] = kind
                if kind != 'valid':
                    continue
                row.update({'obj_val': it['obj_val'], 'mip_gap': it['mip_gap'], 'support': support,
                            'support_size': len(support), 'numerical_audit_valid': True,
                            'support_abs_flux_numerical': dict(zip(support, mags))})
                if eng.m.Status == GRB.OPTIMAL:
                    row['k_numerical'] = int(round(eng.m.ObjVal))
                # parity route: same model, Cuts=0, from scratch
                eng.m.reset()
                apply_params(eng.m, policy, budget, log_path)
                eng.m.Params.Cuts = 0
                with ledger.call(stage='spectrum_parity', kind='milp', detail={'reaction': j}) as rec:
                    eng.m.optimize()
                    rec.done(status=str(eng.m.Status), runtime_sec=eng.m.Runtime)
                eng.counts['milp'] += 1
                parity = {'status_code': eng.m.Status, 'sol_count': eng.m.SolCount}
                if eng.m.SolCount:
                    parity['obj_val'] = float(eng.m.ObjVal)
                    if parity['obj_val'] < it['obj_val'] - .5:
                        k2, s2, m2_, g2 = eng.classify(None)
                        parity['outcome'] = k2
                        if k2 == 'valid':
                            parity['support'] = s2
                            row.update({'support': s2, 'support_size': len(s2), 'obj_val': parity['obj_val'],
                                        'support_abs_flux_numerical': dict(zip(s2, g2)),
                                        'prescribed_route_was_worse': True})
                            if eng.m.Status == GRB.OPTIMAL:
                                row['k_numerical'] = int(round(eng.m.ObjVal))
                row['parity_route_cuts0'] = parity
                break
            row.update({'iterations': len(iterations), 'wall_sec': time.time() - t_j0, 'milp_calls': iterations,
                        'cut_counts_after': dict(eng.counts)})
            rows[j] = row
            eng.z[j].LB = 0.0
            print(tag, j, row['status'], row.get('k_numerical'), eng.counts, flush=True)
    finally:
        ledger.close()
    save(dest, {'family': family, 'shard': shard, 'shards': shards, 'reduction': info, 'rows': rows,
                'labels': {'k_numerical': 'NUMERICAL optimum of min sum z s.t. z_j = 1 (Gurobi, tolerance 1e-9), '
                                          'after globally valid numerical cuts of patterns whose exactly rounded LP completion fails'},
                'finished_utc': utc()})


def run_spectrum_audit(cfg, workers):
    out = out_dir(cfg)
    deadline = deadline_ts(cfg)
    result = {'labels': {'k_numerical': 'NUMERICAL: Gurobi optimum of min sum z subject to z_j = 1; '
                                         'a numerical lower bound only in the numerical sense',
                         'k_exact_upper': 'EXACT UPPER bound on k_j*: size of the returned support after a Z3 '
                                          'rational point with exactly that support passed checked_point'},
              'families': {}}
    for family in cfg['families']:
        rows = {}
        for p in sorted((out / 'spectrum').glob(family + '_s*.json.gz')):
            rows.update(load(p)['rows'])
        if not rows:
            continue
        supports = [r['support'] for r in rows.values() if r.get('support') and r.get('numerical_audit_valid')]
        results, _ = run_audit_supports(cfg, family, supports, workers, 'spectrum_' + family, deadline)
        by_key = {support_key(r['support']): r for r in results if r}
        for j, r in rows.items():
            if r.get('support'):
                a = by_key.get(support_key(r['support']))
                r['exact_audit_status'] = None if a is None else a.get('status')
                r['exact_positive'] = bool(a and a.get('exact_positive'))
                if r['exact_positive']:
                    r['k_exact_upper'] = len(r['support'])
        result['families'][family] = {'reactions': rows, 'n_reactions': len(rows),
                                      'n_optimal': sum(r.get('status') == 'optimal' for r in rows.values()),
                                      'n_exact_upper': sum('k_exact_upper' in r for r in rows.values())}
    save(out / 'participation_spectrum_numerical.json', result)


# ---------------------------------------------------------------- schedule
def run_schedule(cfg):
    out = out_dir(cfg)
    res = cfg['resources']
    deadline = deadline_ts(cfg)
    budget = res['cpu_budget_cores']
    g_threads = cfg['gurobi']['Threads']
    py = sys.executable
    me = str(Path(__file__).resolve())
    pids = out / 'pids.txt'
    state_path = out / 'scheduler_state.json'
    enum_queue = []
    order = [('ecoli_native', 10), ('ecoli_native', 11), ('ecoli_glcd_unavailable', 15),
             ('ecoli_glcd_unavailable', 16)]
    order += [('putida_maintenance_fba', c) for c in cfg['families']['putida_maintenance_fba']['ceilings']]
    for fam, c in order:
        if not (out / 'enum' / f'{fam}_C{c}.json.gz').exists():
            enum_queue.append((fam, c))
    spectrum_queue = [(fam, 0, 1) for fam in cfg['families']
                      if not (out / 'spectrum' / f'{fam}_s0of1.json.gz').exists()]
    audit_queue = []
    audits_done = set()
    for fam, c in order:
        if (out / 'enum' / f'{fam}_C{c}.json.gz').exists() and not (out / 'audit' / f'{fam}_C{c}.json.gz').exists():
            audit_queue.append((fam, c))
    running = {}
    capped = {}
    events = []

    def launch(kind, args, cores, name):
        log = out / 'logs' / (name + '.out')
        log.parent.mkdir(parents=True, exist_ok=True)
        stream = log.open('a')
        env = dict(os.environ, OMP_NUM_THREADS='1', PYTHONUNBUFFERED='1')
        proc = subprocess.Popen([py, me, *args], stdout=stream, stderr=subprocess.STDOUT, cwd=str(REPO),
                                env=env, start_new_session=True)
        with pids.open('a') as p:
            p.write(f'{proc.pid}\t{kind}\t{name}\t{utc()}\n')
        running[name] = {'proc': proc, 'cores': cores, 'kind': kind, 'args': args, 'started': time.time()}
        events.append({'utc': utc(), 'event': 'launch', 'name': name, 'pid': proc.pid, 'cores': cores})
        print(utc(), 'launch', name, proc.pid, cores, flush=True)

    while True:
        # reap
        for name in list(running):
            r = running[name]
            if r['proc'].poll() is not None:
                events.append({'utc': utc(), 'event': 'exit', 'name': name, 'rc': r['proc'].returncode,
                               'wall_sec': time.time() - r['started']})
                print(utc(), 'exit', name, r['proc'].returncode, flush=True)
                del running[name]
                if r['kind'] == 'enum':
                    fam, c = r['args'][2], int(r['args'][4])
                    path = out / 'enum' / f'{fam}_C{c}.json.gz'
                    if path.exists():
                        rec = load(path)
                        pool = rec.get('pool') or {}
                        if pool.get('sol_count', 0) >= cfg['gurobi']['PoolSolutions'] and \
                                cfg['families'][fam]['stop_higher_ceilings_after_cap']:
                            capped[fam] = min(capped.get(fam, 10 ** 9), c)
                            print(utc(), 'cap reached', fam, c, flush=True)
                        if rec.get('supports'):
                            audit_queue.append((fam, c))
        # apply cap rule: no further launches above the capped ceiling; stop running ones above it
        for fam, c0 in capped.items():
            before = len(enum_queue)
            enum_queue[:] = [(f, c) for f, c in enum_queue if not (f == fam and c > c0)]
            if len(enum_queue) != before:
                events.append({'utc': utc(), 'event': 'cancel_higher', 'family': fam, 'above': c0})
            for name, r in list(running.items()):
                if r['kind'] == 'enum' and r['args'][2] == fam and int(r['args'][4]) > c0:
                    os.killpg(r['proc'].pid, signal.SIGTERM)
                    events.append({'utc': utc(), 'event': 'terminate_higher', 'name': name, 'pid': r['proc'].pid})
                    print(utc(), 'terminate', name, flush=True)
                    r['kind'] = 'enum_terminated'
        now = time.time()
        # hard deadline: stop only our own children
        if now > deadline:
            for name, r in running.items():
                try:
                    os.killpg(r['proc'].pid, signal.SIGTERM)
                    events.append({'utc': utc(), 'event': 'deadline_terminate', 'name': name})
                except ProcessLookupError:
                    pass
            break
        used = sum(r['cores'] for r in running.values())
        n_gurobi = sum(1 for r in running.values() if r['kind'] in ('enum', 'spectrum'))
        disk_ok = free_disk_gb() >= res['min_free_disk_gb']
        left = deadline - now
        # enumerations
        while disk_ok and enum_queue and n_gurobi < res['max_concurrent_gurobi_jobs'] and used + g_threads <= budget \
                and left > res['launch_margin_sec']:
            fam, c = enum_queue.pop(0)
            avail = left - 600
            exp_wall = int(min(cfg['expansion']['wall_cap_sec'], avail / 4))
            limit = int(min(cfg['gurobi']['TimeLimit'], avail / 4))
            en_wall = int(min(cfg['enumeration']['wall_cap_sec'], avail / 2))
            launch('enum', ['enumerate', '--family', fam, '--ceiling', str(c), '--time-limit', str(limit),
                            '--expansion-wall', str(exp_wall), '--enumeration-wall', str(en_wall)],
                   g_threads, f'enum_{fam}_C{c}')
            used += g_threads; n_gurobi += 1
        # audits: one per family at a time
        busy = {r['args'][2] for r in running.values() if r['kind'] in ('audit', 'spectrum_audit')}
        spectrum_audit_running = any(r['kind'] == 'spectrum_audit' for r in running.values())
        for item in list(audit_queue):
            fam, c = item
            if fam in busy or spectrum_audit_running:
                continue
            free = budget - used
            if free < 2 or left < 600:
                break
            workers = min(free, 20, 16)
            audit_queue.remove(item)
            launch('audit', ['audit', '--family', fam, '--ceiling', str(c), '--workers', str(workers)],
                   workers, f'audit_{fam}_C{c}')
            used += workers; busy.add(fam)
        # spectrum: lower priority, only when no enumeration is waiting
        if not enum_queue:
            while disk_ok and spectrum_queue and n_gurobi < res['max_concurrent_gurobi_jobs'] and \
                    used + cfg['spectrum']['threads'] <= budget and left > 1200:
                fam, s, n = spectrum_queue.pop(0)
                launch('spectrum', ['spectrum', '--family', fam, '--shard', str(s), '--shards', str(n)],
                       cfg['spectrum']['threads'], f'spectrum_{fam}_s{s}of{n}')
                used += cfg['spectrum']['threads']; n_gurobi += 1
        spectrum_running = any(r['kind'] == 'spectrum' for r in running.values())
        spectrum_files = list((out / 'spectrum').glob('*.json.gz')) if (out / 'spectrum').exists() else []
        if not spectrum_queue and not spectrum_running and spectrum_files and \
                not (out / 'participation_spectrum_numerical.json').exists() and \
                not any(r['kind'] in ('spectrum_audit', 'audit') for r in running.values()) and \
                budget - used >= 2 and left > 600 and not any(k == 'spectrum_audit' for k in [e.get('kind') for e in events]):
            workers = min(budget - used, 16)
            launch('spectrum_audit', ['spectrum-audit', '--workers', str(workers)], workers, 'spectrum_audit')
            events[-1]['kind'] = 'spectrum_audit'
        save(state_path, {'utc': utc(), 'running': {k: {'pid': r['proc'].pid, 'cores': r['cores'], 'kind': r['kind']}
                                                     for k, r in running.items()},
                          'enum_queue': enum_queue, 'audit_queue': audit_queue, 'spectrum_queue': spectrum_queue,
                          'capped': capped, 'events': events})
        nothing_left = not running and not enum_queue and not audit_queue and not spectrum_queue and \
            ((out / 'participation_spectrum_numerical.json').exists() or not spectrum_files)
        if nothing_left:
            break
        time.sleep(15)
    save(state_path, {'utc': utc(), 'finished': True, 'enum_queue': enum_queue, 'audit_queue': audit_queue,
                      'capped': capped, 'events': events})


def run_schedule2(cfg):
    """Launch every job as its own OS process inside the core budget and deadline."""
    out = out_dir(cfg)
    res = cfg['resources']
    deadline = deadline_ts(cfg)
    budget = res['cpu_budget_cores']
    py, me = sys.executable, str(Path(__file__).resolve())
    pids, state_path = out / 'pids.txt', out / 'scheduler_state.json'
    fams = cfg['families']
    max_c = {f: max(v['ceilings']) for f, v in fams.items()}
    min_s = {'putida_maintenance_fba': 10, 'ecoli_native': 10, 'ecoli_glcd_unavailable': 14}
    queue = []   # (priority, kind, name, args, cores, done_path)
    for f in fams:
        for s_ in range(min_s[f], max_c[f] + 1):
            queue.append((0, 'z3size', f'z3size_{f}_S{s_}', ['z3size', '--family', f, '--size', str(s_)], 1,
                          out / 'z3size' / f'{f}_S{s_}.json.gz'))
    for f in fams:
        for c in fams[f]['ceilings']:
            queue.append((1, 'z3union', f'z3union_{f}_C{c}', ['z3union', '--family', f, '--ceiling', str(c)], 1,
                          out / 'z3union' / f'{f}_C{c}.json.gz'))
    for f in fams:
        for c in fams[f]['ceilings']:
            queue.append((2, 'enum', f'enum_{f}_C{c}', ['enumerate', '--family', f, '--ceiling', str(c)], 2,
                          out / 'enum' / f'{f}_C{c}.json.gz'))
    for f in fams:
        queue.append((3, 'spectrum', f'spectrum_{f}', ['spectrum', '--family', f, '--shard', '0', '--shards', '1'], 2,
                      out / 'spectrum' / f'{f}_s0of1.json.gz'))
    queue = [q for q in queue if not q[5].exists()]
    queue.sort(key=lambda q: q[0])
    running, events, audits_queued = {}, [], set()

    def launch(kind, name, args, cores):
        log = out / 'logs' / (name + '.out')
        log.parent.mkdir(parents=True, exist_ok=True)
        stream = log.open('a')
        env = dict(os.environ, OMP_NUM_THREADS='1', PYTHONUNBUFFERED='1')
        proc = subprocess.Popen([py, me, *args], stdout=stream, stderr=subprocess.STDOUT, cwd=str(REPO),
                                env=env, start_new_session=True)
        with pids.open('a') as p:
            p.write(f'{proc.pid}\t{kind}\t{name}\t{utc()}\n')
        running[name] = {'proc': proc, 'cores': cores, 'kind': kind, 'args': args, 'started': time.time()}
        events.append({'utc': utc(), 'event': 'launch', 'name': name, 'pid': proc.pid, 'cores': cores})
        print(utc(), 'launch', name, proc.pid, cores, flush=True)

    while True:
        for name in list(running):
            r = running[name]
            if r['proc'].poll() is not None:
                events.append({'utc': utc(), 'event': 'exit', 'name': name, 'rc': r['proc'].returncode,
                               'wall_sec': time.time() - r['started']})
                print(utc(), 'exit', name, r['proc'].returncode, flush=True)
                del running[name]
                if r['kind'] == 'enum':
                    f, c = r['args'][2], r['args'][4]
                    queue.append((4, 'audit', f'audit_{f}_C{c}', ['audit', '--family', f, '--ceiling', c], None,
                                  out / 'audit' / f'{f}_C{c}.json.gz'))
        now = time.time()
        left = deadline - now
        if left <= 0:
            for name, r in running.items():
                try:
                    os.killpg(r['proc'].pid, signal.SIGTERM)
                    events.append({'utc': utc(), 'event': 'deadline_terminate', 'name': name, 'pid': r['proc'].pid})
                except ProcessLookupError:
                    pass
            break
        used = sum(r['cores'] for r in running.values())
        disk_ok = free_disk_gb() >= res['min_free_disk_gb']
        busy_families = {r['args'][2] for r in running.values() if r['kind'] in ('audit', 'spectrum_audit')}
        spectrum_audit_running = any(r['kind'] == 'spectrum_audit' for r in running.values())
        for item in list(queue):
            pri, kind, name, args, cores, done = item
            if not disk_ok:
                break
            if done.exists():
                queue.remove(item); continue
            free = budget - used
            if kind == 'z3size':
                if free < 1 or left < 1200: continue
                wall = int(left - cfg['z3_enumeration']['per_check_timeout_sec'] - 120)
                args = args + ['--wall', str(wall)]
            elif kind == 'z3union':
                if free < 1 or left < 900: continue
                args = args + ['--wall', str(int(min(1800, left - 700)))]
            elif kind == 'enum':
                if free < 2 or left < 1500: continue
                avail = left - 900
                args = args + ['--time-limit', str(int(min(600, avail / 4))), '--expansion-wall',
                               str(int(min(600, avail / 4))), '--enumeration-wall', str(int(min(900, avail / 3)))]
            elif kind == 'spectrum':
                if free < 2 or left < 1500 or any(q[1] in ('z3union', 'enum') for q in queue): continue
            elif kind == 'audit':
                fam = args[2]
                if free < 2 or left < 600 or fam in busy_families or spectrum_audit_running: continue
                cores = min(free, 8)
                args = args + ['--workers', str(cores)]
                busy_families.add(fam)
            queue.remove(item)
            launch(kind, name, args, cores)
            used += cores
        spectrum_done = all((out / 'spectrum' / f'{f}_s0of1.json.gz').exists() for f in fams)
        if spectrum_done and not (out / 'participation_spectrum_numerical.json').exists() and \
                not any(r['kind'] in ('audit', 'spectrum_audit') for r in running.values()) and \
                budget - used >= 2 and left > 600 and not any(e.get('name') == 'spectrum_audit' for e in events):
            w = min(budget - used, 8)
            launch('spectrum_audit', 'spectrum_audit', ['spectrum-audit', '--workers', str(w)], w)
        save(state_path, {'utc': utc(), 'running': {k: {'pid': r['proc'].pid, 'cores': r['cores'], 'kind': r['kind']}
                                                     for k, r in running.items()},
                          'queue': [q[2] for q in queue], 'events': events})
        if not running and not queue and (spectrum_done and (out / 'participation_spectrum_numerical.json').exists()):
            break
        if not running and not queue and left < 600:
            break
        time.sleep(10)
    save(state_path, {'utc': utc(), 'finished': True, 'queue': [q[2] for q in queue], 'events': events})


def _read_size(out, family, size):
    seed = out / 'z3size' / f'{family}_S{size}.seed.jsonl'
    if seed.exists():
        return _read_cubes(out, family, size, seed)
    path = out / 'z3size' / f'{family}_S{size}.json.gz'
    if path.exists():
        r = load(path)
        if 'error' in r:
            return {'supports': [], 'flux': [], 'exhaustive': False, 'status': 'error: ' + r['error'],
                    'native_sec': 0., 'wall_sec': 0.}
        return {'supports': r['supports'], 'flux': r['support_flux_exact'], 'exhaustive': r['exhaustive_z3_unsat'],
                'status': r['end_status'], 'native_sec': r['native_sec'], 'wall_sec': r['wall_sec']}
    prog = out / 'z3size' / f'{family}_S{size}.progress.jsonl'
    sups, flux, wall, native = [], [], 0., 0.
    if prog.exists():
        for line in prog.read_text().splitlines():
            if line.strip():
                try:
                    d = json.loads(line)
                except json.JSONDecodeError:
                    continue
                sups.append(d['support']); flux.append(d['flux']); wall = d['elapsed_sec']
                native += d.get('native_sec', 0.)
    return {'supports': sups, 'flux': flux, 'exhaustive': False,
            'status': 'unfinished (progress file only)' if prog.exists() else 'not run',
            'native_sec': native, 'wall_sec': wall}


def _read_cubes(out, family, size, seed):
    sups, flux, seen = [], [], set()
    for line in seed.read_text().splitlines():
        if line.strip():
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            k = support_key(d['support'])
            if k not in seen:
                seen.add(k); sups.append(d['support']); flux.append(d['flux'])
    meta = json.loads((out / 'z3size' / f'{family}_S{size}.cubes.json').read_text())
    exhaustive, statuses, native, wall = True, [], 0., 0.
    n = 2 ** len(meta['splits'])
    for cube in range(n):
        # a refined cube's own progress is a seed; its leaves decide exhaustion
        tree, ex = _read_cube_tree(out, family, size, meta, cube, n)
        exhaustive = exhaustive and ex
        for part in tree:
            statuses.append(part['status']); native += part['native_sec']; wall += part['wall_sec']
            for sup, fl in zip(part['supports'], part['flux']):
                k = support_key(sup)
                if k not in seen:
                    seen.add(k); sups.append(sup); flux.append(fl)
    return {'supports': sups, 'flux': flux, 'exhaustive': exhaustive,
            'status': 'cubes: ' + ', '.join(statuses), 'native_sec': native + meta.get('seed_native_sec', 0.),
            'wall_sec': wall + meta.get('seed_wall_sec', 0.), 'cubes': meta}


def _read_size_file(out, tag):
    path = out / 'z3size' / (tag + '.json.gz')
    if path.exists():
        r = load(path)
        if 'error' in r:
            return {'supports': [], 'flux': [], 'exhaustive': False, 'status': 'error', 'native_sec': 0., 'wall_sec': 0.}
        return {'supports': r['supports'], 'flux': r['support_flux_exact'], 'exhaustive': r['exhaustive_z3_unsat'],
                'status': r['end_status'], 'native_sec': r['native_sec'], 'wall_sec': r['wall_sec']}
    prog = out / 'z3size' / (tag + '.progress.jsonl')
    sups, flux, wall, native = [], [], 0., 0.
    if prog.exists():
        for line in prog.read_text().splitlines():
            if line.strip():
                try:
                    d = json.loads(line)
                except json.JSONDecodeError:
                    continue
                sups.append(d['support']); flux.append(d['flux']); wall = d['elapsed_sec']; native += d.get('native_sec', 0.)
    return {'supports': sups, 'flux': flux, 'exhaustive': False, 'status': 'unfinished', 'native_sec': native, 'wall_sec': wall}


def run_summarize(cfg):
    out = out_dir(cfg)
    min_s = {'putida_maintenance_fba': 10, 'ecoli_native': 10, 'ecoli_glcd_unavailable': 14}
    summary = {'phase_id': cfg['phase_id'], 'generated_utc': utc(), 'epsilon': cfg['epsilon'],
               'labels': {
                   'N_exact': 'Number of distinct supports with at most C counted active reactions (minimal and non-minimal). Every counted support is an EXACT positive (Z3 rational point, checked_point on data/untightened_data/original_data).',
                   'exhaustive': 'TRUE only when every exact-size enumeration s <= C ended in Z3 UNSAT after blocking all found supports (exact arithmetic; not independently proof-checked). Otherwise N is a lower bound.',
                   'gurobi': 'All Gurobi figures are NUMERICAL and are reported as a comparator; see numerical_findings.',
                   'flux_profile': 'Max |v_j| over the exact Z3 witnesses (one rational point per support). These are witness values chosen by the solver, not flux capacities.'},
               'families': {}, 'incidents': [], 'warnings': []}
    archived_minimal_lower = {f: v['archived_minimum']['qualified_lower'] for f, v in cfg['families'].items()}
    for family, fcfg in cfg['families'].items():
        fam = {'ceilings': {}}
        archived = {}
        for c, p in fcfg['archived_exact_unions'].items():
            r = load(REPO / p)
            closed = r['union_closed'] or str(c) in fcfg.get('archived_closure_extensions', {})
            if str(c) in fcfg.get('archived_closure_extensions', {}):
                ext = load(REPO / fcfg['archived_closure_extensions'][str(c)])
                closed = closed or ext.get('qualified_negative', False)
            archived[int(c)] = {'a_minus': sorted(r['a_minus']), 'a_plus': sorted(r['a_plus']), 'closed': bool(closed)}
        fam['archived_unions'] = {c: {'a_minus_size': len(v['a_minus']), 'a_plus_size': len(v['a_plus']),
                                      'closed': v['closed']} for c, v in archived.items()}
        max_c = max(fcfg['ceilings'])
        sizes = {s: _read_size(out, family, s) for s in range(min_s[family], max_c + 1)}
        fam['sizes'] = {s: {'n_supports': len(v['supports']), 'exhaustive': v['exhaustive'], 'status': v['status'],
                            'native_sec': v['native_sec'], 'wall_sec': v['wall_sec']} for s, v in sizes.items()}
        qual = {}
        for s_ in sizes:
            qp = out / 'qualification' / f'{family}_S{s_}.json'
            if qp.exists():
                q = json.loads(qp.read_text())
                qual[s_] = q
                fam['sizes'][s_]['qualified_exhaustion'] = q['qualified_negative']
                fam['sizes'][s_]['qualification'] = {k: q.get(k) for k in ['z3', 'cvc5', 'ethos', 'wall_sec', 'missed_supports_found', 'query_sha256']}
                if q.get('missed_supports_found'):
                    summary['incidents'].append({'family': family, 'size': s_, 'why': 'qualification query found a support the enumeration missed',
                                                 'supports': q['missed_supports_found']})
        all_exact = []
        for s, v in sizes.items():
            for sup, fl in zip(v['supports'], v['flux']):
                all_exact.append((s, sup, fl))
        # ---- incident checks on every exact support
        for s, sup, fl in all_exact:
            if s < archived_minimal_lower[family]:
                summary['incidents'].append({'family': family, 'support': sup, 'why': 'below the qualified minimum'})
            for c, a in archived.items():
                if a['closed'] and s <= c and not set(sup) <= set(a['a_minus']):
                    summary['incidents'].append({'family': family, 'support': sup, 'ceiling': c,
                                                 'outside': sorted(set(sup) - set(a['a_minus'])),
                                                 'why': 'exact support contains a reaction excluded by a qualified refutation'})
        for c in fcfg['ceilings']:
            sel = [(s, sup, fl) for s, sup, fl in all_exact if s <= c]
            exhaustive = all(sizes[s]['exhaustive'] for s in range(min_s[family], c + 1))
            supports = [sup for _, sup, _ in sel]
            hist = {}
            for s, _, _ in sel:
                hist[s] = hist.get(s, 0) + 1
            union = sorted(set().union(*map(set, supports))) if supports else []
            qualified = exhaustive and all(qual.get(s_, {}).get('qualified_negative') for s_ in range(min_s[family], c + 1))
            entry = {'N': len(supports), 'N_label': ('exact count (exhaustive; every size qualified by Z3+cvc5 UNSAT and an Ethos-checked refutation)'
                                                     if qualified else 'exact count (exhaustive by Z3 UNSAT, not proof-checked)')
                     if exhaustive else 'lower bound (exact positives)', 'exhaustion_qualified': qualified,
                     'exhaustive': exhaustive, 'histogram': hist, 'union_size': len(union), 'union': union}
            prof = {}
            for _, sup, fl in sel:
                for j in sup:
                    prof[j] = max(prof.get(j, 0.), abs(float(Fraction(fl[j]))))
            entry['participant_max_abs_flux_exact_witness'] = dict(sorted(prof.items()))
            entry['participants_floor_level_only'] = sorted(j for j, x in prof.items() if x <= 1e-6)
            if exhaustive and supports:
                order = sorted(range(len(supports)), key=lambda i: len(supports[i]))
                minimal = []
                for i in order:
                    S = set(supports[i])
                    if not any(set(m) < S for m in minimal):
                        minimal.append(supports[i])
                mu = sorted(set().union(*map(set, minimal)))
                mh = {}
                for m_ in minimal:
                    mh[len(m_)] = mh.get(len(m_), 0) + 1
                entry['minimal'] = {'count': len(minimal), 'histogram': mh, 'union': mu, 'union_size': len(mu),
                                    'union_reactions_only_in_non_minimal_supports': sorted(set(union) - set(mu)),
                                    'supports': minimal}
                mprof = {j: prof[j] for j in mu}
                entry['minimal']['participants_floor_level_only'] = sorted(j for j, x in mprof.items() if x <= 1e-6)
                entry['minimal']['non_minimal_only_equals_floor_level_only'] = \
                    set(entry['minimal']['union_reactions_only_in_non_minimal_supports']) == set(entry['participants_floor_level_only'])
            if c in archived:
                a = archived[c]
                entry['archived'] = {'a_minus_size': len(a['a_minus']), 'a_plus_size': len(a['a_plus']), 'closed': a['closed'],
                                     'exact_union_equals_archived': union == a['a_minus'] if a['closed'] else None,
                                     'exact_union_minus_archived': sorted(set(union) - set(a['a_plus'])),
                                     'archived_minus_exact_union': sorted(set(a['a_minus']) - set(union))}
                if a['closed'] and exhaustive and union != a['a_minus']:
                    summary['incidents'].append({'family': family, 'ceiling': c, 'why': 'exhaustive exact union differs from the archived closed union',
                                                 'exact_only': sorted(set(union) - set(a['a_minus'])),
                                                 'archived_only': sorted(set(a['a_minus']) - set(union))})
                if a['closed'] and not exhaustive and not set(union) <= set(a['a_minus']):
                    summary['incidents'].append({'family': family, 'ceiling': c, 'why': 'exact union exceeds closed archived union'})
            # union loop
            zp = out / 'z3union' / f'{family}_C{c}.json.gz'
            if zp.exists():
                z = load(zp)
                entry['z3_union_loop'] = {k: z.get(k) for k in ['n_queries', 'discovery_queries', 'union_size',
                                                                 'closed_by_z3_unsat', 'wall_sec', 'native_sec', 'end', 'error']}
                if z.get('union') is not None and z.get('closed_by_z3_unsat') and exhaustive and sorted(z['union']) != union:
                    summary['incidents'].append({'family': family, 'ceiling': c, 'why': 'Z3 union loop and exhaustive exact enumeration disagree',
                                                 'loop_only': sorted(set(z['union']) - set(union)),
                                                 'enumeration_only': sorted(set(union) - set(z['union']))})
            entry['time_to_exhaustion_native_sec'] = sum(sizes[s]['native_sec'] for s in range(min_s[family], c + 1))
            entry['time_to_exhaustion_wall_sec'] = sum(sizes[s]['wall_sec'] for s in range(min_s[family], c + 1))
            # gurobi comparator
            gp_ = out / 'enum' / f'{family}_C{c}.json.gz'
            if gp_.exists():
                g = load(gp_)
                exact_keys = {support_key(s_) for s_ in supports}
                def cmp(keys):
                    keys = set(keys)
                    return {'n': len(keys), 'not_exact': len(keys - exact_keys) if exhaustive else None,
                            'exact_missed': len(exact_keys - keys)}
                ge = {'error': g.get('error')}
                if 'expansion' in g:
                    e = g['expansion']
                    ge['expansion'] = {k: e.get(k) for k in ['milp_calls', 'discovery_calls', 'union_size', 'closed_numerically',
                                                             'total_wall_sec', 'milp_solver_sec', 'cut_counts']}
                    ge['expansion']['union_minus_exact'] = sorted(set(e['union']) - set(union))
                    ge['expansion']['exact_minus_union'] = sorted(set(union) - set(e['union']))
                for pk in ('pool', 'pool_cuts0'):
                    if pk in g:
                        p_ = g[pk]
                        ge[pk] = {k: p_.get(k) for k in ['status', 'sol_count', 'exhaustive_numerical_flag', 'raw_valid_members',
                                                         'raw_audit_failures', 'polish_lp_not_optimal', 'n_supports', 'union_size',
                                                         'runtime_sec', 'wall_sec']}
                        ge[pk]['vs_exact'] = cmp(p_.get('support_keys', []))
                if 'cut_loop' in g:
                    ge['cut_loop'] = {**{k: g['cut_loop'].get(k) for k in ['exhaustive_numerical', 'end_status', 'wall_sec', 'cut_counts']},
                                      'n_supports': g.get('n_supports'), 'union_size': g.get('union_size'),
                                      'vs_exact': cmp(support_key(s_) for s_ in g.get('supports', []))}
                entry['gurobi_numerical'] = ge
            ap = out / 'audit' / f'{family}_C{c}.json.gz'
            if ap.exists():
                a_ = load(ap)
                entry['exact_audit_of_gurobi_supports'] = {k: a_.get(k) for k in ['selected', 'audited', 'passed_exact',
                                                                                    'failed_exact', 'undecided', 'sample_rule',
                                                                                    'not_reached_before_deadline']}
            fam['ceilings'][c] = entry
        # exact spectrum from the enumeration
        spec = {}
        exh_upto = min_s[family] - 1
        for s in range(min_s[family], max_c + 1):
            if sizes[s]['exhaustive']:
                exh_upto = s
            else:
                break
        for s, sup, _ in sorted(all_exact, key=lambda t: t[0]):
            for j in sup:
                if j not in spec:
                    spec[j] = {'k_upper_exact': s, 'k_exact': s if s <= exh_upto + 1 and all(
                        sizes[t]['exhaustive'] for t in range(min_s[family], s)) else None}
        fam['spectrum_from_enumeration'] = {'exhaustive_through_size': exh_upto, 'reactions': spec,
                                            'label': 'k_upper_exact: smallest exact support containing j found; k_exact set when all smaller sizes were exhaustively enumerated (Z3 UNSAT, not proof-checked)'}
        summary['families'][family] = fam
    sp_path = out / 'participation_spectrum_numerical.json'
    if sp_path.exists():
        sp = load(sp_path)
        sp['labels']['k_exact_enumeration'] = ('From the exact Z3 enumeration: smallest exact support containing j '
                                               '(k_upper_exact); k_exact when every smaller size ended in Z3 UNSAT '
                                               '(not independently proof-checked)')
        agreement = {}
        for family, fd in sp['families'].items():
            ex = summary['families'].get(family, {}).get('spectrum_from_enumeration', {}).get('reactions', {})
            stats = {'k_exact_known': 0, 'numerical_equals_exact': 0, 'numerical_below_exact': 0,
                     'numerical_above_exact': 0, 'disagreements': []}
            for j, row in fd['reactions'].items():
                e = ex.get(j)
                row['exact_enumeration'] = e
                if e and e.get('k_exact') is not None:
                    stats['k_exact_known'] += 1
                    k = row.get('k_numerical')
                    if k is None:
                        continue
                    if k == e['k_exact']:
                        stats['numerical_equals_exact'] += 1
                    else:
                        stats['numerical_below_exact' if k < e['k_exact'] else 'numerical_above_exact'] += 1
                        stats['disagreements'].append({'reaction': j, 'k_numerical': k, 'k_exact': e['k_exact']})
            fd['numerical_vs_exact_enumeration'] = stats
            agreement[family] = {k: v for k, v in stats.items() if k != 'disagreements'}
        save(sp_path, sp)
        summary['participation_spectrum'] = {'file': str(sp_path.relative_to(REPO)), 'numerical_vs_exact': agreement}
        save(out / 'summary.json', summary)
    other = REPO / 'results/census/ceiling_series/summary.json'
    if other.exists():
        o = load(other)
        comp = {'path': str(other.relative_to(REPO)), 'present': True, 'generated_utc': o.get('generated_utc'),
                'family': 'putida_maintenance_fba', 'ceilings': {}}
        fam = summary['families']['putida_maintenance_fba']
        for u in o.get('unions', []):
            c = u['ceiling']
            e = fam['ceilings'].get(c)
            if e is None:
                continue
            row = {'their_a_minus_size': u['a_minus_size'], 'their_closed': u['closed'],
                   'their_discovery_queries': u.get('discovery_queries'), 'their_queries': u.get('queries'),
                   'their_query_wall_sec': u.get('query_wall_sec'), 'our_N': e['N'], 'our_exhaustive': e['exhaustive'],
                   'our_union_size': e['union_size'],
                   'our_union_minus_their_a_plus': sorted(set(e['union']) - set(u['a_plus'])),
                   'their_a_minus_minus_our_union': sorted(set(u['a_minus']) - set(e['union']))}
            row['union_equal'] = e['union'] == sorted(u['a_minus']) if (u['closed'] and e['exhaustive']) else None
            comp['ceilings'][c] = row
            if u['closed'] and row['our_union_minus_their_a_plus']:
                summary['incidents'].append({'family': 'putida_maintenance_fba', 'ceiling': c,
                                             'why': 'exact support contains a reaction excluded by a qualified refutation of the ceiling series',
                                             'reactions': row['our_union_minus_their_a_plus']})
            if row['union_equal'] is False:
                summary['incidents'].append({'family': 'putida_maintenance_fba', 'ceiling': c,
                                             'why': 'exhaustive exact union differs from the closed ceiling-series union',
                                             'ours_only': row['our_union_minus_their_a_plus'],
                                             'theirs_only': row['their_a_minus_minus_our_union']})
        ours = fam.get('spectrum_from_enumeration', {}).get('reactions', {})
        sp_cmp = {'agree': 0, 'disagree': [], 'their_exact_not_in_our_enumeration': []}
        for r in o.get('participation_spectrum', {}).get('reactions', []):
            if not r.get('exact'):
                continue
            mine = ours.get(r['reaction'])
            if mine is None:
                sp_cmp['their_exact_not_in_our_enumeration'].append(r['reaction'])
            elif mine.get('k_exact') is not None:
                if mine['k_exact'] == r['lo']:
                    sp_cmp['agree'] += 1
                else:
                    sp_cmp['disagree'].append({'reaction': r['reaction'], 'theirs': r['lo'], 'ours': mine['k_exact']})
        comp['spectrum'] = sp_cmp
        summary['ceiling_series_comparison'] = comp
    else:
        summary['ceiling_series_comparison'] = {'present': False}
    save(out / 'summary.json', summary)
    write_readme(cfg, summary)
    if summary['incidents']:
        lines = ['# INCIDENT — support_count_20261008', '', f'Generated {utc()}.', '']
        for i in summary['incidents']:
            lines.append('- ' + json.dumps(i, sort_keys=True))
        (out / 'INCIDENT.md').write_text('\n'.join(lines) + '\n')
    print('incidents', len(summary['incidents']))
    for f, fam in summary['families'].items():
        for c, e in fam['ceilings'].items():
            print(f, c, e['N'], e['N_label'], 'union', e['union_size'], 'minimal', (e.get('minimal') or {}).get('count'),
                  'min-union', (e.get('minimal') or {}).get('union_size'), 'archived', (e.get('archived') or {}).get('a_minus_size'))


def write_readme(cfg, summary):
    out = out_dir(cfg)
    L = ['# Support count versus participation union (2026-10-08)', '',
         'Phase `' + cfg['phase_id'] + '`. Driver `scripts/census/run_support_count.py`, config '
         '`configs/census/support_count.json`. Generated ' + summary['generated_utc'] + '.', '',
         '## What was measured', '',
         'N(C) is the number of distinct supports (sets of counted reactions with |v| >= 1e-7) of feasible points '
         'with at most C counted active reactions. N(C) counts every support, minimal and non-minimal.', '',
         '**Method of record (exact positives).** Z3 QF_LRA over exact rationals on the frozen families, with the '
         'archived Boolean prefix-counter cardinality encoding. Enumeration runs per exact support size s; after each '
         'model the rational point is checked by `census_maintenance_application.checked_point` on `data`, '
         '`untightened_data` and `original_data`, and a blocking clause excludes exactly that support. '
         'N(C) = sum of the size counts for s <= C. Every counted support is therefore an exact positive; no sampling '
         'was needed because the enumeration itself audits each support. A count is labelled exhaustive only when every size <= C ended in '
         'Z3 UNSAT (exact arithmetic, **not** independently proof-checked by cvc5/Ethos). Large sizes (P. putida '
         's = 19..24) were split into 4 or 8 cubes on the activity bits of 2-3 reactions (chosen closest to 50 % '
         'frequency among the supports already found); the interrupted whole-size run is the seed '
         '(`z3size/<f>_S<s>.seed.jsonl`), its supports are blocked inside every cube, and the size is exhaustive '
         'only if every cube ended in UNSAT (`<f>_S<s>.cubes.json`). The cube procedure was validated on s = 13 '
         '(seed 30 + 4 cubes reproduced all 76 supports, `cube_test/`).', '',
         '**CENSUS-style union loop.** The same encoding, one fresh Z3 query per question "is any not-yet-seen counted '
         'reaction active in a support with at most C?", each positive checked by `checked_point`. Its final UNSAT is '
         'a Z3 decision, not the archived checked refutation.', '',
         '**Gurobi (numerical comparator only).** The sanctioned linear-activity model (LinearActivityBackend, zero '
         'columns dropped after checking emptied rows), PoolSearchMode=2 pool, plus a same-engine expansion loop and a '
         'cut loop. See the numerical findings below for why these are not the counts of record.', '']
    L += ['## Results', '',
          '| family | C | N(C) | label | sizes (s:n) | minimal | union | archived / ceiling-series A(C) | union of minimal | only in non-minimal | floor-level participants | Z3 union loop: queries / sec | exhaustion sec (sum of sizes) |',
          '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    for f, fam in summary['families'].items():
        for c, e in fam['ceilings'].items():
            mn = e.get('minimal') or {}
            ar = e.get('archived') or {}
            zl = e.get('z3_union_loop') or {}
            hist = ', '.join(f'{k}:{v}' for k, v in sorted(e['histogram'].items(), key=lambda t: int(t[0])))
            arc = '' if not ar else f"{ar['a_minus_size']}" + ('' if ar['closed'] else f"-{ar['a_plus_size']} (open)")
            cs = (summary.get('ceiling_series_comparison') or {}).get('ceilings', {}).get(c) if f == 'putida_maintenance_fba' else None
            if cs:
                arc = (arc + '; ' if arc else '') + f"{cs['their_a_minus_size']} (ceiling series{', closed' if cs['their_closed'] else ''})"
            L.append(f"| {f} | {c} | {e['N']} | {('exhaustive, qualified' if e.get('exhaustion_qualified') else 'exhaustive (Z3)') if e['exhaustive'] else 'lower bound'} | {hist} | "
                     f"{mn.get('count', '')} | {e['union_size']} | {arc} | {mn.get('union_size', '')} | "
                     f"{', '.join(mn.get('union_reactions_only_in_non_minimal_supports', []))} | "
                     f"{len(e['participants_floor_level_only'])}/{e['union_size']} | "
                     f"{zl.get('n_queries', '')} / {round(zl['wall_sec'], 1) if zl.get('wall_sec') is not None else ''} | "
                     f"{round(e['time_to_exhaustion_wall_sec'], 1)} |")
    L += ['', 'Floor-level participants: reactions whose largest |v| over all exact witnesses at that C is <= 1e-6 '
          '(witness values chosen by Z3, not flux capacities).', '']
    L += ['## Qualified exhaustion per size', '',
          'After enumeration, the query "a support of exactly size s that differs from every enumerated support" was '
          'sent through the archived negative gate (`census_process_queries.qualify_negative`: Z3 and cvc5 UNSAT on '
          'the same saved query plus a complete Ethos check of the cvc5 CPC refutation). `exhaustive, qualified` in the '
          'table above means every size <= C passed this gate; sizes below the archived qualified minimum are covered by '
          'the archived refutations.', '',
          '| family | size | supports | Z3 | cvc5 | Ethos | qualified | wall s |', '|---|---|---|---|---|---|---|---|']
    for f, fam in summary['families'].items():
        for s_, v in fam['sizes'].items():
            q = v.get('qualification')
            if not q:
                continue
            L.append(f"| {f} | {s_} | {v['n_supports']} | {(q['z3'] or {}).get('status')} | {(q['cvc5'] or {}).get('status')} | "
                     f"{(q['ethos'] or {}).get('status')} | {v.get('qualified_exhaustion')} | {round(q.get('wall_sec') or 0, 1)} |")
    L += ['']
    L += ['## Gurobi comparator (numerical)', '',
          '| family | C | exact N | expansion union / MILP calls / closed / wall s | pool members / raw-valid / supports (missed exact, non-exact) / pool s | Cuts=0 pool supports (missed, non-exact) | cut loop supports (missed, non-exact) / wall s | wrong INFEASIBLE verdicts (expansion, cut loop) |',
          '|---|---|---|---|---|---|---|---|']
    for f, fam in summary['families'].items():
        for c, e in fam['ceilings'].items():
            g = e.get('gurobi_numerical')
            if not g or 'expansion' not in g:
                continue
            ex = g['expansion']; p = g.get('pool') or {}; p0 = g.get('pool_cuts0') or {}; cl = g.get('cut_loop') or {}
            def vs(x):
                v = x.get('vs_exact') or {}
                return f"{v.get('n', '')} ({v.get('exact_missed', '')}, {v.get('not_exact', '')})"
            wi = ((ex.get('cut_counts') or {}).get('wrong_infeasible_prescribed', 0),
                  (cl.get('cut_counts') or {}).get('wrong_infeasible_prescribed', 0))
            L.append(f"| {f} | {c} | {e['N']}{'' if e['exhaustive'] else '+'} | {ex['union_size']} / {ex['milp_calls']} / {ex['closed_numerically']} / {round(ex['total_wall_sec'] or 0, 1)} | "
                     f"{p.get('sol_count', '')} / {p.get('raw_valid_members', '')} / {vs(p)} / {round(p.get('runtime_sec') or 0, 2)} | {vs(p0)} | {vs(cl)} / {round(cl.get('wall_sec') or 0, 1)} | {wi[0]}, {wi[1]} |")
    L += ['', '## Numerical findings on the Gurobi route', '',
          '1. Big-M leak: with ub = 100 and IntFeasTol = 1e-9, a direction binary at 1e-9 (accepted as 0) admits '
          '|v| <= 100 x 1e-9 = 1e-7, exactly the activity floor. Raw pool members and expansion points therefore '
          'carry floor-sized flux through reactions reported inactive; every Gurobi point here was re-solved as an LP '
          'with its rounded (z, f, b) pattern fixed exactly before use.',
          '2. Wrong INFEASIBLE verdicts: with Presolve=0, NumericFocus=3 the expansion and cut loops reported '
          'INFEASIBLE on models that still had feasible patterns (found by re-solving with Cuts=0 or with default '
          'NumericFocus/Presolve); rechecks are counted in the records but did not remove every miss.',
          '3. The PoolSearchMode=2 pool is not monotone in C on P. putida (see legacy_v1_unpolished) and misses exact '
          'supports; it is reported only as a comparator.', '']
    L += ['## Run notes', '',
          '- Every launched process is in `pids.txt`; every process stopped by this session is in `pids_stopped.txt` '
          '(only own PIDs; no pgrep/pkill). Ledgers of stopped processes have no `phase_close`; their open '
          'reservations reconcile as interrupted on reopen.',
          '- At 22:55 UTC a shell quoting error launched the four size-19 cubes before three whole-size runs were '
          'stopped, so 23 cores were in use for about 10 seconds; otherwise at most 20.',
          '- The size-23 qualification query (68,290 blocked supports) timed out in both Z3 and cvc5 at 2,000 s, so '
          'C23 and C24 are exhaustive by the incremental Z3 enumeration only (not proof-checked).',
          '- Sizes 22-24 were first run whole-size, stopped at about 700 supports each, and resumed as cubes seeded '
          'with those supports; the counts include the seeds exactly once.',
          '- `legacy_v1_unpolished` to `legacy_v6_perC` hold the superseded Gurobi attempts and the debugging '
          'session that exposed the wrong INFEASIBLE verdicts; they are evidence, not results.', '']
    L += ['## Incidents', '']
    L += ['None.'] if not summary['incidents'] else ['See INCIDENT.md.']
    L += ['', '## Files', '',
          '- `summary.json` (all numbers; per-size status in `families.<f>.sizes`)',
          '- `z3size/<family>_S<s>.json.gz` and `.progress.jsonl` (every exact support with its rational fluxes)',
          '- `z3union/<family>_C<C>.json.gz` (CENSUS-style union loop on the same encoding)',
          '- `qualification/<family>_S<s>.json` and `qualification/artifacts/` (saved SMT queries, cvc5 CPC proofs, Ethos logs for the per-size exhaustion refutations)',
          '- `external_jobs.jsonl`, `scheduler_state.json` (core accounting of every launched process)',
          '- `enum/`, `audit/`, `audit_cache/` (Gurobi comparator and exact audits of its supports)',
          '- `spectrum/`, `participation_spectrum_numerical.json` (numerical spectrum with exact upper bounds)',
          '- `ledgers/` (one CensusLedger per OS process), `pids.txt`, `pids_stopped.txt`, `logs/`',
          '- `legacy_v1_unpolished` ... `legacy_v6_perC`: superseded attempts kept as evidence of the numerical findings', '']
    (out / 'README.md').write_text('\n'.join(L) + '\n')


def _alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    try:
        stat = Path(f'/proc/{pid}/stat').read_text().split()
        return stat[2] != 'Z'
    except OSError:
        return False


def _external(out):
    path = out / 'external_jobs.jsonl'
    jobs = []
    if path.exists():
        for line in path.read_text().splitlines():
            if line.strip():
                jobs.append(json.loads(line))
    return jobs


def run_split(cfg, family, size, n_splits):
    """Stop the whole-size run (own PID only), snapshot it as a seed, launch 2^k cubes."""
    out = out_dir(cfg)
    pids = out / 'pids.txt'
    name = f'z3size_{family}_S{size}'
    rows = [l.split('\t') for l in pids.read_text().splitlines() if l.strip()]
    mine = [int(r[0]) for r in rows if len(r) > 2 and r[2] == name]
    if (out / 'z3size' / f'{family}_S{size}.json.gz').exists():
        raise SystemExit('size already finished')
    for pid in mine:
        if _alive(pid):
            os.kill(pid, signal.SIGTERM)
            with (out / 'pids_stopped.txt').open('a') as st:
                st.write(f'{utc()} stopped {pid} {name} to split it into {2 ** n_splits} cubes\n')
    time.sleep(2)
    prog = out / 'z3size' / f'{family}_S{size}.progress.jsonl'
    seed = out / 'z3size' / f'{family}_S{size}.seed.jsonl'
    lines = [l for l in prog.read_text().splitlines() if l.strip()]
    good = []
    for l in lines:
        try:
            json.loads(l); good.append(l)
        except json.JSONDecodeError:
            pass
    seed.write_text('\n'.join(good) + '\n')
    import collections
    sups = [json.loads(l)['support'] for l in good]
    count = collections.Counter(j for s_ in sups for j in s_)
    n = max(1, len(sups))
    candidates = [j for j in count if 0 < count[j] < n]
    splits = sorted(candidates, key=lambda j: (abs(count[j] / n - .5), j))[:n_splits]
    last = json.loads(good[-1]) if good else {'elapsed_sec': 0.}
    meta = {'splits': splits, 'seed_supports': len(good), 'seed_wall_sec': last['elapsed_sec'],
            'seed_native_sec': sum(json.loads(l).get('native_sec', 0.) for l in good),
            'split_utc': utc(), 'rule': 'split reactions closest to 50 % frequency among the seed supports'}
    (out / 'z3size' / f'{family}_S{size}.cubes.json').write_text(json.dumps(meta, indent=1) + '\n')
    wall = int(deadline_ts(cfg) - time.time() - cfg['z3_enumeration']['per_check_timeout_sec'] - 120)
    py, me = sys.executable, str(Path(__file__).resolve())
    for cube in range(2 ** len(splits)):
        tag = f'z3cube_{family}_S{size}_cube{cube}'
        log = (out / 'logs' / (tag + '.out')).open('a')
        proc = subprocess.Popen([py, me, 'z3cube', '--family', family, '--size', str(size), '--splits', ','.join(splits),
                                 '--cube', str(cube), '--seed', str(seed.relative_to(REPO)), '--wall', str(wall)],
                                stdout=log, stderr=subprocess.STDOUT, cwd=str(REPO), start_new_session=True,
                                env=dict(os.environ, OMP_NUM_THREADS='1', PYTHONUNBUFFERED='1'))
        with pids.open('a') as p:
            p.write(f'{proc.pid}\tz3cube\t{tag}\t{utc()}\n')
        with (out / 'external_jobs.jsonl').open('a') as e:
            e.write(json.dumps({'pid': proc.pid, 'cores': 1, 'name': tag}) + '\n')
        print('launched', tag, proc.pid, flush=True)


def run_schedule3(cfg):
    """Adopts the jobs launched by schedule v2 (core accounting by PID), drops the
    Gurobi comparators above C16 (numerically unreliable and CPU better spent on
    exact cubes), and honours external cube jobs registered in external_jobs.jsonl."""
    out = out_dir(cfg)
    res = cfg['resources']
    deadline = deadline_ts(cfg)
    budget = res['cpu_budget_cores']
    py, me = sys.executable, str(Path(__file__).resolve())
    pids, state_path = out / 'pids.txt', out / 'scheduler_state.json'
    old = load(state_path)
    adopted = {name: {'pid': r['pid'], 'cores': r['cores'], 'kind': r['kind']} for name, r in old.get('running', {}).items()}
    fams = cfg['families']
    queue = []
    for f in fams:
        for c in fams[f]['ceilings']:
            if f == 'putida_maintenance_fba' and c > 16:
                continue
            queue.append(('enum', f'enum_{f}_C{c}', ['enumerate', '--family', f, '--ceiling', str(c)], 2,
                          out / 'enum' / f'{f}_C{c}.json.gz'))
    for f in fams:
        queue.append(('spectrum', f'spectrum_{f}', ['spectrum', '--family', f, '--shard', '0', '--shards', '1'], 2,
                      out / 'spectrum' / f'{f}_s0of1.json.gz'))
    for f in fams:
        for c in fams[f]['ceilings']:
            queue.append(('audit', f'audit_{f}_C{c}', ['audit', '--family', f, '--ceiling', str(c)], None,
                          out / 'audit' / f'{f}_C{c}.json.gz'))
    queue = [q for q in queue if not q[4].exists() and q[1] not in adopted]
    running, events = {}, [{'utc': utc(), 'event': 'schedule_v3_start', 'adopted': sorted(adopted)}]

    def launch(kind, name, args, cores):
        log = (out / 'logs' / (name + '.out')).open('a')
        proc = subprocess.Popen([py, me, *args], stdout=log, stderr=subprocess.STDOUT, cwd=str(REPO),
                                env=dict(os.environ, OMP_NUM_THREADS='1', PYTHONUNBUFFERED='1'), start_new_session=True)
        with pids.open('a') as p:
            p.write(f'{proc.pid}\t{kind}\t{name}\t{utc()}\n')
        running[name] = {'proc': proc, 'cores': cores, 'kind': kind, 'args': args, 'started': time.time()}
        events.append({'utc': utc(), 'event': 'launch', 'name': name, 'pid': proc.pid, 'cores': cores})
        print(utc(), 'launch', name, proc.pid, cores, flush=True)

    while True:
        for name in list(running):
            if running[name]['proc'].poll() is not None:
                events.append({'utc': utc(), 'event': 'exit', 'name': name, 'rc': running[name]['proc'].returncode})
                print(utc(), 'exit', name, running[name]['proc'].returncode, flush=True)
                del running[name]
        for name in list(adopted):
            if not _alive(adopted[name]['pid']):
                events.append({'utc': utc(), 'event': 'adopted_exit', 'name': name})
                print(utc(), 'adopted exit', name, flush=True)
                del adopted[name]
        ext = [j for j in _external(out) if _alive(j['pid'])]
        left = deadline - time.time()
        if left <= 0:
            for name, r in running.items():
                try:
                    os.killpg(r['proc'].pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
            for name, r in adopted.items():
                try:
                    os.killpg(r['pid'], signal.SIGTERM)
                except (ProcessLookupError, PermissionError):
                    pass
            for j in ext:
                try:
                    os.killpg(j['pid'], signal.SIGTERM)
                except (ProcessLookupError, PermissionError):
                    pass
            events.append({'utc': utc(), 'event': 'deadline_terminate_all'})
            break
        used = sum(r['cores'] for r in running.values()) + sum(r['cores'] for r in adopted.values()) + \
            sum(j['cores'] for j in ext)
        all_running = {**{k: r['kind'] for k, r in running.items()}, **{k: r['kind'] for k, r in adopted.items()}}
        audit_families = {k.split('_C')[0].replace('audit_', '') for k, kind in all_running.items() if kind in ('audit', 'spectrum_audit')}
        disk_ok = free_disk_gb() >= res['min_free_disk_gb']
        for item in list(queue):
            kind, name, args, cores, done = item
            if done.exists():
                queue.remove(item); continue
            if not disk_ok:
                break
            free = budget - used
            if kind == 'enum':
                if free < 2 or left < 1500: continue
                avail = left - 900
                args = args + ['--time-limit', str(int(min(600, avail / 4))), '--expansion-wall',
                               str(int(min(600, avail / 4))), '--enumeration-wall', str(int(min(900, avail / 3)))]
            elif kind == 'spectrum':
                if free < 2 or left < 1500 or any(q[0] == 'enum' for q in queue): continue
            elif kind == 'audit':
                f = args[2]
                if not (out / 'enum' / f'{f}_C{args[4]}.json.gz').exists():
                    continue
                if free < 2 or left < 600 or f in audit_families or 'spectrum_audit' in all_running.values(): continue
                cores = min(free, 6)
                args = args + ['--workers', str(cores)]
                audit_families.add(f)
            queue.remove(item)
            launch(kind, name, args, cores)
            used += cores
            all_running[name] = kind
        spectrum_done = all((out / 'spectrum' / f'{f}_s0of1.json.gz').exists() for f in fams)
        if spectrum_done and not (out / 'participation_spectrum_numerical.json').exists() and \
                not any(k in ('audit', 'spectrum_audit') for k in all_running.values()) and \
                budget - used >= 2 and left > 600 and not any(e.get('name') == 'spectrum_audit' for e in events):
            w = min(budget - used, 6)
            launch('spectrum_audit', 'spectrum_audit', ['spectrum-audit', '--workers', str(w)], w)
        save(state_path, {'utc': utc(), 'scheduler': 'v3', 'pid': os.getpid(), 'used_cores': used,
                          'running': {**{k: {'pid': r['proc'].pid, 'cores': r['cores'], 'kind': r['kind']} for k, r in running.items()},
                                      **adopted},
                          'external': ext, 'queue': [q[1] for q in queue], 'events': events[-200:]})
        if not running and not adopted and not ext and not queue:
            break
        time.sleep(10)
    save(state_path, {'utc': utc(), 'scheduler': 'v3', 'finished': True, 'queue': [q[1] for q in queue], 'events': events[-200:]})


# --------------------------------------------------------------------- main
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='cmd', required=True)
    e = sub.add_parser('enumerate')
    e.add_argument('--family', required=True); e.add_argument('--ceiling', type=int, required=True)
    e.add_argument('--time-limit', type=float, default=None); e.add_argument('--expansion-wall', type=float, default=None)
    e.add_argument('--enumeration-wall', type=float, default=None)
    a = sub.add_parser('audit')
    a.add_argument('--family', required=True); a.add_argument('--ceiling', type=int, required=True)
    a.add_argument('--workers', type=int, default=4)
    s = sub.add_parser('spectrum')
    s.add_argument('--family', required=True); s.add_argument('--shard', type=int, default=0)
    s.add_argument('--shards', type=int, default=1)
    sa = sub.add_parser('spectrum-audit'); sa.add_argument('--workers', type=int, default=4)
    zz = sub.add_parser('z3enum')
    zz.add_argument('--family', required=True); zz.add_argument('--ceiling', type=int, required=True)
    zz.add_argument('--wall', type=float, default=None); zz.add_argument('--union-wall', type=float, default=None)
    zu = sub.add_parser('z3union')
    zu.add_argument('--family', required=True); zu.add_argument('--ceiling', type=int, required=True)
    zu.add_argument('--wall', type=float, default=1800)
    zs = sub.add_parser('z3size')
    zs.add_argument('--family', required=True); zs.add_argument('--size', type=int, required=True)
    zs.add_argument('--wall', type=float, default=None)
    zc = sub.add_parser('z3cube')
    zc.add_argument('--family', required=True); zc.add_argument('--size', type=int, required=True)
    zc.add_argument('--splits', required=True); zc.add_argument('--cube', type=int, required=True)
    zc.add_argument('--seed', required=True); zc.add_argument('--wall', type=float, required=True)
    sp = sub.add_parser('split')
    sp.add_argument('--family', required=True); sp.add_argument('--size', type=int, required=True)
    sp.add_argument('--n-splits', type=int, default=2)
    rs = sub.add_parser('resplit')
    rs.add_argument('--family', required=True); rs.add_argument('--size', type=int, required=True)
    rs.add_argument('--cube', type=int, required=True)
    rt = sub.add_parser('resplit-tag')
    rt.add_argument('--family', required=True); rt.add_argument('--size', type=int, required=True)
    rt.add_argument('--cube', type=int, required=True); rt.add_argument('--of', type=int, required=True)
    q = sub.add_parser('qualify')
    q.add_argument('--family', required=True); q.add_argument('--size', type=int, required=True)
    q.add_argument('--solver-sec', type=float, default=1500); q.add_argument('--checker-sec', type=float, default=1500)
    sub.add_parser('schedule3')
    sub.add_parser('summarize')
    sub.add_parser('schedule')
    args = parser.parse_args()
    cfg = plan()
    out = out_dir(cfg)
    out.mkdir(parents=True, exist_ok=True)
    if free_disk_gb() < cfg['resources']['min_free_disk_gb']:
        raise SystemExit('Free disk below the declared minimum; refusing to launch')
    if args.cmd == 'enumerate':
        limit = cfg['gurobi']['TimeLimit'] if args.time_limit is None else args.time_limit
        wall = cfg['expansion']['wall_cap_sec'] if args.expansion_wall is None else args.expansion_wall
        enum_wall = cfg['enumeration']['wall_cap_sec'] if args.enumeration_wall is None else args.enumeration_wall
        run_enumerate(cfg, args.family, args.ceiling, limit, wall, enum_wall)
    elif args.cmd == 'audit':
        run_audit(cfg, args.family, args.ceiling, min(args.workers, cfg['resources']['cpu_budget_cores']))
    elif args.cmd == 'spectrum':
        run_spectrum(cfg, args.family, args.shard, args.shards, deadline_ts(cfg) - 300)
    elif args.cmd == 'spectrum-audit':
        run_spectrum_audit(cfg, min(args.workers, cfg['resources']['cpu_budget_cores']))
    elif args.cmd == 'z3enum':
        z = cfg['z3_enumeration']
        run_z3enum(cfg, args.family, args.ceiling, z['wall_cap_sec'] if args.wall is None else args.wall,
                   z['union_wall_cap_sec'] if args.union_wall is None else args.union_wall)
    elif args.cmd == 'z3union':
        run_z3union(cfg, args.family, args.ceiling, args.wall)
    elif args.cmd == 'z3size':
        run_z3size(cfg, args.family, args.size,
                   cfg['z3_enumeration']['wall_cap_sec'] if args.wall is None else args.wall)
    elif args.cmd == 'z3cube':
        run_z3cube(cfg, args.family, args.size, args.splits.split(','), args.cube, REPO / args.seed, args.wall)
    elif args.cmd == 'split':
        run_split(cfg, args.family, args.size, args.n_splits)
    elif args.cmd == 'resplit':
        run_resplit(cfg, args.family, args.size, args.cube)
    elif args.cmd == 'resplit-tag':
        run_resplit_tag(cfg, args.family, args.size, args.cube, args.of)
    elif args.cmd == 'qualify':
        run_qualify(cfg, args.family, args.size, args.solver_sec, args.checker_sec)
    elif args.cmd == 'schedule3':
        run_schedule3(cfg)
    elif args.cmd == 'summarize':
        run_summarize(cfg)
    elif args.cmd == 'schedule':
        run_schedule2(cfg)


if __name__ == '__main__':
    main()

