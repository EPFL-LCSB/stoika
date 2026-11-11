#!/usr/bin/env python
"""Exact rational MIP (SCIP exact mode) + VIPR replay of frozen CENSUS SMT queries.

Pilot, 2026-10-08.  The question is whether an exact rational MIP solver with
VIPR certificates (Cook et al. 2013; Cheung, Gleixner & Steffy 2017; Eifler &
Gleixner 2023) can replace the double-UNSAT (Z3 + cvc5) + Ethos route that the
paper uses for exact negatives.  Every input is an archived, frozen SMT query
record; nothing under an existing results/census/<phase>/ directory is written.

Encoding.  The frozen ``spec`` (the object both SMT solvers compiled) is
translated assertion by assertion with a strict grammar; an unrecognised
assertion stops the run.  Linear rows and bounds keep their exact rationals.
The SMT activity predicate

    a_j <=> (v_j >= eps  or  v_j <= -eps),     a_j  or  v_j = 0

becomes, for finite lb_j <= v_j <= ub_j, the linear two-way activity

    a_j = f_j + b_j,  f_j, b_j, a_j in {0,1},
    v_j >= eps f_j + lb_j b_j,      v_j <= ub_j f_j - eps b_j.

The projections of the two feasible sets onto (v, a) coincide (see README).
Cardinality: arm ``sum`` replaces the spec's equivalent prefix unary Boolean
counter with the single row sum(a_j) <= C over the spec's declared counted
activity bits; arm ``literal`` linearises the counter's helper definitions
literally (no row of the spec is dropped).  In both arms the spec is first
re-derived from the frozen data with the archived ``prepare`` and must
reproduce the archived query sha256 byte for byte.

Exact SCIP reads an MPS file whose every number is written as an exact
fraction ``n/d`` (SCIP's exact MPS reader parses ``n/d`` into GMP rationals;
it scales decimal exponents through a double, so exponents are never used).
With presolving disabled the VIPR certificate states the original problem; its
VAR/INT/CON sections are parsed back and compared, rational for rational, with
the intended MILP before a viprchk verdict is accepted.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'scripts/census'))

from census_ledger import CensusLedger  # noqa: E402

PHASE = 'census_scip_exact_pilot_20261008'
OUT = REPO / 'results/census/scip_exact_pilot'
TOOLS = OUT / 'tools'
SCIP_BIN = TOOLS / 'build/scip/bin/scip'
VIPRCHK = TOOLS / 'build/vipr/viprchk'
VIPRCOMP = TOOLS / 'build/vipr/viprcomp'
SCIP_LIMIT_SEC = 600
VIPR_LIMIT_SEC = 600
CALL_CAP = 400
WALL_CAP_SEC = 4.5 * 3600
HELPER = '__census_counter_'

PP = 'results/census/maintenance_application'
PR = 'results/census/maintenance_refinement'
EB = 'results/census/exact_biology_reduced'
EX = 'results/census/exact_proof_extension'

# role: refutation = archived double-UNSAT + Ethos (qualified); positive = archived SAT;
# unqualified = archived z3 UNSAT whose cvc5 run timed out (never qualified).
QUERIES = [
    # P. putida maintenance: residual refutations that closed the unions
    dict(key='maintenance_fba_C10_unseen_1', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='closed union maintenance_fba_C10', prepare='boolean_cardinality'),
    dict(key='maintenance_fba_C11_unseen_4', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='closed union maintenance_fba_C11', prepare='boolean_cardinality'),
    dict(key='maintenance_fba_C16_unseen_13', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='closed union maintenance_fba_C16', prepare='boolean_cardinality'),
    # minimum lower-bound refutations
    dict(key='maintenance_fba_minimum_C9', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='maintenance minimum >= 10', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_focused_minimum_C21', organism='P. putida KT2440 (iJN1462)', phase=PR,
         role='refutation', claim='pyruvate-export minimum >= 22', prepare='boolean_cardinality'),
    # E. coli GLCDpp-unavailable
    dict(key='glcd_unavailable_min_C13_2', organism='E. coli (GLCDpp unavailable)', phase=EB, role='refutation',
         claim='GLCDpp-unavailable minimum lower bound', prepare='rational_smt_reduced', proof_phase=EX),
    dict(key='glcd_unavailable_C15_unseen_1', organism='E. coli (GLCDpp unavailable)', phase=EB, role='refutation',
         claim='GLCDpp-unavailable C15 residual refutation', prepare='rational_smt_reduced', proof_phase=EX),
    # positive controls (archived SAT)
    dict(key='maintenance_fba_C10_unseen_0', organism='P. putida KT2440 (iJN1462)', phase=PP, role='positive',
         claim='C10 discovery query (SAT)', prepare='boolean_cardinality'),
    dict(key='maintenance_fba_C16_unseen_0', organism='P. putida KT2440 (iJN1462)', phase=PP, role='positive',
         claim='C16 discovery query (SAT)', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_focused_minimum_C22', organism='P. putida KT2440 (iJN1462)', phase=PR,
         role='positive', claim='pyruvate-export minimum = 22 attained (SAT)', prepare='boolean_cardinality'),
    dict(key='glcd_unavailable_C15_unseen_0', organism='E. coli (GLCDpp unavailable)', phase=EB, role='positive',
         claim='GLCDpp-unavailable C15 discovery query (SAT)', prepare='rational_smt_reduced'),
    # scale-out: further qualified P. putida refutations
    dict(key='maintenance_fba_minimum_C4', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='maintenance minimum lower-bound basis', prepare='boolean_cardinality'),
    dict(key='maintenance_fba_minimum_C7', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='maintenance minimum lower-bound basis', prepare='boolean_cardinality'),
    dict(key='maintenance_fba_minimum_C8', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='maintenance minimum lower-bound basis', prepare='boolean_cardinality'),
    dict(key='maintenance_fba_C16_EDD_present', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='EDD cannot participate at C16', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_minimum_C15', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='pyruvate-export minimum lower-bound basis', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_focused_minimum_C19', organism='P. putida KT2440 (iJN1462)', phase=PR,
         role='refutation', claim='pyruvate-export minimum lower-bound basis', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_C16_unseen_0', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='empty union pyruvate_export_fba_C16', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_C16_EDD_absent', organism='P. putida KT2440 (iJN1462)', phase=PP, role='refutation',
         claim='no C16 pyruvate export without EDD', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_C22_EDD_absent', organism='P. putida KT2440 (iJN1462)', phase=PR, role='refutation',
         claim='no C22 pyruvate export without EDD', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_C23_EDD_absent', organism='P. putida KT2440 (iJN1462)', phase=PR, role='refutation',
         claim='no C23 pyruvate export without EDD', prepare='boolean_cardinality'),
    # archived z3-UNSAT whose cvc5 run hit the deadline: never qualified by the SMT route
    dict(key='pyruvate_export_fba_minimum_C19', organism='P. putida KT2440 (iJN1462)', phase=PP, role='unqualified',
         claim='z3 UNSAT, cvc5 process timeout (not qualified)', prepare='boolean_cardinality'),
    dict(key='pyruvate_export_fba_C24_unseen_12', organism='P. putida KT2440 (iJN1462)', phase=PP, role='unqualified',
         claim='z3 UNSAT, cvc5 process timeout (not qualified)', prepare='boolean_cardinality'),
]
BY_KEY = {q['key']: q for q in QUERIES}
ARMS = {
    # name: (cardinality encoding, presolving, certificate, cutting planes, conflict analysis)
    # Development finding (dev test, 2026-10-08 00:37): with SCIP 10.0.2 and scipopt/vipr master,
    # certificates containing safe Gomory cuts or conflict-analysis aggregation rows are rejected
    # by viprcomp/viprchk ("does not dominate original one"); with both disabled they verify.
    'sum_certified': ('sum', False, True, False, False),
    'literal_certified': ('literal', False, True, False, False),
    'sum_certified_scipcuts': ('sum', False, True, True, True),
    'sum_default': ('sum', True, False, True, True),
}

SCRIPT_SOURCES = ['run_scip_exact_pilot.py', 'census_ledger.py', 'census_boolean_cardinality.py',
                  'census_mixed_exact.py', 'census_rational_smt_reduced.py', 'census_rational_smt.py',
                  'census_maintenance_application.py', 'census_process_queries.py']


# ---------------------------------------------------------------- utilities
def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def load(path):
    path = Path(path)
    if path.name.endswith('.gz'):
        with gzip.open(path, 'rt') as stream:
            return json.load(stream)
    return json.loads(path.read_text())


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True, default=str) + '\n')
    tmp.replace(path)


def rel(path):
    path = Path(path)
    return str(path.relative_to(REPO)) if path.is_relative_to(REPO) else str(path)


def frac(term):
    if term[0] != 'num':
        raise ValueError('number expected: %r' % (term,))
    return Fraction(term[1], term[2])


def fstr(value):
    value = Fraction(value)
    return str(value.numerator) if value.denominator == 1 else '%d/%d' % (value.numerator, value.denominator)


# ------------------------------------------------------- archived inputs
def record_path(entry):
    if entry['phase'] == EB:
        return REPO / EB / 'raw' / (entry['key'] + '.json.gz')
    return REPO / entry['phase'] / 'queries' / (entry['key'] + '.json.gz')


def family_path(entry, record):
    if entry['phase'] == EB:
        return REPO / EB / 'frozen' / (record['context'] + '.json.gz')
    return REPO / record['family_file']


def load_inputs(entry):
    record = load(record_path(entry))
    family = load(family_path(entry, record))
    data = record['data'] if 'data' in record else family['data']
    return record, family, data


def archived_smt(entry, record):
    """Archived SMT times, statuses and proof sizes for the comparison table."""
    first, second = record.get('first') or {}, record.get('second') or {}
    proof = record.get('proof_check') or {}
    out = {'z3_status': first.get('status'), 'z3_native_sec': first.get('native_sec'),
           'cvc5_status': second.get('status'), 'cvc5_native_sec': second.get('native_sec'),
           'ethos_status': proof.get('status'), 'ethos_wall_sec': proof.get('wall_sec'),
           'qualified_negative': record.get('qualified_negative'), 'query_sha256': first.get('query_sha256'),
           'proof_source': entry['phase']}
    folder = REPO / entry['phase']
    pf = second.get('proof_file')
    if pf and (folder / pf).exists():
        out['proof_bytes'] = (folder / pf).stat().st_size
        raw = folder / pf.replace('.proof.cpc', '.raw.cpc')
        out['raw_proof_bytes'] = raw.stat().st_size if raw.exists() else None
    if entry.get('proof_phase'):
        extension = load(REPO / entry['proof_phase'] / (entry['key'] + '.json'))
        out.update(ethos_status=extension['proof_check']['status'], ethos_wall_sec=extension['proof_check']['wall_sec'],
                   qualified_negative=extension['qualified_negative'], proof_source=entry['proof_phase'])
        table = (REPO / 'results/census/exact_summary/queries.tsv').read_text().splitlines()
        head = table[0].split('\t')
        for line in table[1:]:
            row = dict(zip(head, line.split('\t')))
            if row['phase'] == 'exact_biology_reduced_20261004b' and row['key'] == entry['key']:
                out['proof_bytes'] = int(row['proof_bytes'])
    return out


def rederive(entry, record, data):
    """Re-run the archived prepare on the frozen data; the sha256 must match the archived spec."""
    spec = record['spec']
    q = spec['query']
    t0 = time.perf_counter()
    if entry['prepare'] == 'boolean_cardinality':
        from census_boolean_cardinality import prepare
    else:
        from census_rational_smt_reduced import prepare
    again = prepare(data, q['counted'], Fraction(q['epsilon']), ceiling=q['ceiling'], unseen=q['unseen'],
                    fixed_support=q['fixed_support'])
    return {'matches_archived_spec': again['sha256'] == spec['sha256'] == (record.get('first') or {}).get('query_sha256'),
            'archived_spec_sha256': spec['sha256'], 'rederived_sha256': again['sha256'],
            'prepare': entry['prepare'], 'sec': time.perf_counter() - t0}


# --------------------------------------------------------- spec -> MILP
class Unsupported(ValueError):
    pass


class Milp:
    def __init__(self):
        self.vars = {}       # name -> dict(type, lb, ub)
        self.rows = []       # dict(name, coefs{var: Fraction}, sense, rhs)
        self.origin = {}     # milp var -> spec identity

    def var(self, name, vtype, lb, ub, origin):
        if name in self.vars:
            raise RuntimeError('duplicate variable ' + name)
        self.vars[name] = {'type': vtype, 'lb': lb, 'ub': ub}
        self.origin[name] = origin
        return name

    def row(self, name, coefs, sense, rhs):
        coefs = {k: Fraction(v) for k, v in coefs.items() if v}
        self.rows.append({'name': name, 'coefs': coefs, 'sense': sense, 'rhs': Fraction(rhs)})


def compile_spec(spec, *, cardinality):
    """Translate the frozen spec into an exact rational MILP (strict grammar)."""
    m = Milp()
    real = {j: 'x%d' % i for i, j in enumerate(spec['real_names'])}
    boolean = {j: 'a%d' % i for i, j in enumerate(spec['active_names'])}
    helpers = {j for j in spec['active_names'] if j.startswith(HELPER)}
    lb = {j: None for j in real}
    ub = {j: None for j in real}
    act_def, act_zero = {}, set()
    pending_rows = []
    counter_defs, counter_final = [], []
    aux = [0]
    stats = Counter()

    def lin(term):
        op = term[0]
        if op == 'num':
            return {}, frac(term)
        if op == 'var':
            return {real[term[1]]: Fraction(1)}, Fraction(0)
        if op == 'mul':
            if len(term) != 3:
                raise Unsupported('mul arity')
            if term[1][0] == 'num':
                c, (e, k) = frac(term[1]), lin(term[2])
            elif term[2][0] == 'num':
                c, (e, k) = frac(term[2]), lin(term[1])
            else:
                raise Unsupported('nonlinear product')
            return {v: c * w for v, w in e.items()}, c * k
        if op == 'add':
            e, k = {}, Fraction(0)
            for t in term[1:]:
                e2, k2 = lin(t)
                k += k2
                for v, w in e2.items():
                    e[v] = e.get(v, 0) + w
            return e, k
        if op == 'ite':
            (be, bk), p, q = blit(term[1]), frac(term[2]), frac(term[3])
            return {v: (p - q) * w for v, w in be.items()}, q + (p - q) * bk
        raise Unsupported('arithmetic op ' + op)

    def is_arith(term):
        return term[0] in {'num', 'var', 'mul', 'add', 'ite'}

    def new_aux(origin):
        aux[0] += 1
        return m.var('y%d' % aux[0], 'B', Fraction(0), Fraction(1), origin)

    def blit(term):
        """Affine expression (dict, const) over binaries equal to the truth value of a pure Boolean term."""
        op = term[0]
        if op == 'truth':
            return {}, Fraction(int(bool(term[1])))
        if op == 'boolvar':
            return {boolean[term[1]]: Fraction(1)}, Fraction(0)
        if op == 'not':
            e, k = blit(term[1])
            return {v: -w for v, w in e.items()}, 1 - k
        if op == 'or':
            parts = [blit(t) for t in term[1:]]
            if not parts:
                return {}, Fraction(0)
            if len(parts) == 1:
                return parts[0]
            y = new_aux('or-node')
            total = {y: Fraction(-1)}
            const = Fraction(0)
            for i, (e, k) in enumerate(parts):
                # y >= l_i
                pending_rows.append(('or_ge', {y: 1, **{v: -w for v, w in e.items()}}, 'G', k))
                for v, w in e.items():
                    total[v] = total.get(v, 0) + w
                const += k
            # y <= sum l_i   <=>  sum l_i - y >= 0
            pending_rows.append(('or_le', total, 'G', -const))
            stats['aux_or'] += 1
            return {y: Fraction(1)}, Fraction(0)
        if op == 'iff':
            (e1, k1), (e2, k2) = blit(term[1]), blit(term[2])
            if not e2:
                return (e1, k1) if k2 == 1 else ({v: -w for v, w in e1.items()}, 1 - k1)
            if not e1:
                return (e2, k2) if k1 == 1 else ({v: -w for v, w in e2.items()}, 1 - k2)
            y = new_aux('iff-node')
            def comb(a, b, ca, cb, c0):
                out = {y: Fraction(1)}
                for v, w in a.items():
                    out[v] = out.get(v, 0) - ca * w
                for v, w in b.items():
                    out[v] = out.get(v, 0) - cb * w
                return out
            # y >= 1 - l1 - l2 ; y >= l1 + l2 - 1 ; y <= 1 - l1 + l2 ; y <= 1 + l1 - l2
            pending_rows.append(('iff1', comb(e1, e2, -1, -1, 0), 'G', 1 - k1 - k2))
            pending_rows.append(('iff2', comb(e1, e2, 1, 1, 0), 'G', k1 + k2 - 1))
            pending_rows.append(('iff3', comb(e1, e2, -1, 1, 0), 'L', 1 - k1 + k2))
            pending_rows.append(('iff4', comb(e1, e2, 1, -1, 0), 'L', 1 + k1 - k2))
            stats['aux_iff'] += 1
            return {y: Fraction(1)}, Fraction(0)
        raise Unsupported('Boolean op ' + op)

    def is_bool(term):
        op = term[0]
        if op in {'truth', 'boolvar'}:
            return True
        if op in {'not', 'or', 'iff'}:
            return all(is_bool(t) for t in term[1:])
        return False

    def assert_true(term, tag):
        if term[0] == 'or':
            parts = [blit(t) for t in term[1:]]
            e, k = {}, Fraction(0)
            for e2, k2 in parts:
                k += k2
                for v, w in e2.items():
                    e[v] = e.get(v, 0) + w
            pending_rows.append((tag + '_clause', e, 'G', 1 - k))
        else:
            e, k = blit(term)
            pending_rows.append((tag, e, 'E', 1 - k))

    eps_seen = set()
    for t in spec['assertions']:
        op = t[0]
        # activity definition a_j <=> (v_j >= e or v_j <= -e)
        if (op == 'iff' and t[1][0] == 'boolvar' and t[2][0] == 'or' and len(t[2]) == 3
                and t[2][1][0] == 'ge' and t[2][2][0] == 'le' and t[2][1][1] == ['var', t[1][1]]
                and t[2][2][1] == ['var', t[1][1]] and t[2][1][2][0] == 'num' and t[2][2][2][0] == 'num'):
            e = frac(t[2][1][2])
            if frac(t[2][2][2]) != -e or e <= 0 or t[1][1] in act_def:
                raise Unsupported('activity floor pattern')
            act_def[t[1][1]] = e
            eps_seen.add(e)
            stats['activity_definitions'] += 1
            continue
        # a_j or v_j = 0
        if (op == 'or' and len(t) == 3 and t[1][0] == 'boolvar' and t[2][0] == 'eq'
                and t[2][1] == ['var', t[1][1]] and t[2][2] == ['num', 0, 1]):
            if t[1][1] in act_zero:
                raise Unsupported('duplicate zero clause')
            act_zero.add(t[1][1])
            stats['activity_zero_clauses'] += 1
            continue
        # counter helper definitions and the final cardinality literal
        if op == 'iff' and t[1][0] == 'boolvar' and t[1][1] in helpers and is_bool(t[2]):
            counter_defs.append(t)
            continue
        if op == 'not' and t[1][0] == 'boolvar' and t[1][1] in helpers:
            counter_final.append(t)
            continue
        if op in {'eq', 'ge', 'le'} and is_arith(t[1]) and is_arith(t[2]):
            e1, k1 = lin(t[1])
            e2, k2 = lin(t[2])
            e = dict(e1)
            for v, w in e2.items():
                e[v] = e.get(v, 0) - w
            e = {v: w for v, w in e.items() if w}
            rhs = k2 - k1
            sense = {'eq': 'E', 'ge': 'G', 'le': 'L'}[op]
            if len(e) == 1 and op != 'eq':
                (v, w), = e.items()
                j = next((jj for jj, vv in real.items() if vv == v), None)
                if j is not None and w == 1:
                    if sense == 'G':
                        lb[j] = rhs if lb[j] is None else max(lb[j], rhs)
                    else:
                        ub[j] = rhs if ub[j] is None else min(ub[j], rhs)
                    stats['bounds'] += 1
                    continue
            if not e:
                ok = {'E': rhs == 0, 'G': 0 >= rhs, 'L': 0 <= rhs}[sense]
                if not ok:
                    raise Unsupported('ground false row survived folding')
                continue
            pending_rows.append(('lin', e, sense, rhs))
            stats['linear_rows' if not any(x.startswith('a') for x in e) else 'cardinality_rows'] += 1
            continue
        if is_bool(t):
            assert_true(t, 'bool')
            stats['boolean_clauses'] += 1
            continue
        raise Unsupported('unrecognised assertion head %s: %s' % (op, json.dumps(t)[:200]))

    if set(act_def) != act_zero:
        raise Unsupported('activity definition and zero clause sets differ')
    if len(eps_seen) > 1 or (eps_seen and eps_seen != {Fraction(spec['query']['epsilon'])}):
        raise Unsupported('activity floor differs from declared epsilon')

    # variables
    for j, name in real.items():
        m.var(name, 'C', lb[j], ub[j], {'kind': 'flux', 'spec_name': j})
    for j, name in boolean.items():
        m.var(name, 'B', Fraction(0), Fraction(1),
              {'kind': 'counter_helper' if j in helpers else 'activity', 'spec_name': j})
    # activity rows
    for j in sorted(act_def, key=lambda s: real[s]):
        e = act_def[j]
        if lb[j] is None or ub[j] is None:
            raise Unsupported('activity on a flux without finite bounds: ' + j)
        i = real[j][1:]
        f = m.var('f' + i, 'B', Fraction(0), Fraction(1), {'kind': 'forward_direction', 'spec_name': j})
        b = m.var('b' + i, 'B', Fraction(0), Fraction(1), {'kind': 'backward_direction', 'spec_name': j})
        a, x = boolean[j], real[j]
        m.row('act_sum' + i, {a: 1, f: -1, b: -1}, 'E', 0)
        m.row('act_lo' + i, {x: 1, f: -e, b: -lb[j]}, 'G', 0)
        m.row('act_hi' + i, {x: 1, f: -ub[j], b: e}, 'L', 0)
    # cardinality
    enc = spec.get('cardinality_encoding')
    if counter_defs or counter_final:
        if not enc or enc.get('kind') != 'equivalent prefix unary Boolean counter':
            raise Unsupported('counter without declared encoding')
        if cardinality == 'sum':
            bits = enc['counted_activity_bits']
            if len(counter_final) != 1 or any(j.startswith(HELPER) for j in bits):
                raise Unsupported('counter shape')
            m.row('cardinality', {boolean[j]: 1 for j in bits}, 'L', spec['query']['ceiling'])
            stats['counter_replaced_by_sum_row'] = len(counter_defs)
        else:
            for t in counter_defs:
                e, k = blit(t[2])
                h = boolean[t[1][1]]
                e = {v: -w for v, w in e.items()}
                e[h] = e.get(h, 0) + 1
                pending_rows.append(('counter_def', e, 'E', k))
            for t in counter_final:
                pending_rows.append(('counter_final', {boolean[t[1][1]]: 1}, 'E', 0))
            stats['counter_literal_definitions'] = len(counter_defs)
    else:
        # helper-free helpers would be unused binaries; remove nothing, they are just free bits
        pass
    for i, (tag, e, sense, rhs) in enumerate(pending_rows):
        m.row('%s%d' % (tag, i), e, sense, rhs)
    if cardinality == 'sum':
        # helper binaries are unconstrained in the sum arm; drop them so the MILP has no free bits
        for j in helpers:
            name = boolean[j]
            if any(name in r['coefs'] for r in m.rows):
                raise RuntimeError('helper used in sum arm')
            del m.vars[name]
            del m.origin[name]
    stats['variables'] = len(m.vars)
    stats['binaries'] = sum(v['type'] == 'B' for v in m.vars.values())
    stats['rows'] = len(m.rows)
    return m, real, boolean, dict(stats)


def write_mps(m, path, name):
    lines = ['NAME %s' % name, 'ROWS', ' N obj']
    for r in m.rows:
        lines.append(' %s %s' % (r['sense'], r['name']))
    lines.append('COLUMNS')
    cols = {v: [] for v in m.vars}
    for r in m.rows:
        for v, w in r['coefs'].items():
            cols[v].append((r['name'], w))
    order = [v for v in m.vars if m.vars[v]['type'] == 'C'] + [v for v in m.vars if m.vars[v]['type'] == 'B']
    marker = False
    for v in order:
        if m.vars[v]['type'] == 'B' and not marker:
            lines.append(" MARKER 'MARKER' 'INTORG'")
            marker = True
        lines.append(' %s obj 0' % v)
        for rn, w in cols[v]:
            lines.append(' %s %s %s' % (v, rn, fstr(w)))
    if marker:
        lines.append(" MARKER 'MARKER' 'INTEND'")
    lines.append('RHS')
    for r in m.rows:
        if r['rhs']:
            lines.append(' rhs %s %s' % (r['name'], fstr(r['rhs'])))
    lines.append('BOUNDS')
    for v in order:
        d = m.vars[v]
        if d['type'] == 'B':
            lines.append(' BV bnd %s' % v)
            continue
        if d['lb'] is None and d['ub'] is None:
            lines.append(' FR bnd %s' % v)
            continue
        if d['lb'] is not None and d['ub'] is not None and d['lb'] == d['ub']:
            lines.append(' FX bnd %s %s' % (v, fstr(d['lb'])))
            continue
        lines.append(' MI bnd %s' % v if d['lb'] is None else ' LO bnd %s %s' % (v, fstr(d['lb'])))
        lines.append(' PL bnd %s' % v if d['ub'] is None else ' UP bnd %s %s' % (v, fstr(d['ub'])))
    lines.append('ENDATA')
    Path(path).write_text('\n'.join(lines) + '\n')


# --------------------------------------------------------- VIPR parsing
def parse_vipr_problem(path):
    """Parse VAR/INT/OBJ/CON of a VIPR certificate (streams; stops at RTP)."""
    tokens = []
    with open(path) as stream:
        for line in stream:
            if line.startswith('RTP'):
                tokens.append('RTP')
                break
            tokens.extend(line.split())
    it = iter(tokens)
    nxt = lambda: next(it)  # noqa: E731
    assert nxt() == 'VER'
    version = nxt()
    assert nxt() == 'VAR'
    names = [nxt() for _ in range(int(nxt()))]
    assert nxt() == 'INT'
    ints = [int(nxt()) for _ in range(int(nxt()))]
    assert nxt() == 'OBJ'
    sense = nxt()
    obj = {int(nxt()): Fraction(nxt()) for _ in range(int(nxt()))}
    assert nxt() == 'CON'
    ncons, nbound = int(nxt()), int(nxt())
    cons = []
    for _ in range(ncons):
        cname, csense, rhs = nxt(), nxt(), Fraction(nxt())
        k = nxt()
        if k == 'OBJ':
            raise Unsupported('objective-referencing constraint in certificate')
        coefs = {}
        for _ in range(int(k)):
            idx, w = int(nxt()), Fraction(nxt())
            coefs[idx] = coefs.get(idx, 0) + w
        cons.append((cname, csense, rhs, coefs))
    return {'version': version, 'names': names, 'ints': ints, 'obj_sense': sense, 'obj': obj,
            'cons': cons, 'declared_bound_constraints': nbound}


def bind_certificate(m, path):
    """Compare the certificate's stated problem with the intended MILP, rational for rational."""
    p = parse_vipr_problem(path)
    names = [n[2:] if n.startswith('t_') else n for n in p['names']]
    if sorted(names) != sorted(m.vars):
        return {'bound': False, 'reason': 'variable set differs', 'cert_vars': len(names), 'milp_vars': len(m.vars)}
    ints = {names[i] for i in p['ints']}
    binaries = {v for v, d in m.vars.items() if d['type'] == 'B'}
    def key(sense, rhs, coefs):
        return (sense, rhs, tuple(sorted((v, w) for v, w in coefs.items() if w)))
    milp = Counter()
    for r in m.rows:
        milp[key(r['sense'], r['rhs'], r['coefs'])] += 1
    for v, d in m.vars.items():
        if d['lb'] is not None:
            milp[key('G', d['lb'], {v: 1})] += 1
        if d['ub'] is not None:
            milp[key('L', d['ub'], {v: 1})] += 1
    cert = Counter()
    for _, s, rhs, coefs in p['cons']:
        cert[key(s, rhs, {names[i]: w for i, w in coefs.items()})] += 1
    missing = milp - cert
    extra = cert - milp
    # a certificate over a SUBSET of our constraints (and integrality on a subset of our binaries)
    # refutes a relaxation of our MILP, hence our MILP; extra constraints would not be sound to accept.
    sound = not extra and ints <= binaries and all(w == 0 for w in p['obj'].values())
    return {'bound': bool(sound), 'exact_match': not missing and not extra and ints == binaries,
            'cert_constraints': sum(cert.values()), 'milp_constraints_incl_bounds': sum(milp.values()),
            'missing_from_certificate': sum(missing.values()), 'extra_in_certificate': sum(extra.values()),
            'cert_integer_vars': len(ints), 'milp_binaries': len(binaries), 'vipr_version': p['version'],
            'objective_nonzeros': sum(1 for w in p['obj'].values() if w)}


# --------------------------------------------------------- exact checks
def eval_spec(spec, values, booleans):
    """Evaluate every spec assertion exactly; helper booleans are computed from their definitions."""
    b = dict(booleans)
    fixed = {j: Fraction(v) for j, v in spec['fixed'].items()}
    x = {**{j: Fraction(v) for j, v in values.items()}, **fixed}

    def ev(t):
        op = t[0]
        if op == 'num':
            return Fraction(t[1], t[2])
        if op == 'var':
            return x[t[1]]
        if op == 'boolvar':
            return b[t[1]]
        if op == 'truth':
            return bool(t[1])
        a = [ev(s) for s in t[1:]]
        if op == 'add':
            return sum(a, Fraction(0))
        if op == 'mul':
            return a[0] * a[1]
        if op in {'eq', 'iff'}:
            return a[0] == a[1]
        if op == 'le':
            return a[0] <= a[1]
        if op == 'ge':
            return a[0] >= a[1]
        if op == 'or':
            return any(a)
        if op == 'not':
            return not a[0]
        if op == 'ite':
            return a[1] if a[0] else a[2]
        raise ValueError(op)
    for t in spec['assertions']:
        if t[0] == 'iff' and t[1][0] == 'boolvar' and t[1][1].startswith(HELPER):
            b[t[1][1]] = ev(t[2])
    failed = [i for i, t in enumerate(spec['assertions']) if ev(t) is not True]
    return {'valid': not failed, 'assertions_checked': len(spec['assertions']), 'failed_assertions': failed[:20],
            'tolerance': 0}


def check_positive(entry, record, family, spec, point_real, point_bool):
    out = {'spec_assertions': eval_spec(spec, point_real, point_bool)}
    q = spec['query']
    point = {**{j: str(v) for j, v in point_real.items()}, **spec['fixed']}
    try:
        if entry['phase'] == EB:
            from census_rational_smt_reduced import audit_point
            audits = {label: audit_point(family[label], {v['name']: point[v['name']] for v in family[label]['variables']},
                                         q['counted'], Fraction(q['epsilon']), ceiling=q['ceiling'], unseen=q['unseen'],
                                         fixed_support=q['fixed_support'])
                      for label in ['data', 'untightened_data', 'original_data']}
            out['family_audits'] = {k: {kk: vv for kk, vv in a.items() if kk != 'support'} for k, a in audits.items()}
            out['support'] = audits['data'].get('support')
            out['checked_point_valid'] = all(a['valid'] for a in audits.values())
        else:
            from census_maintenance_application import checked_point
            checked = checked_point(family, point, Fraction(q['epsilon']), ceiling=q['ceiling'], unseen=q['unseen'],
                                    fixed_support=q['fixed_support'])
            out['family_audits'] = {k: {kk: vv for kk, vv in a.items() if kk != 'support'}
                                    for k, a in checked['audits'].items()}
            out['support'] = checked['support']
            out['checked_point_valid'] = True
    except (ValueError, KeyError) as exc:
        out['checked_point_valid'] = False
        out['checked_point_error'] = '%s: %s' % (type(exc).__name__, exc)
    out['valid'] = bool(out['checked_point_valid'] and out['spec_assertions']['valid'])
    return out


# --------------------------------------------------------- native runs
def run_process(command, *, cwd, limit, log):
    t0 = time.perf_counter()
    with open(log, 'w') as stream:
        child = subprocess.Popen(command, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
        with open(OUT / 'logs' / 'child_pids.txt', 'a') as pids:
            pids.write('%s pid=%d cmd=%s\n' % (time.strftime('%H:%M:%S'), child.pid, Path(command[0]).name))
        killed = False
        try:
            child.wait(timeout=limit)
        except subprocess.TimeoutExpired:
            os.killpg(child.pid, signal.SIGKILL)
            child.wait()
            killed = True
    return {'returncode': child.returncode, 'killed_at_deadline': killed, 'wall_sec': time.perf_counter() - t0,
            'pid': child.pid}


def parse_scip_log(text):
    def grab(pattern, cast=str):
        found = re.search(pattern, text, re.M)
        return cast(found.group(1).strip()) if found else None
    return {'status': grab(r'^SCIP Status\s*:\s*problem is solved \[(.*)\]') or grab(r'^SCIP Status\s*:\s*(.*)$'),
            'solving_sec': grab(r'^Solving Time \(sec\)\s*:\s*(\S+)', float),
            'nodes': grab(r'^Solving Nodes\s*:\s*(\d+)', int),
            'exact_primal_bound': grab(r'^Exact Primal Bound\s*:\s*(\S+)'),
            'exact_dual_bound': grab(r'^Exact Dual Bound\s*:\s*(\S+)'),
            'presolving_sec': grab(r'^Presolving Time:\s*(\S+)', float),
            'certificate_mb_reported': grab(r'closing certificate file \(wrote approx\. (\S+) MB\)', float),
            'exact_mode_confirmed': 'solving problem in exact solving mode' in text,
            'original_problem': grab(r'^original problem has (.*)$')}


def parse_solution(path):
    values = {}
    status = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('solution status:'):
            status = line.split(':', 1)[1].strip()
            continue
        if line.startswith('objective value:') or not line.strip():
            continue
        parts = line.split()
        values[parts[0]] = Fraction(parts[1])
    return status, values


def solve_query(entry, arm, ledger):
    key = entry['key']
    cardinality, presolve, certify, cuts, conflict = ARMS[arm]
    folder = OUT / 'runs' / key / arm
    result_path = OUT / 'queries' / ('%s__%s.json' % (key, arm))
    if result_path.exists():
        return load(result_path)
    folder.mkdir(parents=True, exist_ok=True)
    record, family, data = load_inputs(entry)
    spec = record['spec']
    out = {'key': key, 'arm': arm, 'role': entry['role'], 'claim': entry['claim'], 'organism': entry['organism'],
           'query_record': rel(record_path(entry)), 'query_record_sha256': sha(record_path(entry)),
           'family_file': rel(family_path(entry, record)), 'archived': archived_smt(entry, record),
           'spec_sha256': spec['sha256'], 'query': {k: (v if not isinstance(v, list) else len(v))
                                                     for k, v in spec['query'].items()}}
    out['rederivation'] = rederive(entry, record, data)
    if not out['rederivation']['matches_archived_spec']:
        out['status'] = 'refused: spec does not re-derive from frozen data'
        save(result_path, out)
        return out
    t0 = time.perf_counter()
    try:
        m, real, boolean, stats = compile_spec(spec, cardinality=cardinality)
    except Unsupported as exc:
        out['status'] = 'refused: unsupported assertion'
        out['unsupported'] = str(exc)
        save(result_path, out)
        return out
    out['encoding'] = {'cardinality': cardinality, 'stats': stats, 'compile_sec': time.perf_counter() - t0,
                       'activity': 'linear two-way: a=f+b, v>=eps*f+lb*b, v<=ub*f-eps*b'}
    mps = folder / 'query.mps'
    write_mps(m, mps, key[:60])
    save(folder / 'name_map.json', m.origin)
    out['mps'] = {'file': rel(mps), 'sha256': sha(mps), 'bytes': mps.stat().st_size}
    settings = {'exact/enable': 'TRUE', 'limits/time': str(SCIP_LIMIT_SEC), 'randomization/randomseedshift': '0',
                'lp/threads': '1', 'parallel/maxnthreads': '1', 'display/freq': '1000'}
    if not presolve:
        settings['presolving/maxrounds'] = '0'
    if not cuts:
        settings['separating/maxrounds'] = '0'
        settings['separating/maxroundsroot'] = '0'
    if not conflict:
        settings['conflict/enable'] = 'FALSE'
    if certify:
        settings['certificate/filename'] = '"query.vipr"'
    setfile = folder / 'run.set'
    setfile.write_text(''.join('%s = %s\n' % kv for kv in settings.items()))
    command = [str(SCIP_BIN), '-s', 'run.set', '-c', 'read query.mps optimize write solution query.sol quit']
    for p in ['query.sol', 'query.vipr', 'query.vipr_ori']:
        if (folder / p).exists():
            (folder / p).unlink()
    with ledger.call(stage='scip_exact_' + arm, kind='milp',
                     detail={'key': key, 'arm': arm, 'spec_sha256': spec['sha256'], 'mps_sha256': out['mps']['sha256'],
                             'hard_process_deadline_sec': SCIP_LIMIT_SEC + 60}) as rec:
        proc = run_process(command, cwd=folder, limit=SCIP_LIMIT_SEC + 60, log=folder / 'scip.log')
        parsed = parse_scip_log((folder / 'scip.log').read_text())
        rec.done(status=str(parsed['status']), runtime_sec=parsed['solving_sec'] or proc['wall_sec'],
                 solver='SCIP exact 10.0.2', wall_sec=proc['wall_sec'], killed_at_deadline=proc['killed_at_deadline'])
    out['scip'] = {**parsed, **proc, 'settings': settings, 'log': rel(folder / 'scip.log')}
    status = parsed['status'] or ''
    if 'infeasible' in status:
        out['scip_outcome'] = 'infeasible'
    elif 'optimal' in status:
        out['scip_outcome'] = 'feasible'
    else:
        out['scip_outcome'] = 'unknown'
    # positive: exact point
    if out['scip_outcome'] == 'feasible':
        sol_status, values = parse_solution(folder / 'query.sol')
        inverse = {v: j for j, v in real.items()}
        point_real = {j: values.get(v, Fraction(0)) for v, j in inverse.items()}
        point_bool = {j: bool(values.get(v, 0)) for j, v in boolean.items() if not j.startswith(HELPER)}
        out['point_check'] = check_positive(entry, record, family, spec, point_real, point_bool)
        out['point'] = {j: fstr(v) for j, v in point_real.items() if v}
    # certificate
    vipr = folder / 'query.vipr'
    if certify and vipr.exists():
        cert = {'file': rel(vipr), 'bytes': vipr.stat().st_size, 'sha256': sha(vipr)}
        try:
            cert['binding'] = bind_certificate(m, vipr)
        except (AssertionError, StopIteration, ValueError) as exc:
            cert['binding'] = {'bound': False, 'reason': 'parse failure: %s' % exc}
        text_tail = vipr.read_bytes()
        cert['incomplete_derivations'] = b'lin incomplete' in text_tail or b'lin weak' in text_tail
        target = vipr
        if cert['incomplete_derivations']:
            with ledger.call(stage='viprcomp', kind='proof_completion', detail={'key': key, 'arm': arm}) as rec:
                comp = run_process([str(VIPRCOMP), '--verbosity=0', '--soplex=on', '--threads=1', 'query.vipr'], cwd=folder,
                                   limit=VIPR_LIMIT_SEC, log=folder / 'viprcomp.log')
                rec.done(status='rc=%s' % comp['returncode'], runtime_sec=comp['wall_sec'])
            comp_log = (folder / 'viprcomp.log').read_text(errors='replace')
            done = re.search(r'Completed (\d+) out of (\d+)', comp_log)
            comp.update(non_dominating_completions=comp_log.count('does not dominate'),
                        completed_derivations=int(done.group(1)) if done else None,
                        total_derivations=int(done.group(2)) if done else None,
                        log=rel(folder / 'viprcomp.log'))
            cert['viprcomp'] = comp
            completed = sorted(folder.glob('query*_complete*.vipr'))
            target = completed[0] if completed else None
            if target is not None:
                try:
                    cert['binding_completed_file'] = bind_certificate(m, target)
                except (AssertionError, StopIteration, ValueError) as exc:
                    cert['binding_completed_file'] = {'bound': False, 'reason': 'parse failure: %s' % exc}
                cert['completed_bytes'] = target.stat().st_size
        if target is not None:
            with ledger.call(stage='viprchk', kind='proof_check', detail={'key': key, 'arm': arm,
                                                                          'certificate_sha256': cert['sha256']}) as rec:
                chk = run_process([str(VIPRCHK), target.name], cwd=folder, limit=VIPR_LIMIT_SEC,
                                  log=folder / 'viprchk.log')
                log = (folder / 'viprchk.log').read_text()
                verdict = re.search(r'Successfully verified (.*)\.', log)
                failed = re.search(r'Failed to derive constraint (\S+)', log)
                chk['first_failed_derivation'] = failed.group(1) if failed else None
                cpu = re.search(r'Completed in (\S+) seconds', log)
                chk.update(verdict=verdict.group(1) if verdict else None, checker_cpu_sec=float(cpu.group(1)) if cpu else None,
                           log=rel(folder / 'viprchk.log'), checked_file=target.name)
                rec.done(status=chk['verdict'] or 'rejected rc=%s' % chk['returncode'], runtime_sec=chk['wall_sec'])
            cert['viprchk'] = chk
        expected = 'infeasibility' if out['scip_outcome'] == 'infeasible' else 'optimal value range [0, 0]'
        cert['verified'] = bool(cert.get('viprchk') and cert['viprchk']['returncode'] == 0 and
                                cert['viprchk']['verdict'] == expected and cert['binding'].get('bound') and
                                (not cert['incomplete_derivations'] or
                                 cert.get('binding_completed_file', {}).get('bound')))
        # keep the certificates as evidence, compressed (sha256 above is of the uncompressed file)
        for f in [vipr] + sorted(folder.glob('query*_complete*.vipr')):
            subprocess.run(['gzip', '-f', '-1', str(f)], check=True)
        cert['stored_gzip'] = True
        out['certificate'] = cert
    archived_unsat = out['archived']['z3_status'] == 'unsat'
    out['agreement'] = {
        'archived': 'unsat' if archived_unsat else out['archived']['z3_status'],
        'scip': out['scip_outcome'],
        'agree': (archived_unsat and out['scip_outcome'] == 'infeasible') or
                 (not archived_unsat and out['scip_outcome'] == 'feasible'),
    }
    if archived_unsat and out['scip_outcome'] == 'feasible' and out.get('point_check', {}).get('valid'):
        out['INCIDENT'] = True
        incident = OUT / 'INCIDENT.md'
        incident.write_text('# INCIDENT: exact SCIP feasible on an archived SMT-UNSAT query\n\n'
                            'key: %s\narm: %s\n\nThe exact point below passes the rational check.\n\n```json\n%s\n```\n'
                            % (key, arm, json.dumps(out['point'], indent=1)))
    out['status'] = 'done'
    save(result_path, out)
    return out


# --------------------------------------------------------- protocol
def tool_identity():
    out = {}
    for name, path in [('scip', SCIP_BIN), ('viprchk', VIPRCHK), ('viprcomp', VIPRCOMP)]:
        out[name] = {'path': rel(path), 'sha256': sha(path)}
    for src in ['scip', 'soplex', 'vipr_scipopt']:
        head = subprocess.run(['git', '-C', str(TOOLS / 'src' / src), 'rev-parse', 'HEAD'], capture_output=True, text=True)
        out[src + '_commit'] = head.stdout.strip()
    out['origins'] = {'scip': 'https://github.com/scipopt/scip tag v10.0.2',
                      'soplex': 'https://github.com/scipopt/soplex tag v8.0.2',
                      'vipr': 'https://github.com/scipopt/vipr (master; successor of ambros-gleixner/VIPR)',
                      'mpfr': 'https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.1.tar.xz',
                      'gmp_boost': 'system GMP 6.2.1, Boost 1.74 headers'}
    return out


def freeze(args):
    inputs = set()
    for entry in QUERIES:
        record = load(record_path(entry))
        inputs.add(record_path(entry))
        inputs.add(family_path(entry, record))
        if entry.get('proof_phase'):
            inputs.add(REPO / entry['proof_phase'] / (entry['key'] + '.json'))
    inputs.add(REPO / 'results/census/exact_summary/queries.tsv')
    inputs.add(REPO / 'results/census/maintenance_summary/summary.json')
    for c in ['C10', 'C11', 'C16']:
        inputs.add(REPO / PP / 'unions' / ('maintenance_fba_%s.json.gz' % c))
    protocol = {'phase_id': PHASE, 'created': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                'question': 'Can exact rational MIP (SCIP exact + VIPR) reproduce the frozen SMT refutations?',
                'queries': QUERIES, 'arms': {k: dict(zip(['cardinality', 'presolving', 'certificate', 'cuts', 'conflict'], v))
                                             for k, v in ARMS.items()},
                'limits': {'scip_sec': SCIP_LIMIT_SEC, 'vipr_sec': VIPR_LIMIT_SEC, 'threads': 1},
                'ledger': {'phase_id': PHASE, 'call_cap_per_process': CALL_CAP, 'wall_cap_sec': WALL_CAP_SEC},
                'input_sha256': {rel(p): sha(p) for p in sorted(inputs)},
                'script_sha256': {s: sha(REPO / 'scripts/census' / s) for s in SCRIPT_SOURCES},
                'tools': tool_identity()}
    path = OUT / 'protocol.json'
    if path.exists():
        old = load(path)
        if {k: old[k] for k in ['input_sha256', 'script_sha256', 'tools', 'queries', 'arms']} != \
                {k: protocol[k] for k in ['input_sha256', 'script_sha256', 'tools', 'queries', 'arms']}:
            raise RuntimeError('protocol changed; write a new protocol revision instead')
        return old
    save(path, protocol)
    return protocol


def verify_protocol():
    protocol = load(OUT / 'protocol.json')
    for p, h in protocol['input_sha256'].items():
        if sha(REPO / p) != h:
            raise RuntimeError('input changed: ' + p)
    for s, h in protocol['script_sha256'].items():
        if sha(REPO / 'scripts/census' / s) != h:
            raise RuntimeError('script changed: ' + s)
    return protocol


def run(args):
    verify_protocol()
    ledger = CensusLedger.open(OUT / 'ledgers' / ('%s.jsonl' % args.worker), phase_id=PHASE, call_cap=CALL_CAP,
                               wall_cap_sec=WALL_CAP_SEC)
    try:
        for key in args.keys:
            for arm in args.arms:
                ledger.check_wall()
                res = solve_query(BY_KEY[key], arm, ledger)
                cert = res.get('certificate') or {}
                print('%-45s %-18s archived=%-6s scip=%-10s %-8s cert=%s vipr=%s point=%s' % (
                    key, arm, res.get('agreement', {}).get('archived'), res.get('scip_outcome'),
                    '%.2fs' % res['scip']['solving_sec'] if res.get('scip', {}).get('solving_sec') is not None else '-',
                    cert.get('bytes'), (cert.get('viprchk') or {}).get('verdict'),
                    (res.get('point_check') or {}).get('valid')), flush=True)
                if res.get('INCIDENT'):
                    print('INCIDENT on', key, arm, flush=True)
                    return 2
    finally:
        ledger.close(note='worker %s' % args.worker)
    return 0


def summarize(args):
    rows = []
    for path in sorted((OUT / 'queries').glob('*.json')):
        r = load(path)
        a = r.get('archived', {})
        c = r.get('certificate') or {}
        sc = r.get('scip') or {}
        rows.append({
            'key': r['key'], 'arm': r['arm'], 'role': r['role'], 'organism': r['organism'], 'claim': r['claim'],
            'spec_rederived': (r.get('rederivation') or {}).get('matches_archived_spec'),
            'archived_z3': a.get('z3_status'), 'z3_sec': a.get('z3_native_sec'),
            'archived_cvc5': a.get('cvc5_status'), 'cvc5_sec': a.get('cvc5_native_sec'),
            'ethos': a.get('ethos_status'), 'ethos_sec': a.get('ethos_wall_sec'),
            'cpc_proof_bytes': a.get('proof_bytes'), 'qualified_negative': a.get('qualified_negative'),
            'milp_vars': (r.get('encoding') or {}).get('stats', {}).get('variables'),
            'milp_binaries': (r.get('encoding') or {}).get('stats', {}).get('binaries'),
            'milp_rows': (r.get('encoding') or {}).get('stats', {}).get('rows'),
            'scip_outcome': r.get('scip_outcome'), 'scip_status': sc.get('status'), 'scip_sec': sc.get('solving_sec'),
            'scip_wall_sec': sc.get('wall_sec'), 'scip_nodes': sc.get('nodes'),
            'scip_exact_mode': sc.get('exact_mode_confirmed'),
            'cert_bytes': c.get('bytes'), 'cert_binding_exact': (c.get('binding') or {}).get('exact_match'),
            'cert_incomplete': c.get('incomplete_derivations'),
            'viprcomp_sec': (c.get('viprcomp') or {}).get('wall_sec'),
            'viprcomp_non_dominating': (c.get('viprcomp') or {}).get('non_dominating_completions'),
            'completed_cert_bytes': c.get('completed_bytes'),
            'viprchk_verdict': (c.get('viprchk') or {}).get('verdict'),
            'viprchk_first_failure': (c.get('viprchk') or {}).get('first_failed_derivation'),
            'viprchk_sec': (c.get('viprchk') or {}).get('wall_sec'),
            'viprchk_killed': (c.get('viprchk') or {}).get('killed_at_deadline'),
            'certificate_verified': c.get('verified') if c else None,
            'point_valid': (r.get('point_check') or {}).get('valid'),
            'agree': (r.get('agreement') or {}).get('agree'), 'incident': bool(r.get('INCIDENT')),
            'status': r.get('status'), 'unsupported': r.get('unsupported')})
    by_arm = {}
    for row in rows:
        b = by_arm.setdefault(row['arm'], Counter())
        b['runs'] += 1
        b['agree'] += bool(row['agree'])
        b['disagree_decided'] += bool(row['scip_outcome'] in {'feasible', 'infeasible'} and not row['agree'])
        b['unknown'] += row['scip_outcome'] == 'unknown'
        b['certificate_verified'] += bool(row['certificate_verified'])
        b['positive_points_valid'] += bool(row['point_valid'])
    summary = {'phase_id': PHASE, 'generated': time.strftime('%Y-%m-%dT%H:%M:%S%z'), 'rows': rows,
               'by_arm': {k: dict(v) for k, v in by_arm.items()},
               'incidents': [r['key'] + '/' + r['arm'] for r in rows if r['incident']],
               'ledgers': [str(p.relative_to(OUT)) for p in sorted((OUT / 'ledgers').glob('*.jsonl'))]}
    save(OUT / 'summary.json', summary)
    cols = list(rows[0]) if rows else []
    with open(OUT / 'summary.tsv', 'w') as stream:
        stream.write('\t'.join(cols) + '\n')
        for row in rows:
            stream.write('\t'.join('' if row[c] is None else (('%.3f' % row[c]) if isinstance(row[c], float) else str(row[c]))
                                   for c in cols) + '\n')
    print(json.dumps(summary['by_arm'], indent=1))
    return 0


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    sub.add_parser('freeze')
    r = sub.add_parser('run')
    r.add_argument('--worker', required=True)
    r.add_argument('--keys', nargs='+', required=True)
    r.add_argument('--arms', nargs='+', default=['sum_certified'])
    sub.add_parser('summarize')
    args = parser.parse_args()
    if args.cmd == 'summarize':
        return summarize(args)
    if args.cmd == 'freeze':
        print(json.dumps({k: v for k, v in freeze(args).items() if k in ('phase_id', 'created')}))
        return 0
    return run(args)


if __name__ == '__main__':
    sys.exit(main())
