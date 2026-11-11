#!/usr/bin/env python
"""Soundness follow-up experiments A-E on archived CENSUS families (2026-10-08).

A  strict TFA direction margin (Delta_r G <= -delta forward, >= +delta reverse)
B  EDD-absent pyruvate-export family inside the predeclared P. putida pool
C  brave reasoning vs CENSUS expansion without the query-count cap
D  floor-free activity (a_j <-> v_j != 0) on decisive P. putida refutations
E  ATPM included in the loop law of the P. putida loopless maintenance family

Every archived phase is read only. New results go to
results/census/soundness_followup/<experiment>/. Negatives are
promoted only through the existing gate (z3 UNSAT, cvc5 UNSAT, complete
reference-bound Ethos CPC check); timeouts stay unresolved.
"""
import argparse
from copy import deepcopy
import datetime as dt
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import time

from census_boolean_cardinality import prepare as bool_prepare
from census_ledger import CensusLedger
from census_mixed_exact import audit_point
from census_process_queries import load, save, solve as solve4
from census_rational_smt import check_proof, digest, negative_qualified, num, rat

REPO = Path(__file__).resolve().parents[2]


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

PHASE = REPO / 'results/census/soundness_followup'
DEADLINE = dt.datetime(2026, 10, 8, 5, 0)
HARD_END = dt.datetime(2026, 10, 8, 5, 28)
SOLVER_SEC = 300
CHECKER_SEC = 900
SELF = Path(__file__).resolve()
HELPERS = ['census_boolean_cardinality.py', 'census_mixed_exact.py', 'census_process_queries.py',
           'census_process_queries_translation_audit.py', 'census_validation_worker.py', 'census_validation_worker_translation_audit.py',
           'census_smt_audit_fast.py', 'census_smt_translation_audit.py', 'census_lpx_union.py',
           'census_rational_smt.py', 'census_rational_smt_reduced.py', 'census_zero_elimination.py',
           'census_ledger.py', 'census_maintenance_application.py', 'census_publication_models.py',
           'census_reference.py', 'run_validation_targeted.py', 'run_validation_campaign.py',
           'run_maintenance_application.py', 'run_maintenance_refinement.py']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def now():
    return dt.datetime.now()


def out_of_time():
    return now() > DEADLINE


def incident(text):
    p = PHASE / 'INCIDENT.md'
    with p.open('a') as stream:
        stream.write('\n## INCIDENT ' + time.strftime('%Y-%m-%d %H:%M:%S') + ' pid ' + str(os.getpid()) + '\n\n' + text + '\n')
    print('INCIDENT:', text, flush=True)
    raise SystemExit(3)


def smoke_failure(text):
    """A failed reproduction of an archived artefact by this script: stop, but not a soundness incident."""
    with (PHASE / 'SMOKE_FAILURES.md').open('a') as stream:
        stream.write('\n## smoke failure ' + time.strftime('%Y-%m-%d %H:%M:%S') + ' pid ' + str(os.getpid()) + '\n\n' + text + '\n')
    print('SMOKE FAILURE:', text, flush=True)
    raise SystemExit(4)


def setup(sub, label, inputs, proof_source):
    folder = PHASE / sub
    folder.mkdir(parents=True, exist_ok=True)
    if not (folder / 'proof_tools').exists():
        shutil.copytree(proof_source, folder / 'proof_tools')
    with (PHASE / 'pids.txt').open('a') as stream:
        stream.write(f'{os.getpid()}\t{sub}\t{label}\t{time.strftime("%Y-%m-%dT%H:%M:%S")}\n')
    files = {SELF} | {REPO / 'scripts/census' / h for h in HELPERS} | {Path(p) for p in inputs}
    files |= {p for p in (folder / 'proof_tools').rglob('*') if p.is_file()}
    protocol = {'experiment': sub, 'process_label': label, 'pid': os.getpid(),
                'started': time.strftime('%Y-%m-%dT%H:%M:%S'),
                'solver_sec_default': SOLVER_SEC, 'checker_sec_default': CHECKER_SEC,
                'deadline': DEADLINE.isoformat(),
                'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in sorted(files)}}
    p = folder / ('protocol_' + label + '.json')
    if p.exists():
        old = load(p)
        if old['source_sha256'] != protocol['source_sha256']:
            n = len(list(folder.glob('protocol_' + label + '.superseded_*.json')))
            p.rename(folder / ('protocol_' + label + '.superseded_' + str(n) + '.json'))
    if not p.exists():
        save(p, protocol)
    ledger = CensusLedger.open(folder / ('native_calls_' + label + '.jsonl'),
                               phase_id='census_soundness_followup_20261008_' + sub + '_' + label,
                               call_cap=3000, wall_cap_sec=5 * 3600)
    return folder, ledger


def clamp(solver_sec, checker_sec):
    avail = (HARD_END - now()).total_seconds()
    return min(solver_sec, max(5., avail * 0.25)), min(checker_sec, max(5., avail * 0.45))


def gate(folder, ledger, *, key, spec, data, solver_sec=SOLVER_SEC, checker_sec=CHECKER_SEC, z3_only_if_sat=True):
    """z3 first; cvc5 + Ethos only when z3 does not return an audited point."""
    t0 = time.perf_counter()
    solver_sec, checker_sec = clamp(solver_sec, checker_sec)
    first = solve4(spec, data, ledger, engine='z3', limit_sec=solver_sec, key=key, folder=folder)
    second = checked = None
    if first['status'] != 'sat' or not (first.get('audit') or {}).get('valid'):
        second = solve4(spec, data, ledger, engine='cvc5', limit_sec=solver_sec, key=key, folder=folder)
        if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
            checked = check_proof(second, ledger, folder=folder, key=key, limit_sec=checker_sec)
    qualified = bool(second and checked and negative_qualified(first, second, checked))
    points = [r['point'] for r in [first] + ([second] if second else [])
              if r.get('point') and (r.get('audit') or {}).get('valid')]
    label = 'exact_point' if points else 'qualified_negative' if qualified else 'unresolved'
    return {'first': first, 'second': second, 'proof_check': checked, 'qualified_negative': qualified,
            'points': points, 'label': label, 'gate_wall_sec': time.perf_counter() - t0,
            'limits': {'solver_sec': solver_sec, 'checker_sec': checker_sec}}


def brief(r):
    f, s, c = r['first'], r['second'], r['proof_check']
    return (f"z3={f['status']}({round(f.get('native_sec') or 0, 1)}s) "
            f"cvc5={s['status'] + '(' + str(round(s.get('native_sec') or 0, 1)) + 's)' if s else '-'} "
            f"ethos={c.get('status') if c else '-'} -> {r['label']}")


def set_bounds(data, changes):
    out = deepcopy(data)
    names = {v['name'] for v in out['variables']}
    if not set(changes) <= names:
        raise ValueError('Unknown bound identity')
    for v in out['variables']:
        if v['name'] in changes:
            v['lb'], v['ub'] = changes[v['name']]
    out['sha256'] = digest({k: v for k, v in out.items() if k != 'sha256'})
    return out


# --------------------------------------------------------------------------- A
def pinned_dg(data):
    """Reactions whose Delta_r G variable is fixed by bounds (compartment-pinned, e.g. Htex)."""
    return sorted(v['name'][3:] for v in data['variables'] if v['name'].startswith('DG_') and v['lb'] is not None and v['lb'] == v['ub'])


def strict_data(data, delta, exempt=()):
    """Tighten every TD_FEAS direction row to Delta_r G <= -delta / >= +delta (kJ/mol)."""
    out = deepcopy(data)
    n = 0
    for ind in out.get('indicators', []):
        if not ind['name'].startswith('TD_FEAS_'):
            continue
        if ind['name'][len('TD_FEAS_F_'):] in exempt:
            continue
        if ind['rhs'] != 0.0 or len(ind['expression']) != 1 or ind['active_value'] != 1:
            raise ValueError('Unexpected archived TD_FEAS row: ' + ind['name'])
        (var, coeff), = ind['expression'].items()
        if not var.startswith('DG_') or coeff != 1.0:
            raise ValueError('Unexpected TD_FEAS expression: ' + ind['name'])
        if ind['name'].startswith('TD_FEAS_F_') and ind['sense'] == '<=':
            ind['rhs'] = -float(delta) if delta else 0.0
        elif ind['name'].startswith('TD_FEAS_B_') and ind['sense'] == '>=':
            ind['rhs'] = float(delta) if delta else 0.0
        else:
            raise ValueError('Unexpected TD_FEAS sense: ' + ind['name'])
        n += 1
    out['sha256'] = digest({k: v for k, v in out.items() if k != 'sha256'})
    return out, n


def strict_bundle(b, delta, exempt_pinned=False):
    s = dict(b)
    counts = {}
    exempt = set()
    if exempt_pinned:
        sets = [set(pinned_dg(b[label])) for label in ['data', 'untightened_data', 'original_data']]
        if not all(x == sets[0] for x in sets):
            raise ValueError('Pinned Delta G set differs between data labels')
        exempt = sets[0]
    for label in ['data', 'untightened_data', 'original_data']:
        s[label], counts[label] = strict_data(b[label], delta, exempt)
    s['strict_margin_kj_per_mol'] = str(rat(float(delta))) if delta else '0'
    s['strict_rows_tightened'] = counts
    s['strict_exempt_pinned_dg'] = sorted(exempt)
    return s


def tfa_check(bundles, point, epsilon, ceiling, fixed_support=None):
    audits = {}
    for name, bundle in bundles.items():
        for label in ['data', 'untightened_data', 'original_data']:
            data = bundle[label]
            x = {v['name']: point[v['name']] for v in data['variables']}
            audits[name + ':' + label] = audit_point(data, x, bundle['counted'], epsilon, ceiling=ceiling,
                                                     fixed_support=fixed_support)
    return audits


def dg_profile(point, support):
    dg = {}
    for j in support:
        if 'DG_' + j in point:
            dg[j] = Fraction(point['DG_' + j])
    zero = sorted(j for j, v in dg.items() if v == 0)
    return {'active_with_dg': len(dg), 'dg_exactly_zero': zero, 'n_dg_zero': len(zero),
            'min_abs_dg': str(min((abs(v) for v in dg.values()), default=None)),
            'min_abs_dg_float': float(min((abs(v) for v in dg.values()), default=0))}


def experiment_a(args):
    sys.path.insert(0, str(REPO / 'scripts/census'))
    from run_validation_targeted import fix_bounds, supports
    parent = REPO / 'results/census/validation_campaign'
    targeted = REPO / 'results/census/validation_targeted'
    family = parent / 'frozen/atp_glcd_unavailable_tfa.json.gz'
    inputs = [family] + sorted((targeted / 'queries').glob('blocked_*_tfa_*.json.gz'))
    folder, ledger = setup('A_strict_tfa_margin', args.label, inputs, targeted / 'proof_tools')
    deltas = [float(x) for x in args.deltas.split(',')]
    epsilons = [float(x) for x in args.epsilons.split(',')]
    b = load(family)
    rows = supports()
    rows = [r for r in rows if r[3] == 'glcd_unavailable']
    summary = []
    try:
        suffix = '_exemptpinned' if args.exempt_pinned else ''
        for delta in deltas:
            sb = strict_bundle(b, delta, args.exempt_pinned)
            for label, positive, ceiling, context in rows:
                physical = {j: Fraction(value) for j, value in positive['point'].items()}
                values = {j: str(value) for j, value in physical.items()}
                for v in sb['data']['variables']:
                    j = v['name']
                    if j.startswith(('F_', 'R_')) and j[2:] in physical:
                        q = physical[j[2:]]; values[j] = str(max(q, 0) if j.startswith('F_') else max(-q, 0))
                    elif j.startswith(('FU_', 'BU_')) and j[3:] in physical:
                        q = physical[j[3:]]; values[j] = str(int(q > 0 if j.startswith('FU_') else q < 0))
                d, certificate = fix_bounds(sb['data'], values)
                support = sorted(j for j in b['counted'] if physical.get(j))
                for epsilon in epsilons:
                    if out_of_time():
                        print('deadline reached; stopping', flush=True); return
                    key = f'{label}_tfa_eps{epsilon}_delta{delta}' + suffix
                    dest = folder / 'queries' / (key + '.json.gz')
                    if dest.exists():
                        summary.append(load(dest)['row']); continue
                    spec = bool_prepare(d, b['counted'], epsilon, ceiling=ceiling)
                    archived = load(targeted / 'queries' / f'{label}_tfa_eps{epsilon}.json.gz')
                    same_spec = spec['sha256'] == archived['spec']['sha256']
                    if delta == 0 and not same_spec:
                        smoke_failure(f'Smoke failure: delta=0 spec for {key} differs from archived {archived["key"]}')
                    r = gate(folder, ledger, key=key, spec=spec, data=d, solver_sec=args.solver_sec)
                    witnesses = []
                    for point in r['points']:
                        audits = tfa_check({'strict': sb, 'archived_nonstrict': b}, point, epsilon, ceiling)
                        if not all(a['valid'] for a in audits.values()):
                            incident(f'{key}: exact point fails a full-family audit: ' +
                                     json.dumps({k: a['failures'][:5] for k, a in audits.items() if not a['valid']}))
                        witnesses.append({'point': point, 'support': audits['strict:data']['support'],
                                          'dg': dg_profile(point, audits['strict:data']['support'])})
                    if delta == 0 and r['label'] != 'exact_point':
                        smoke_failure(f'Smoke failure: delta=0 replay of {key} did not reproduce archived SAT ({brief(r)})')
                    row = {'key': key, 'witness': label, 'delta_kj_per_mol': delta, 'epsilon': epsilon,
                           'exempt_pinned_dg': sb['strict_exempt_pinned_dg'],
                           'ceiling': ceiling, 'support': support, 'support_size': len(support),
                           'spec_sha256': spec['sha256'], 'spec_identical_to_archive': same_spec,
                           'archived_key': archived['key'], 'label': r['label'],
                           'z3': r['first']['status'], 'cvc5': r['second']['status'] if r['second'] else None,
                           'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                           'z3_sec': r['first'].get('native_sec'), 'scope': 'conditioned on the recorded flux point',
                           'dg': [w['dg'] for w in witnesses]}
                    save(dest, {'row': row, 'spec_query': spec['query'], 'result': r, 'witnesses': witnesses,
                                'conditioning_certificate_sha256': digest(certificate),
                                'strict_rows_tightened': sb['strict_rows_tightened']})
                    summary.append(row)
                    print(key, brief(r), 'dg', [w['dg']['n_dg_zero'] for w in witnesses],
                          [w['dg']['min_abs_dg_float'] for w in witnesses], flush=True)
        # A2: support-conditioned strict queries for any recorded point that failed.
        failed = [row for row in summary if row['delta_kj_per_mol'] > 0 and row['label'] != 'exact_point']
        for row in failed:
            if out_of_time():
                break
            delta, epsilon, support, ceiling = row['delta_kj_per_mol'], row['epsilon'], row['support'], row['ceiling']
            sb = strict_bundle(b, delta, args.exempt_pinned)
            key = f"{row['witness']}_support_tfa_eps{epsilon}_delta{delta}" + suffix
            dest = folder / 'queries' / (key + '.json.gz')
            if dest.exists():
                continue
            outside = [j for j in b['counted'] if j not in support]
            changes = {}
            names = {v['name'] for v in sb['data']['variables']}
            for j in outside:
                for prefix in ['', 'F_', 'R_', 'FU_', 'BU_']:
                    if prefix + j in names:
                        changes[prefix + j] = [0., 0.]
            from census_zero_elimination import derive
            d, _ = derive(set_bounds(sb['data'], changes))
            spec = bool_prepare(d, b['counted'], epsilon, ceiling=ceiling, fixed_support=support)
            r = gate(folder, ledger, key=key, spec=spec, data=d, solver_sec=args.solver_sec)
            witnesses = []
            for point in r['points']:
                audits = tfa_check({'strict': sb, 'archived_nonstrict': b}, point, epsilon, ceiling, fixed_support=support)
                if not all(a['valid'] for a in audits.values()):
                    incident(f'{key}: support-conditioned point fails a full-family audit')
                witnesses.append({'point': point, 'support': audits['strict:data']['support'],
                                  'dg': dg_profile(point, audits['strict:data']['support'])})
            row2 = {'key': key, 'witness': row['witness'], 'delta_kj_per_mol': delta, 'epsilon': epsilon,
                    'ceiling': ceiling, 'support': support, 'label': r['label'],
                    'scope': 'conditioned on the recorded support (fluxes, directions, energies free)',
                    'z3': r['first']['status'], 'cvc5': r['second']['status'] if r['second'] else None,
                    'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                    'dg': [w['dg'] for w in witnesses]}
            save(dest, {'row': row2, 'spec_query': spec['query'], 'result': r, 'witnesses': witnesses})
            print(key, brief(r), flush=True)
    finally:
        ledger.close()


def condition_tfa(sb, physical):
    """Fix the TFA flux, split-flux and direction variables to a recorded physical point."""
    sys.path.insert(0, str(REPO / 'scripts/census'))
    from run_validation_targeted import fix_bounds
    values = {j: str(value) for j, value in physical.items()}
    for v in sb['data']['variables']:
        j = v['name']
        if j.startswith(('F_', 'R_')) and j[2:] in physical:
            q = physical[j[2:]]; values[j] = str(max(q, 0) if j.startswith('F_') else max(-q, 0))
        elif j.startswith(('FU_', 'BU_')) and j[3:] in physical:
            q = physical[j[3:]]; values[j] = str(int(q > 0 if j.startswith('FU_') else q < 0))
    return fix_bounds(sb['data'], values)


def experiment_a_pinned(args):
    """Strict-margin TFA forces zero flux through reactions whose Delta_r G is pinned (Htex, H2Otex, H2Otpp).

    Strict TFA flux projection is contained in the FBA family with those reactions fixed to zero, so
    qualified FBA refutations of that family transfer to every strict margin delta > 0 (and delta above the
    1.8e-15 kJ/mol pin of H2Otpp). FBA witnesses are then lifted into strict TFA by conditioning.
    """
    from census_maintenance_application import checked_point as maintenance_checked  # same three-level audit
    parent = REPO / 'results/census/validation_campaign'
    inputs = [parent / 'frozen' / f'atp_{c}{s}.json.gz' for c in ['glcd_unavailable', 'native'] for s in ['', '_tfa']]
    folder, ledger = setup('A_strict_tfa_margin', args.label, inputs,
                           REPO / 'results/census/validation_targeted/proof_tools')
    deltas = [float(x) for x in args.deltas.split(',') if float(x) > 0]
    results = []
    try:
        for context in args.contexts.split(','):
            fb = load(parent / 'frozen' / f'atp_{context}.json.gz')
            tb = load(parent / 'frozen' / f'atp_{context}_tfa.json.gz')
            pinned = pinned_dg(tb['data'])
            if pinned != pinned_dg(tb['original_data']):
                raise ValueError('pinned set differs')
            # Check that every pinned Delta G excludes both directions for delta >= 1e-3.
            V = {v['name']: v for v in tb['original_data']['variables']}
            for j in pinned:
                if abs(V['DG_' + j]['lb']) >= 1e-3:
                    raise ValueError('pinned Delta G not near zero: ' + j)
            data = set_bounds(fb['data'], {j: [0., 0.] for j in pinned if j in {v['name'] for v in fb['data']['variables']}})
            plan = [(c, u) for c, u in [(15, None), (16, None), (16, ['EDD']), (16, ['EDA']), (None, None)]]
            plan += [(int(c), None) for c in args.ceilings.split(',') if c.isdigit()]
            for ceiling, unseen in plan:
                for epsilon in [float(x) for x in args.epsilons.split(',')]:
                    if out_of_time():
                        return
                    tag = ('C' + str(ceiling) if ceiling is not None else 'no_ceiling') + ('_unseen_' + '_'.join(unseen) if unseen else '')
                    key = f'fba_{context}_pinned_excluded_{tag}_eps{epsilon}'
                    dest = folder / 'queries' / (key + '.json.gz')
                    if dest.exists():
                        results.append(load(dest)['row']); continue
                    spec = bool_prepare(data, fb['counted'], epsilon, ceiling=ceiling, unseen=unseen)
                    r = gate(folder, ledger, key=key, spec=spec, data=data, solver_sec=args.solver_sec)
                    witnesses, lifts = [], []
                    for point in r['points']:
                        if any(Fraction(point[j]) for j in pinned if j in point):
                            incident(key + ': pinned reaction active in a point of the pinned-excluded family')
                        w = maintenance_checked(fb, point, epsilon, ceiling, unseen=unseen)
                        witnesses.append(w)
                        physical = {j: Fraction(v) for j, v in point.items()}
                        for delta in deltas:
                            sb = strict_bundle(tb, delta)
                            lk = key + f'_lift_tfa_delta{delta}'
                            try:
                                d, _ = condition_tfa(sb, physical)
                            except ValueError as error:
                                lifts.append({'key': lk, 'delta': delta, 'label': 'ineligible', 'reason': str(error)})
                                print(lk, 'ineligible', error, flush=True)
                                continue
                            spec2 = bool_prepare(d, tb['counted'], epsilon, ceiling=ceiling, unseen=unseen)
                            r2 = gate(folder, ledger, key=lk, spec=spec2, data=d, solver_sec=args.solver_sec)
                            ws = []
                            for p2 in r2['points']:
                                audits = tfa_check({'strict': sb, 'archived_nonstrict': tb}, p2, epsilon, ceiling)
                                if not all(a['valid'] for a in audits.values()):
                                    incident(lk + ': lifted strict point fails a full-family audit')
                                ws.append({'support': audits['strict:data']['support'],
                                           'dg': dg_profile(p2, audits['strict:data']['support'])})
                            lifts.append({'key': lk, 'delta': delta, 'label': r2['label'], 'z3': r2['first']['status'],
                                          'cvc5': r2['second']['status'] if r2['second'] else None,
                                          'ethos': r2['proof_check']['status'] if r2['proof_check'] else None,
                                          'strict_witnesses': ws})
                            save(folder / 'queries' / (lk + '.json.gz'), {'row': {'key': lk, 'label': r2['label'], 'delta_kj_per_mol': delta,
                                 'epsilon': epsilon, 'ceiling': ceiling, 'scope': 'strict TFA conditioned on an FBA witness of the pinned-excluded family',
                                 'z3': r2['first']['status'], 'cvc5': r2['second']['status'] if r2['second'] else None,
                                 'ethos': r2['proof_check']['status'] if r2['proof_check'] else None,
                                 'dg': [x['dg'] for x in ws]}, 'result': r2, 'witnesses': ws})
                            print(lk, brief(r2), [x['dg']['min_abs_dg_float'] for x in ws], flush=True)
                    row = {'key': key, 'context': context, 'pinned_excluded': pinned, 'ceiling': ceiling, 'unseen': unseen,
                           'epsilon': epsilon, 'label': r['label'], 'z3': r['first']['status'],
                           'cvc5': r['second']['status'] if r['second'] else None,
                           'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                           'witness_supports': [w['support'] for w in witnesses],
                           'scope': 'FBA family with pinned-Delta-G reactions fixed to zero (outer bound of strict TFA)',
                           'lifts': [{k: x[k] for k in ['key', 'delta', 'label']} for x in lifts]}
                    save(dest, {'row': row, 'spec_query': spec['query'], 'result': r, 'witnesses': witnesses})
                    results.append(row)
                    print(key, brief(r), [len(w['support']) for w in witnesses], flush=True)
    finally:
        ledger.close()


def experiment_a_strict_union(args):
    """Strict-TFA union at a ceiling: CENSUS expansion on the pinned-excluded FBA outer family, each witness
    lifted into strict TFA by conditioning; the FBA residual refutation bounds the strict union from above."""
    from census_maintenance_application import checked_point as maintenance_checked
    parent = REPO / 'results/census/validation_campaign'
    context = args.contexts.split(',')[0]
    inputs = [parent / 'frozen' / f'atp_{context}{s}.json.gz' for s in ['', '_tfa']]
    folder, ledger = setup('A_strict_tfa_margin', args.label, inputs,
                           REPO / 'results/census/validation_targeted/proof_tools')
    deltas = [float(x) for x in args.deltas.split(',') if float(x) > 0]
    fb = load(parent / 'frozen' / f'atp_{context}.json.gz')
    tb = load(parent / 'frozen' / f'atp_{context}_tfa.json.gz')
    pinned = pinned_dg(tb['data'])
    data = set_bounds(fb['data'], {j: [0., 0.] for j in pinned})
    possible = {v['name'] for v in data['variables'] if v['name'] in fb['counted'] and (v['lb'], v['ub']) != (0., 0.)}
    strict = {delta: strict_bundle(tb, delta) for delta in deltas}
    out = []
    try:
        for ceiling in [int(c) for c in args.ceilings.split(',')]:
            for epsilon in [float(x) for x in args.epsilons.split(',')]:
                stem = f'union_{context}_pinned_excluded_C{ceiling}_eps{epsilon}'
                known, sknown, witnesses, recs, decisive = set(), {d: set() for d in deltas}, [], [], None

                def run(key, unseen):
                    dest = folder / 'queries' / (key + '.json.gz')
                    if dest.exists():
                        return load(dest)
                    spec = bool_prepare(data, fb['counted'], epsilon, ceiling=ceiling, unseen=unseen)
                    r = gate(folder, ledger, key=key, spec=spec, data=data, solver_sec=args.solver_sec)
                    ws = []
                    for point in r['points']:
                        w = maintenance_checked(fb, point, epsilon, ceiling, unseen=unseen)
                        lifts = {}
                        for delta in deltas:
                            try:
                                d, _ = condition_tfa(strict[delta], {j: Fraction(v) for j, v in point.items()})
                            except ValueError as error:
                                lifts[str(delta)] = {'label': 'ineligible', 'reason': str(error)}; continue
                            spec2 = bool_prepare(d, tb['counted'], epsilon, ceiling=ceiling)
                            r2 = gate(folder, ledger, key=key + f'_lift_delta{delta}', spec=spec2, data=d, solver_sec=args.solver_sec)
                            for p2 in r2['points']:
                                audits = tfa_check({'strict': strict[delta], 'archived_nonstrict': tb}, p2, epsilon, ceiling)
                                if not all(a['valid'] for a in audits.values()):
                                    incident(key + ': lifted strict point fails a full-family audit')
                            lifts[str(delta)] = {'label': r2['label'], 'z3': r2['first']['status'],
                                                 'cvc5': r2['second']['status'] if r2['second'] else None,
                                                 'ethos': r2['proof_check']['status'] if r2['proof_check'] else None,
                                                 'min_abs_dg_float': [dg_profile(p2, w['support'])['min_abs_dg_float'] for p2 in r2['points']]}
                            print(' lift', key, delta, brief(r2), flush=True)
                        ws.append({'support': w['support'], 'point': point, 'lifts': lifts})
                    row = {'key': key, 'label': r['label'], 'ceiling': ceiling, 'epsilon': epsilon,
                           'unseen_size': None if unseen is None else len(unseen), 'z3': r['first']['status'],
                           'cvc5': r['second']['status'] if r['second'] else None,
                           'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                           'witness_supports': [w['support'] for w in ws],
                           'lifts': [w['lifts'] for w in ws], 'scope': 'pinned-excluded FBA outer family of strict TFA'}
                    rep = {'row': row, 'spec_query': spec['query'], 'result': r, 'witnesses': ws}
                    save(dest, rep)
                    print(key, brief(r), [len(w['support']) for w in ws], flush=True)
                    return rep

                for it in range(args.max_union_queries):
                    if out_of_time():
                        break
                    unseen = sorted(possible - known)
                    if not unseen:
                        break
                    rep = run(stem + f'_unseen_{it}', unseen)
                    recs.append(rep['row']['key'])
                    if rep['witnesses']:
                        for w in rep['witnesses']:
                            known.update(w['support'])
                            for delta in deltas:
                                if w['lifts'].get(str(delta), {}).get('label') == 'exact_point':
                                    sknown[delta].update(w['support'])
                        continue
                    if rep['row']['label'] == 'qualified_negative':
                        decisive = rep['row']['key']
                    break
                # Targeted membership for FBA participants not yet witnessed in strict TFA.
                for delta in deltas:
                    for j in sorted(known - sknown[delta]):
                        if out_of_time() or len(recs) > 4 * args.max_union_queries:
                            break
                        if j in sknown[delta]:
                            continue
                        rep = run(stem + f'_member_{j}', [j])
                        recs.append(rep['row']['key'])
                        for w in rep['witnesses']:
                            for d2 in deltas:
                                if w['lifts'].get(str(d2), {}).get('label') == 'exact_point':
                                    sknown[d2].update(w['support'])
                res = {'key': stem, 'ceiling': ceiling, 'epsilon': epsilon, 'fba_outer_closed': decisive is not None,
                       'fba_decisive': decisive, 'fba_a_minus': sorted(known),
                       'strict_a_minus': {str(d): sorted(s) for d, s in sknown.items()},
                       'strict_unresolved': {str(d): sorted(known - s) if decisive else None for d, s in sknown.items()},
                       'EDD_in_strict': {str(d): 'EDD' in s for d, s in sknown.items()},
                       'EDA_in_strict': {str(d): 'EDA' in s for d, s in sknown.items()},
                       'queries': recs}
                save(folder / (stem + '.json'), res)
                out.append(res)
                print(stem, 'FBA outer', len(known), 'closed', decisive is not None,
                      {d: len(s) for d, s in sknown.items()}, flush=True)
    finally:
        ledger.close()


def experiment_a_unconditioned(args):
    """Unconditioned strict-margin TFA queries (any flux point) at given ceilings; positives are exact points."""
    parent = REPO / 'results/census/validation_campaign'
    inputs = [parent / 'frozen' / f'atp_{c}_tfa.json.gz' for c in args.contexts.split(',')]
    folder, ledger = setup('A_strict_tfa_margin', args.label, inputs,
                           REPO / 'results/census/validation_targeted/proof_tools')
    try:
        for context in args.contexts.split(','):
            tb = load(parent / 'frozen' / f'atp_{context}_tfa.json.gz')
            for delta in [float(x) for x in args.deltas.split(',')]:
                sb = strict_bundle(tb, delta)
                for c in args.ceilings.split(','):
                    ceiling = None if c == 'none' else int(c)
                    for epsilon in [float(x) for x in args.epsilons.split(',')]:
                        if out_of_time():
                            return
                        key = f'strict_tfa_{context}_unconditioned_C{c}_eps{epsilon}_delta{delta}'
                        dest = folder / 'queries' / (key + '.json.gz')
                        if dest.exists():
                            continue
                        spec = bool_prepare(sb['data'], tb['counted'], epsilon, ceiling=ceiling)
                        r = gate(folder, ledger, key=key, spec=spec, data=sb['data'], solver_sec=args.solver_sec)
                        ws = []
                        for p in r['points']:
                            audits = tfa_check({'strict': sb, 'archived_nonstrict': tb}, p, epsilon, ceiling)
                            if not all(a['valid'] for a in audits.values()):
                                incident(key + ': unconditioned strict point fails a full-family audit')
                            sup = audits['strict:data']['support']
                            ws.append({'point': p, 'support': sup, 'dg': dg_profile(p, sup)})
                        row = {'key': key, 'context': context, 'delta_kj_per_mol': delta, 'epsilon': epsilon,
                               'ceiling': ceiling, 'label': r['label'], 'z3': r['first']['status'],
                               'z3_sec': r['first'].get('native_sec'),
                               'cvc5': r['second']['status'] if r['second'] else None,
                               'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                               'scope': 'unconditioned strict TFA family', 'witness_supports': [w['support'] for w in ws],
                               'dg': [w['dg'] for w in ws]}
                        save(dest, {'row': row, 'spec_query': spec['query'], 'result': r, 'witnesses': ws})
                        print(key, brief(r), [len(w['support']) for w in ws], flush=True)
    finally:
        ledger.close()


# --------------------------------------------------------------------------- B
def experiment_b(args):
    from census_maintenance_application import checked_point
    parent = REPO / 'results/census/maintenance_application'
    refine = REPO / 'results/census/maintenance_refinement'
    layers = args.layers.split(',')
    inputs = [parent / 'frozen' / ('pyruvate_export_' + layer + '.json.gz') for layer in layers]
    inputs += [parent / 'frozen/pyruvate_export_full_fba.json.gz',
               parent / 'queries/pyruvate_export_full_fba_EDD_absent_no_budget.json.gz']
    inputs += sorted(refine.glob('queries/pyruvate_export_*_EDD_absent.json.gz'))
    inputs += sorted(parent.glob('queries/pyruvate_export_*_EDD_absent.json.gz'))
    folder, ledger = setup('B_edd_absent_export_pool', args.label, inputs, parent / 'proof_tools')
    ceilings = [None if c == 'none' else 'base' if c == 'base' else int(c) for c in args.ceilings.split(',')]
    epsilon = 1e-7
    if args.bisect:
        try:
            for layer in layers:
                b = load(parent / 'frozen' / ('pyruvate_export_' + layer + '.json.gz'))
                data = set_bounds(b['data'], {'EDD': [0., 0.]})
                lower, upper = 24, None  # archived qualified C22/C23 EDD-absent refutations
                for p in sorted((folder / 'queries').glob(f'pyruvate_export_{layer}_EDD_absent_*.json.gz')):
                    rep = load(p); row = rep['row']
                    if row['ceiling'].startswith('base'):
                        continue
                    sizes = [len(w['support']) for w in rep['witnesses']]
                    if sizes:
                        upper = min(sizes) if upper is None else min(upper, *sizes)
                    if row['label'] == 'qualified_negative' and row['ceiling'].startswith('C'):
                        lower = max(lower, int(row['ceiling'][1:]) + 1)
                print(layer, 'bisection start interval', lower, upper, flush=True)
                while upper is not None and lower < upper and not out_of_time():
                    c = (lower + upper - 1) // 2
                    key = f'pyruvate_export_{layer}_EDD_absent_C{c}'
                    dest = folder / 'queries' / (key + '.json.gz')
                    if dest.exists():
                        rep = load(dest)
                    else:
                        spec = bool_prepare(data, b['counted'], epsilon, ceiling=c)
                        r = gate(folder, ledger, key=key, spec=spec, data=data, solver_sec=args.solver_sec)
                        witnesses = []
                        for point in r['points']:
                            if Fraction(point['EDD']) != 0:
                                incident(f'{key}: excluded EDD active in exact point')
                            w = checked_point(b, point, epsilon, c)
                            if len(w['support']) <= 23:
                                incident(f'{key}: EDD-free exact point with {len(w["support"])} active reactions '
                                         'contradicts the archived qualified C22/C23 EDD-absent refutations')
                            witnesses.append(w)
                        row = {'key': key, 'layer': layer, 'ceiling': 'C' + str(c), 'label': r['label'],
                               'z3': r['first']['status'], 'z3_sec': r['first'].get('native_sec'),
                               'cvc5': r['second']['status'] if r['second'] else None,
                               'cvc5_sec': r['second'].get('native_sec') if r['second'] else None,
                               'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                               'witness_support_sizes': [len(w['support']) for w in witnesses], 'stage': 'bisection'}
                        rep = {'row': row, 'spec_query': spec['query'], 'result': r, 'witnesses': witnesses,
                               'data_sha256': data['sha256']}
                        save(dest, rep)
                        print(key, brief(r), row['witness_support_sizes'], flush=True)
                    sizes = [len(w['support']) for w in rep['witnesses']]
                    if sizes:
                        upper = min(upper, *sizes)
                    elif rep['row']['label'] == 'qualified_negative':
                        lower = c + 1
                    else:
                        break
                res = {'layer': layer, 'minimum_lower': lower, 'minimum_upper': upper,
                       'qualified_minimum': upper is not None and lower == upper}
                save(folder / f'minimum_EDD_free_{layer}.json', res)
                print(layer, 'EDD-free minimum interval', lower, upper, flush=True)
        finally:
            ledger.close()
        return
    try:
        for layer in layers:
            b = load(parent / 'frozen' / ('pyruvate_export_' + layer + '.json.gz'))
            data = set_bounds(b['data'], {'EDD': [0., 0.]})
            # Smoke: the archived C22/C23 EDD-absent query spec must be reproduced.
            for c in [22, 23]:
                arch = load(refine / 'queries' / f'pyruvate_export_{layer}_C{c}_EDD_absent.json.gz')
                spec = bool_prepare(data, b['counted'], epsilon, ceiling=c)
                if spec['sha256'] != arch['spec']['sha256']:
                    smoke_failure(f'Smoke failure: B {layer} C{c} EDD-absent spec differs from archive')
            print(layer, 'smoke: archived C22/C23 EDD-absent specs reproduced', flush=True)
            for c in ceilings:
                if out_of_time():
                    return
                tag = 'base_lp_no_activity' if c == 'base' else 'no_ceiling' if c is None else 'C' + str(c)
                key = f'pyruvate_export_{layer}_EDD_absent_{tag}'
                dest = folder / 'queries' / (key + '.json.gz')
                if dest.exists():
                    continue
                counted = [] if c == 'base' else b['counted']
                ceiling = None if c in ('base', None) else c
                spec = bool_prepare(data, counted, epsilon, ceiling=ceiling)
                r = gate(folder, ledger, key=key, spec=spec, data=data, solver_sec=args.solver_sec)
                witnesses = []
                for point in r['points']:
                    if Fraction(point['EDD']) != 0:
                        incident(f'{key}: excluded EDD active in exact point')
                    if c == 'base':
                        a = audit_point(b['untightened_data'], {v['name']: point[v['name']] for v in b['untightened_data']['variables']},
                                        [], epsilon)
                        o = audit_point(b['original_data'], {v['name']: point[v['name']] for v in b['original_data']['variables']},
                                        [], epsilon)
                        if not (a['valid'] and o['valid']):
                            incident(f'{key}: base LP point fails native rows')
                        support = sorted(j for j in b['counted'] if Fraction(point[j]))
                        witnesses.append({'point': point, 'support': support, 'note': 'base LP point, no activity floor'})
                    else:
                        w = checked_point(b, point, epsilon, ceiling)
                        if len(w['support']) <= 23:
                            incident(f'{key}: EDD-free exact point with {len(w["support"])} active reactions '
                                     'contradicts the archived qualified C22/C23 EDD-absent refutations')
                        witnesses.append(w)
                row = {'key': key, 'layer': layer, 'ceiling': tag, 'label': r['label'],
                       'z3': r['first']['status'], 'z3_sec': r['first'].get('native_sec'),
                       'cvc5': r['second']['status'] if r['second'] else None,
                       'cvc5_sec': r['second'].get('native_sec') if r['second'] else None,
                       'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                       'witness_support_sizes': [len(w['support']) for w in witnesses]}
                save(dest, {'row': row, 'spec_query': spec['query'], 'result': r, 'witnesses': witnesses,
                            'data_sha256': data['sha256']})
                print(key, brief(r), row['witness_support_sizes'], flush=True)
    finally:
        ledger.close()


# --------------------------------------------------------------------------- D
D_TARGETS = [
    ('plos_application_20261005', 'maintenance_fba_minimum_C9'),
    ('plos_application_20261005', 'maintenance_loopless_minimum_C9'),
    ('plos_application_20261005', 'maintenance_fba_C10_unseen_1'),
    ('plos_application_20261005', 'maintenance_fba_C11_unseen_4'),
    ('plos_application_20261005', 'maintenance_fba_C16_unseen_13'),
    ('plos_application_20261005', 'maintenance_loopless_C10_unseen_1'),
    ('plos_application_20261005', 'maintenance_loopless_C11_unseen_4'),
    ('plos_application_20261005', 'maintenance_fba_C16_EDD_present'),
    ('plos_application_refinement_20261005', 'pyruvate_export_fba_focused_minimum_C21'),
    ('plos_application_20261005', 'pyruvate_export_fba_C16_EDD_present'),
    ('plos_application_20261005', 'pyruvate_export_fba_C16_unseen_0'),
    ('plos_application_refinement_20261005', 'pyruvate_export_fba_C22_EDD_absent'),
    ('plos_application_refinement_20261005', 'pyruvate_export_fba_C23_EDD_absent'),
    ('plos_application_refinement_20261005', 'pyruvate_export_loopless_C22_EDD_absent'),
    ('plos_application_refinement_20261005', 'pyruvate_export_loopless_C23_EDD_absent'),
]


def floor_free(spec):
    """Replace a_j <-> (v_j >= eps or v_j <= -eps) by a_j <-> not(v_j = 0) for counted j."""
    out = deepcopy(spec)
    out.pop('sha256')
    eps = Fraction(spec['query']['epsilon'])
    counted = set(spec['query']['counted'])
    fixed = {j: Fraction(v) for j, v in spec['fixed'].items()}
    replaced, assertions = [], []
    for t in out['assertions']:
        if (t[0] == 'iff' and t[1][0] == 'boolvar' and t[1][1] in counted):
            j = t[1][1]
            if j in fixed:
                new = ['truth', fixed[j] != 0]
            else:
                expected = ['or', ['ge', ['var', j], num(eps)], ['le', ['var', j], num(-eps)]]
                if t[2] != expected:
                    raise ValueError('Unexpected activity assertion for ' + j + ': ' + json.dumps(t)[:300])
                new = ['not', ['eq', ['var', j], num(0)]]
            assertions.append(['iff', t[1], new]); replaced.append(j)
        else:
            assertions.append(t)
    active = [j for j in spec['active_names'] if j in counted]
    if sorted(replaced) != sorted(active):
        raise ValueError(f'Activity rewrite incomplete: {len(replaced)} of {len(active)}')
    out['assertions'] = assertions
    out['query'] = dict(out['query'], epsilon='0')
    out['activity_semantics'] = 'floor-free: a_j <-> v_j != 0 (no activity floor)'
    out['floor_free_source'] = {'spec_sha256': spec['sha256'], 'source_epsilon': spec['query']['epsilon'],
                                'activity_assertions_rewritten': len(replaced)}
    out['sha256'] = digest(out)
    return out


def experiment_d(args):
    targets = D_TARGETS[args.start:args.stop]
    inputs = [REPO / 'results/census' / census_folder(ph) / 'queries' / (k + '.json.gz') for ph, k in targets]
    folder, ledger = setup('D_floor_free_negatives', args.label, inputs,
                           REPO / 'results/census/maintenance_application/proof_tools')
    try:
        for phase, key0 in targets:
            if out_of_time():
                return
            key = key0 + '_floor_free'
            dest = folder / 'queries' / (key + '.json.gz')
            if dest.exists():
                continue
            arch = load(REPO / 'results/census' / census_folder(phase) / 'queries' / (key0 + '.json.gz'))
            q = arch['spec']['query']
            data = arch['data']
            spec0 = bool_prepare(data, q['counted'], Fraction(q['epsilon']), ceiling=q['ceiling'],
                                 unseen=q['unseen'], fixed_support=q['fixed_support'])
            if spec0['sha256'] != arch['spec']['sha256']:
                smoke_failure(f'Smoke failure: D could not reproduce archived spec for {key0}')
            if not arch['qualified_negative']:
                print('note: archived', key0, 'is not a qualified negative', flush=True)
            spec = floor_free(spec0)
            r = gate(folder, ledger, key=key, spec=spec, data=data, solver_sec=args.solver_sec)
            witnesses = []
            for point in r['points']:
                support = sorted(j for j in q['counted'] if Fraction(point[j]))
                floored = audit_point(data, point, q['counted'], Fraction(q['epsilon']), ceiling=q['ceiling'],
                                      unseen=q['unseen'], fixed_support=q['fixed_support'])
                if floored['valid'] and arch['qualified_negative']:
                    incident(f'{key}: floor-free point also satisfies the archived floored family that '
                             f'{key0} refuted (qualified)')
                small = sorted((abs(Fraction(point[j])), j) for j in support)[:5]
                witnesses.append({'point': point, 'support': support, 'support_size': len(support),
                                  'smallest_active_abs_flux': [[j, str(v), float(v)] for v, j in small],
                                  'satisfies_floored_family': floored['valid'], 'floored_failures': floored['failures']})
            row = {'key': key, 'archived_key': key0, 'archived_phase': phase,
                   'archived_qualified_negative': arch['qualified_negative'],
                   'ceiling': q['ceiling'], 'unseen_size': None if q['unseen'] is None else len(q['unseen']),
                   'excluded': arch.get('excluded_reactions', []), 'label': r['label'],
                   'agrees': r['label'] == 'qualified_negative' if arch['qualified_negative'] else None,
                   'z3': r['first']['status'], 'z3_sec': r['first'].get('native_sec'),
                   'cvc5': r['second']['status'] if r['second'] else None,
                   'cvc5_sec': r['second'].get('native_sec') if r['second'] else None,
                   'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                   'ethos_sec': r['proof_check'].get('wall_sec') if r['proof_check'] else None,
                   'archived_cvc5_sec': (arch['second'] or {}).get('native_sec'),
                   'witnesses': [{k: w[k] for k in ['support_size', 'smallest_active_abs_flux', 'satisfies_floored_family']}
                                 for w in witnesses]}
            save(dest, {'row': row, 'spec_query': spec['query'], 'floor_free_source': spec['floor_free_source'],
                        'result': r, 'witnesses': witnesses})
            print(key, brief(r), flush=True)
    finally:
        ledger.close()


# --------------------------------------------------------------------------- E
def experiment_e(args):
    from census_maintenance_application import CONFIG as MAINTENANCE_CONFIG, candidate_pool, checked_point, possible, task_data
    from census_publication_models import add_loopless
    from census_reference import Case
    from census_zero_elimination import derive
    parent = REPO / 'results/census/maintenance_application'
    refine = REPO / 'results/census/maintenance_refinement'
    plan = load(MAINTENANCE_CONFIG)
    source_path = REPO / plan['source_family']
    inputs = [MAINTENANCE_CONFIG, source_path, parent / 'frozen/maintenance_loopless.json.gz']
    inputs += [parent / 'unions' / f'maintenance_loopless_C{c}.json.gz' for c in [10, 11]]
    inputs += [parent / 'minima/maintenance_loopless.json', refine / 'minima/maintenance_loopless.json']
    folder, ledger = setup('E_atpm_loop_law', args.label, inputs, parent / 'proof_tools')
    epsilon = plan['epsilon']
    try:
        source = load(source_path)
        archived = load(parent / 'frozen/maintenance_loopless.json.gz')
        pool, _, _ = candidate_pool(source, plan)
        original = task_data(source, plan, 'maintenance')
        counted = source['case']['counted']
        restricted = set_bounds(original, {j: [0., 0.] for j in set(counted) - pool})
        bounds = {v['name']: (v['lb'], v['ub']) for v in restricted['variables']}
        rx = {j: (sto, *bounds[j]) for j, (sto, lb, ub) in source['case']['reactions'].items() if bounds[j] != (0., 0.)}
        order = tuple(j for j in counted if j in rx)
        # Smoke: the archived (ATPM-exempt) family must be rebuilt bit for bit.
        case0 = Case('maintenance_loopless', rx, order, ('ATPM', plan['source_native_atpm_bounds'][0]))
        un0 = add_loopless(restricted, case0, source['annotations'])
        red0, _ = derive(un0)
        if red0 != archived['data'] or un0 != archived['untightened_data']:
            smoke_failure('Smoke failure: E could not rebuild the archived maintenance_loopless family')
        print('smoke: archived ATPM-exempt loopless family rebuilt identically', flush=True)
        case1 = Case('maintenance_loopless', rx, order, ('__census_no_loop_law_exemption__', 0.))
        un1 = add_loopless(restricted, case1, source['annotations'])
        red1, cert1 = derive(un1)
        added = sorted({v['name'] for v in un1['variables']} - {v['name'] for v in un0['variables']})
        if added != ['LL_b_ATPM', 'LL_f_ATPM', 'LL_g_ATPM'] and not set(added) >= {'LL_f_ATPM', 'LL_g_ATPM'}:
            raise RuntimeError('Unexpected ATPM-inclusion difference: ' + str(added))
        b = {**archived, 'context': 'maintenance_loopless_atpm_in_loop_law', 'data': red1,
             'untightened_data': un1, 'zero_certificate': cert1,
             'loopless_reactions': sorted(set(archived['loopless_reactions']) | {'ATPM'}),
             'family_scope': archived['family_scope'] + '; ATPM included in the loop law'}
        save(folder / 'frozen' / (b['context'] + '.json.gz'), b)

        def q(key, ceiling=None, unseen=None, fixed_support=None):
            dest = folder / 'queries' / (key + '.json.gz')
            if dest.exists():
                return load(dest)
            spec = bool_prepare(red1, counted, epsilon, ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
            r = gate(folder, ledger, key=key, spec=spec, data=red1, solver_sec=args.solver_sec)
            witnesses = [checked_point(b, p, epsilon, ceiling, unseen=unseen, fixed_support=fixed_support) for p in r['points']]
            rep = {'key': key, 'label': r['label'], 'ceiling': ceiling,
                   'unseen': unseen, 'fixed_support': fixed_support, 'result': r, 'witnesses': witnesses,
                   'row': {'key': key, 'label': r['label'], 'z3': r['first']['status'],
                           'cvc5': r['second']['status'] if r['second'] else None,
                           'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                           'witness_supports': [w['support'] for w in witnesses]}}
            save(dest, rep)
            print(key, brief(r), [len(w['support']) for w in witnesses], flush=True)
            return rep

        summary = {}
        summary['minimum_C9'] = q('maintenance_loopless_atpm_minimum_C9', ceiling=9)['row']
        summary['minimum_C10'] = q('maintenance_loopless_atpm_minimum_C10', ceiling=10)['row']
        for c in [10, 11]:
            union = load(parent / 'unions' / f'maintenance_loopless_C{c}.json.gz')
            known, witnesses, recs = set(), [], []
            for i, w in enumerate(union['witnesses']):
                r = q(f'maintenance_loopless_atpm_C{c}_archived_support_{i}', ceiling=c, fixed_support=w['support'])
                recs.append(r['row'])
                for x in r['witnesses']:
                    witnesses.append(x); known.update(x['support'])
            residual = sorted(possible(b) - known)
            decisive = None
            for it in range(8):
                if not residual or out_of_time():
                    break
                r = q(f'maintenance_loopless_atpm_C{c}_unseen_{it}', ceiling=c, unseen=residual)
                recs.append(r['row'])
                if r['witnesses']:
                    for x in r['witnesses']:
                        witnesses.append(x); known.update(x['support'])
                    residual = sorted(possible(b) - known)
                    continue
                if r['label'] == 'qualified_negative':
                    decisive = r['key']
                break
            closed = decisive is not None or not residual
            summary[f'union_C{c}'] = {'a_minus': sorted(known), 'archived_a_minus': union['a_minus'],
                                      'same_as_archive': sorted(known) == sorted(union['a_minus']),
                                      'closed': closed, 'decisive': decisive, 'queries': recs}
            print('union C', c, len(known), 'archived', len(union['a_minus']), 'closed', closed, flush=True)
        save(folder / 'summary_E.json', summary)
    finally:
        ledger.close()


def experiment_e_ecoli(args):
    """E. coli ATP loopless families: re-run the targeted conditioned witnesses with ATPM in the loop law."""
    sys.path.insert(0, str(REPO / 'scripts/census'))
    from run_validation_targeted import fix_bounds, supports
    from census_publication_models import add_loopless
    from census_reference import Case
    from census_zero_elimination import derive
    parent = REPO / 'results/census/validation_campaign'
    targeted = REPO / 'results/census/validation_targeted'
    inputs = [parent / 'frozen' / f'atp_{c}{s}.json.gz' for c in ['native', 'glcd_unavailable'] for s in ['', '_loopless']]
    folder, ledger = setup('E_atpm_loop_law', args.label, inputs, targeted / 'proof_tools')
    summary = []
    try:
        built = {}
        for context in ['native', 'glcd_unavailable']:
            fba = load(parent / 'frozen' / f'atp_{context}.json.gz')
            arch = load(parent / 'frozen' / f'atp_{context}_loopless.json.gz')
            un = fba['untightened_data']
            bounds = {v['name']: (v['lb'], v['ub']) for v in un['variables']}
            rx = {j: (sto, *bounds[j]) for j, (sto, lb, ub) in fba['case']['reactions'].items() if bounds[j] != (0., 0.)}
            # The frozen bundle stores 'case' with sorted keys; restore the archived internal order.
            ll_order = [v['name'][5:] for v in arch['untightened_data']['variables'] if v['name'].startswith('LL_f_')]
            rx = {**{j: rx[j] for j in ll_order}, **{j: rx[j] for j in rx if j not in set(ll_order)}}
            order = tuple(j for j in fba['counted'] if j in rx)
            name = 'atp_' + context + '_loopless'
            un0 = add_loopless(un, Case(name, rx, order, tuple(fba['case']['requirement'])), fba['annotations'])
            red0, _ = derive(un0)
            if un0 != arch['untightened_data'] or red0 != arch['data']:
                smoke_failure('Smoke failure: could not rebuild archived ' + name)
            un1 = add_loopless(un, Case(name, rx, order, ('__census_no_loop_law_exemption__', 0.)), fba['annotations'])
            red1, cert1 = derive(un1)
            added = sorted({v['name'] for v in un1['variables']} - {v['name'] for v in un0['variables']})
            built[context] = {**arch, 'context': name + '_atpm', 'data': red1, 'untightened_data': un1,
                              'zero_certificate': cert1, 'loopless_reactions': sorted(set(arch['loopless_reactions']) | {fba['case']['requirement'][0]})}
            print('smoke: rebuilt', name, 'identically; ATPM inclusion adds', added, flush=True)
        for label, positive, ceiling, context in supports():
            b = built[context]
            physical = {j: Fraction(value) for j, value in positive['point'].items()}
            values = {j: str(value) for j, value in physical.items()}
            for v in b['data']['variables']:
                j = v['name']
                if j.startswith(('LL_f_', 'LL_b_')):
                    q = physical[j[5:]]
                    values[j] = str(int(q > 0 if j.startswith('LL_f_') else q < 0))
            try:
                d, certificate = fix_bounds(b['data'], values)
            except ValueError as error:
                summary.append({'key': label, 'label': 'ineligible', 'reason': str(error)}); continue
            for epsilon in [1e-7, 1e-6]:
                if out_of_time():
                    return
                if any(abs(physical[j]) < rat(epsilon) for j in b['counted'] if physical.get(j)):
                    continue
                key = f'ecoli_{label}_loopless_atpm_eps{epsilon}'
                dest = folder / 'queries' / (key + '.json.gz')
                if dest.exists():
                    summary.append(load(dest)['row']); continue
                spec = bool_prepare(d, b['counted'], epsilon, ceiling=ceiling)
                r = gate(folder, ledger, key=key, spec=spec, data=d, solver_sec=args.solver_sec)
                for point in r['points']:
                    for lab in ['data', 'untightened_data', 'original_data']:
                        dd = b[lab]
                        a = audit_point(dd, {v['name']: point[v['name']] for v in dd['variables']}, b['counted'], epsilon, ceiling=ceiling)
                        if not a['valid']:
                            incident(f'{key}: point fails {lab} audit')
                arch = load(targeted / 'queries' / f'{label}_loopless_eps{epsilon}.json.gz')
                row = {'key': key, 'label': r['label'], 'ceiling': ceiling, 'epsilon': epsilon,
                       'archived_label': 'exact_point' if arch['positives'] else 'qualified_negative' if arch['qualified_negative'] else 'unresolved',
                       'scope': 'conditioned on the recorded flux point', 'z3': r['first']['status'],
                       'cvc5': r['second']['status'] if r['second'] else None,
                       'ethos': r['proof_check']['status'] if r['proof_check'] else None}
                save(dest, {'row': row, 'spec_query': spec['query'], 'result': r})
                summary.append(row)
                print(key, brief(r), 'archived', row['archived_label'], flush=True)
        save(folder / 'summary_E_ecoli.json', summary)
    finally:
        ledger.close()


def experiment_c_requalify(args):
    """Re-qualify every C residual with the Boolean prefix-counter encoding (archived targeted follow-up encoding).

    Identical residual queries are solved once (cached by query sha256) and the result is attributed to every
    target that submitted that residual. This isolates the effect of the cardinality encoding on closure.
    """
    parent = REPO / 'results/census/validation_campaign'
    folder, ledger = setup('C_brave_vs_expansion', args.label, [], parent / 'proof_tools')
    solver_sec, checker_sec = [float(x) for x in args.requalify_limits.split(',')]
    bundles = {}
    try:
        while True:
            pending = []
            for p in sorted((folder / 'targets').glob('*.json.gz')):
                t = load(p)
                if t['residual_size']:
                    pending.append(t)
            done_any = False
            for t in pending:
                if out_of_time():
                    return
                b = bundles.setdefault(t['context'], load(parent / 'frozen' / (t['context'] + '.json.gz')))
                possible = {v['name'] for v in b['data']['variables'] if v['name'] in b['counted'] and (v['lb'], v['ub']) != (0., 0.)}
                residual = sorted(possible - set(t['discovery_a_minus']))
                spec = bool_prepare(b['data'], b['counted'], t['epsilon'], ceiling=t['absolute_ceiling'], unseen=residual)
                key = f"requalify_bool_{t['context']}_C{t['absolute_ceiling']}_{spec['sha256'][:16]}_q{int(solver_sec)}"
                dest = folder / 'requalify' / (key + '.json.gz')
                if dest.exists():
                    rep = load(dest)
                    if t['key'] not in rep['targets']:
                        rep['targets'].append(t['key']); save(dest, rep)
                    continue
                r = gate(folder, ledger, key=key, spec=spec, data=b['data'], solver_sec=solver_sec, checker_sec=checker_sec)
                pos = []
                for point in r['points']:
                    a = audit_point(b['original_data'], {v['name']: point[v['name']] for v in b['original_data']['variables']},
                                    b['counted'], t['epsilon'], ceiling=t['absolute_ceiling'], unseen=residual)
                    if not a['valid']:
                        incident(key + ': residual point fails native audit')
                    pos.append(a['support'])
                rep = {'key': key, 'targets': [t['key']], 'context': t['context'], 'ceiling': t['absolute_ceiling'],
                       'residual': residual, 'residual_size': len(residual), 'encoding': 'Boolean prefix counter',
                       'limits': r['limits'], 'label': r['label'], 'z3': r['first']['status'],
                       'z3_sec': r['first'].get('native_sec'), 'cvc5': r['second']['status'] if r['second'] else None,
                       'cvc5_sec': r['second'].get('native_sec') if r['second'] else None,
                       'ethos': r['proof_check']['status'] if r['proof_check'] else None,
                       'ethos_sec': r['proof_check'].get('wall_sec') if r['proof_check'] else None,
                       'positive_supports': pos, 'query_sha256': spec['sha256']}
                save(dest, rep)
                done_any = True
                print(key, brief(r), 'residual', len(residual), flush=True)
            alive = any(Path('/proc/' + line.split('\t')[0]).exists() for line in (PHASE / 'pids.txt').read_text().splitlines()
                        if '\tC_brave_vs_expansion\tc_b' in line)
            if not alive and not done_any:
                break
            if not done_any:
                time.sleep(30)
    finally:
        ledger.close()


# --------------------------------------------------------------------------- C
def experiment_c(args):
    from census_mixed_exact import prepare as mixed_prepare
    from census_process_queries_translation_audit import operation, solve as solve3, qualify_negative as qualify3
    parent = REPO / 'results/census/validation_campaign'
    plan = load(REPO / 'configs/census/validation_campaign.json')
    contexts = args.contexts.split(',')
    inputs = [REPO / 'configs/census/validation_campaign.json'] + [parent / 'frozen' / (c + '.json.gz') for c in contexts]
    inputs += sorted((parent / 'targets').glob('core_*_C3[47]_s[01]_*.json.gz'))
    folder, ledger = setup('C_brave_vs_expansion', args.label, inputs, parent / 'proof_tools')
    budget = float(args.budget)
    qual_settings = [(plan['qualification_solver_sec'], plan['checker_sec']), (60, 240)]
    methods = args.methods.split(',')

    def checked(b, point, epsilon, ceiling, unseen=None):
        result = audit_point(b['data'], point, b['counted'], epsilon, ceiling=ceiling, unseen=unseen)
        family = audit_point(b['untightened_data'], point, b['counted'], epsilon, ceiling=ceiling, unseen=unseen)
        projected = {v['name']: point[v['name']] for v in b['original_data']['variables']}
        native = audit_point(b['original_data'], projected, b['counted'], epsilon, ceiling=ceiling, unseen=unseen)
        if not all(r['valid'] for r in [result, family, native]):
            incident('C: exact positive does not lift to original rows')
        return {'point': point, 'support': result['support']}

    # Archived qualified residual exclusions on the same families (for contradiction checks).
    archived_excl = {}
    for p in sorted((parent / 'targets').glob('core_*_C3[47]_s[01]_*.json.gz')):
        t = load(p)
        qn = t.get('qualification') or {}
        if qn.get('qualified_negative'):
            archived_excl.setdefault((t['context'], t['absolute_ceiling']), set()).update(qn['spec']['query']['unseen'])
    for tq in sorted((REPO / 'results/census/validation_targeted/queries').glob('core_*_C3[47]_*.json.gz')):
        t = load(tq)
        if t['qualified_negative'] and t['spec']['query']['epsilon'] == str(rat(plan['comparison_epsilon'])):
            archived_excl.setdefault((t['context'], t['spec']['query']['ceiling']), set()).update(t['spec']['query']['unseen'])

    try:
        for context in contexts:
            b = load(parent / 'frozen' / (context + '.json.gz'))
            possible = {v['name'] for v in b['data']['variables'] if v['name'] in b['counted'] and (v['lb'], v['ub']) != (0., 0.)}
            for ceiling in ([int(x) for x in args.ceiling_list.split(',')] if args.ceiling_list else plan['comparison_ceilings']):
                for seed_value in ([int(x) for x in args.seed_list.split(',')] if args.seed_list else plan['comparison_seeds']):
                    order = methods if seed_value % 2 == 0 else list(reversed(methods))
                    for method in order:
                        if out_of_time():
                            return
                        key = f'{context}_C{ceiling}_s{seed_value}_{method}_B{int(budget)}'
                        dest = folder / 'targets' / (key + '.json.gz')
                        if dest.exists():
                            continue
                        epsilon = plan['comparison_epsilon']
                        t0 = time.perf_counter(); witnesses = []; known = set(); queries = []
                        raw_proposed = False; errors = []; n_queries = 0; stop_reason = None
                        if method == 'clingo_lpx_brave':
                            raw = operation({'kind': 'brave', 'data': b['data'], 'counted': b['counted'], 'epsilon': epsilon,
                                             'ceiling': ceiling, 'seed': seed_value}, ledger, folder=folder,
                                            key=key + '_brave', limit_sec=budget)
                            for update in raw.get('updates', []):
                                if update['audit']['valid']:
                                    witnesses.append(checked(b, update['point'], epsilon, ceiling))
                            known = {j for w in witnesses for j in w['support']}
                            raw_proposed = raw.get('proposed_closed', False); errors = raw.get('errors', [])
                            stop_reason = raw.get('status')
                            queries.append({'brave_status': raw.get('status'), 'killed_at_deadline': raw.get('killed_at_deadline'),
                                            'n_updates': len(raw.get('updates', [])), 'process_wall_sec': raw.get('process_wall_sec')})
                        else:
                            cap = None if method.startswith('census_expansion_') and 'uncapped' in method else plan['max_discovery_queries']
                            boolean = method == 'census_expansion_bool_uncapped'
                            prep = bool_prepare if boolean else mixed_prepare
                            slv = solve4 if boolean else solve3
                            query_sec = float(args.query_sec) if args.query_sec else plan['discovery_query_sec']
                            n = 0
                            while True:
                                if cap is not None and n >= cap:
                                    stop_reason = 'query_cap'; break
                                unseen = possible - known
                                if not unseen:
                                    raw_proposed = True; stop_reason = 'all_witnessed'; break
                                remaining = budget - (time.perf_counter() - t0)
                                if remaining <= 0:
                                    stop_reason = 'time_budget'; break
                                spec = prep(b['data'], b['counted'], epsilon, ceiling=ceiling, unseen=sorted(unseen))
                                remaining = budget - (time.perf_counter() - t0)
                                if remaining <= 0:
                                    stop_reason = 'time_budget'; break
                                first = slv(spec, b['data'], ledger, engine='z3', limit_sec=min(query_sec, remaining),
                                               key=key + '_discovery_' + str(n), folder=folder, seed=seed_value)
                                results = [first]
                                remaining = budget - (time.perf_counter() - t0)
                                if first['status'] not in {'sat', 'unsat'} and remaining > 0:
                                    results.append(slv(spec, b['data'], ledger, engine='cvc5',
                                                          limit_sec=min(query_sec, remaining),
                                                          key=key + '_fallback_' + str(n), folder=folder, seed=seed_value))
                                queries.append({'n': n, 'statuses': [r['status'] for r in results],
                                                'unseen_size': len(unseen),
                                                'elapsed_sec': time.perf_counter() - t0})
                                n += 1
                                accepted = [r for r in results if r.get('point') and r['audit']['valid']]
                                for r in accepted:
                                    w = checked(b, r['point'], epsilon, ceiling, sorted(unseen))
                                    witnesses.append(w); known.update(w['support'])
                                if accepted:
                                    continue
                                if any(r['status'] == 'unsat' for r in results):
                                    raw_proposed = True; stop_reason = 'proposed_unsat'
                                else:
                                    stop_reason = 'unknown_or_timeout'
                                break
                            n_queries = n
                        discovery_wall = time.perf_counter() - t0
                        discovery_inner = sorted(known)
                        for w in witnesses:
                            bad = set(w['support']) & archived_excl.get((context, ceiling), set())
                            if bad:
                                incident(f'C {key}: exact witness activates {sorted(bad)} that an archived qualified residual excluded')
                        quals = []
                        residual = sorted(possible - known)
                        for solver_sec, checker_sec in qual_settings:
                            if not residual:
                                quals.append({'solver_sec': solver_sec, 'checker_sec': checker_sec, 'closed': True,
                                              'reason': 'no residual'}); continue
                            q0 = time.perf_counter()
                            spec = mixed_prepare(b['data'], b['counted'], epsilon, ceiling=ceiling, unseen=residual)
                            if out_of_time():
                                quals.append({'solver_sec': solver_sec, 'checker_sec': checker_sec, 'closed': False,
                                              'reason': 'not run: phase deadline'}); continue
                            s_sec, c_sec = clamp(solver_sec, checker_sec)
                            qn = qualify3(spec, b['data'], ledger, folder=folder, key=key + f'_residual_q{solver_sec}',
                                          solver_sec=s_sec, checker_sec=c_sec, seed=seed_value)
                            pos = []
                            for r in [qn['first'], qn['second']]:
                                if r.get('point') and r['audit']['valid']:
                                    pos.append(checked(b, r['point'], epsilon, ceiling, residual)['support'])
                            for s in pos:
                                bad = set(s) & archived_excl.get((context, ceiling), set())
                                if bad:
                                    incident(f'C {key}: residual point activates archived-excluded {sorted(bad)}')
                            quals.append({'solver_sec': solver_sec, 'checker_sec': checker_sec,
                                          'residual_size': len(residual),
                                          'z3': qn['first']['status'], 'cvc5': qn['second']['status'],
                                          'z3_sec': qn['first'].get('native_sec'), 'cvc5_sec': qn['second'].get('native_sec'),
                                          'ethos': (qn['proof_check'] or {}).get('status'),
                                          'ethos_sec': (qn['proof_check'] or {}).get('wall_sec'),
                                          'qualified_negative': qn['qualified_negative'],
                                          'residual_positive_supports': pos,
                                          'closed': qn['qualified_negative'] or bool(pos and not (set(residual) - set().union(*map(set, pos)))),
                                          'wall_sec': time.perf_counter() - q0, 'query_sha256': spec['sha256']})
                        report = {'key': key, 'context': context, 'method': method, 'seed': seed_value,
                                  'absolute_ceiling': ceiling, 'epsilon': epsilon, 'discovery_budget_sec': budget,
                                  'discovery_query_cap': None if method != 'census_expansion' else plan['max_discovery_queries'],
                                  'discovery_a_minus': discovery_inner, 'discovery_inner_size': len(discovery_inner),
                                  'possible_size': len(possible), 'residual_size': len(residual),
                                  'discovery_proposed_closed': raw_proposed, 'discovery_stop_reason': stop_reason,
                                  'discovery_errors': errors, 'n_discovery_queries': n_queries, 'queries': queries,
                                  'discovery_wall_sec': discovery_wall, 'witness_supports': [w['support'] for w in witnesses],
                                  'qualification': quals,
                                  'closed_q20': quals[0]['closed'], 'closed_q60': quals[1]['closed']}
                        save(dest, report)
                        print(key, 'inner', len(discovery_inner), 'residual', len(residual), 'stop', stop_reason,
                              'disc', round(discovery_wall, 2), 'closed q20/q60', quals[0]['closed'], quals[1]['closed'], flush=True)
    finally:
        ledger.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', required=True, choices=list('ABCDE'))
    parser.add_argument('--label', required=True)
    parser.add_argument('--solver-sec', type=float, default=SOLVER_SEC)
    parser.add_argument('--deltas', default='0,0.001,1')
    parser.add_argument('--epsilons', default='1e-07,1e-06')
    parser.add_argument('--layers', default='fba')
    parser.add_argument('--ceilings', default='base,none,24,26,28,32,40')
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--stop', type=int, default=len(D_TARGETS))
    parser.add_argument('--contexts', default='core_fba,core_tfa')
    parser.add_argument('--budget', default='30')
    parser.add_argument('--methods', default='clingo_lpx_brave,census_expansion_uncapped')
    parser.add_argument('--bisect', action='store_true')
    parser.add_argument('--ecoli', action='store_true')
    parser.add_argument('--exempt-pinned', action='store_true')
    parser.add_argument('--pinned-fba', action='store_true')
    parser.add_argument('--requalify', action='store_true')
    parser.add_argument('--unconditioned', action='store_true')
    parser.add_argument('--strict-union', action='store_true')
    parser.add_argument('--query-sec', default=None)
    parser.add_argument('--ceiling-list', default=None)
    parser.add_argument('--seed-list', default=None)
    parser.add_argument('--max-union-queries', type=int, default=16)
    parser.add_argument('--requalify-limits', default='60,240')
    args = parser.parse_args()
    PHASE.mkdir(parents=True, exist_ok=True)
    if args.experiment == 'E' and args.ecoli:
        experiment_e_ecoli(args); return
    if args.experiment == 'C' and args.requalify:
        experiment_c_requalify(args); return
    if args.experiment == 'A' and args.strict_union:
        experiment_a_strict_union(args); return
    if args.experiment == 'A' and args.unconditioned:
        experiment_a_unconditioned(args); return
    if args.experiment == 'A' and args.pinned_fba:
        experiment_a_pinned(args); return
    {'A': experiment_a, 'B': experiment_b, 'C': experiment_c, 'D': experiment_d, 'E': experiment_e}[args.experiment](args)


if __name__ == '__main__':
    main()
