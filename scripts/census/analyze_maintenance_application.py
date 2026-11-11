#!/usr/bin/env python
"""Standard-library reconstruction of the independent-organism experiment."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction
import csv
import hashlib
import json
from pathlib import Path

from analyze_validation_campaign import ledger, proof
from census_boolean_cardinality import prepare
from census_mixed_exact import audit_point
from census_process_queries import load, save
from census_rational_smt import digest, rat
from census_smt_audit_fast import audit as audit_smt
from census_zero_elimination import replay

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'results/census/maintenance_application'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bound_change(data, changes):
    d = deepcopy(data)
    for v in d['variables']:
        if v['name'] in changes:
            v['lb'], v['ub'] = changes[v['name']]
    d['sha256'] = digest({k: v for k, v in d.items() if k != 'sha256'})
    return d


def lift(bundle, point, epsilon, ceiling=None, unseen=None, fixed_support=None):
    audits = {}
    for label in ['data', 'untightened_data', 'original_data']:
        data = bundle[label]
        x = {v['name']: point[v['name']] for v in data['variables']}
        audits[label] = audit_point(data, x, bundle['counted'], epsilon,
                                   ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
    if not all(a['valid'] for a in audits.values()):
        raise ValueError('Point fails the original full-family audit')
    return {'point': point, 'support': audits['data']['support'], 'audits': audits}


def possible(bundle):
    return {v['name'] for v in bundle['data']['variables']
            if v['name'] in bundle['counted'] and (v['lb'], v['ub']) != (0., 0.)}


def validate_families(protocol):
    plan = protocol['plan']; source = load(REPO / plan['source_family'])
    # The loopless row space and the pool rule must use the same stoichiometry
    # as the retained native physical balances, not an unchecked annotation.
    expected_rows = {}
    for j, (sto, _, _) in source['case']['reactions'].items():
        for metabolite, coefficient in sto.items():
            expected_rows.setdefault('stoich_' + metabolite, {})[j] = coefficient
    assert set(source['case']['reactions']) == {v['name'] for v in source['problem']['variables']}
    assert {row['name']: row['expression'] for row in source['problem']['constraints']} == expected_rows
    assert all(row['lb'] == row['ub'] == 0. for row in source['problem']['constraints'])
    anchors = set(plan['common_reaction_anchors'] + plan['putida_reaction_anchors'])
    mets = {m for j in anchors for m in source['case']['reactions'][j][0]}
    pool = {j for j in source['case']['counted'] if set(source['case']['reactions'][j][0]) <= mets}
    assert sorted(mets) == protocol['metabolite_set'] and len(pool) == protocol['candidate_size']
    assert source['info']['native_atpm_bounds'] == plan['source_native_atpm_bounds']
    bundles = {}
    for path in sorted((OUT / 'frozen').glob('*.json.gz')):
        b = load(path); variables = {v['name']: v for v in source['problem']['variables']}
        changes = {'ATPM': plan['source_native_atpm_bounds'],
                   'EX_co2_e': [0., variables['EX_co2_e']['ub']],
                   'EX_hco3_e': [0., variables['EX_hco3_e']['ub']]}
        if b['task'] == 'pyruvate_export':
            changes['EX_pyr_e'] = [plan['pyruvate_export_requirement'], variables['EX_pyr_e']['ub']]
        original = bound_change(source['problem'], changes)
        assert b['original_data'] == original
        assert b['counted'] == source['case']['counted']
        restricted = original if b['layer'] == 'full_fba' else bound_change(original, {j: [0., 0.] for j in set(b['counted']) - pool})
        assert b['pool'] == sorted(b['counted'] if b['layer'] == 'full_fba' else pool)
        if b['layer'] == 'loopless':
            # Independently rebuild every mathematical separating constraint.
            bounds = {v['name']: (v['lb'], v['ub']) for v in restricted['variables']}
            internal = [j for j in source['case']['reactions'] if bounds[j] != (0., 0.)
                        and not source['annotations'][j]['boundary'] and j != 'ATPM']
            metabolites = sorted({m for j in internal for m in source['case']['reactions'][j][0]})
            expected = deepcopy(restricted)
            expected['variables'] += [{'name': 'LL_mu_' + m, 'lb': None, 'ub': None, 'type': 'continuous'} for m in metabolites]
            for j in internal:
                sto = source['case']['reactions'][j][0]; lb, ub = bounds[j]
                f, rev, g = 'LL_f_' + j, 'LL_b_' + j, 'LL_g_' + j
                expected['variables'] += [{'name': f, 'lb': 0., 'ub': float(ub > 0), 'type': 'binary'},
                                          {'name': rev, 'lb': 0., 'ub': float(lb < 0), 'type': 'binary'},
                                          {'name': g, 'lb': None, 'ub': None, 'type': 'continuous'}]
                expected['constraints'] += [
                    {'name': 'LL_exclusive_' + j, 'expression': {f: 1., rev: 1.}, 'lb': None, 'ub': 1.},
                    {'name': 'LL_positive_' + j, 'expression': {j: 1., f: -max(0., ub)}, 'lb': None, 'ub': 0.},
                    {'name': 'LL_negative_' + j, 'expression': {j: 1., rev: -min(0., lb)}, 'lb': 0., 'ub': None},
                    {'name': 'LL_rowspace_' + j, 'expression': {g: 1., **{'LL_mu_' + m: -c for m, c in sto.items()}}, 'lb': 0., 'ub': 0.}]
                expected['indicators'] += [
                    {'name': 'LL_energy_forward_' + j, 'binary_variable': f, 'active_value': 1, 'expression': {g: 1.}, 'sense': '<=', 'rhs': -1.},
                    {'name': 'LL_energy_backward_' + j, 'binary_variable': rev, 'active_value': 1, 'expression': {g: 1.}, 'sense': '>=', 'rhs': 1.}]
            expected['name'] += '_loopless'
            # The archived native-layer builder uses default JSON separators;
            # neutral exact-query digests use compact separators.
            expected['sha256'] = hashlib.sha256(json.dumps(
                {k: v for k, v in expected.items() if k != 'sha256'},
                sort_keys=True, allow_nan=False).encode()).hexdigest()
            assert b['untightened_data'] == expected and b['loopless_reactions'] == sorted(internal)
        else:
            assert b['untightened_data'] == restricted
        assert replay(b['untightened_data'], b['zero_certificate']) == b['data']
        assert len(original['constraints']) == protocol['native_balance_rows']
        bundles[b['context']] = b
    assert len(bundles) == 6
    return bundles


def audit_phase(folder, bundles):
    protocol = load(folder / 'protocol.json')
    changes = [p for p, h in protocol['source_sha256'].items() if not (REPO / p).is_file() or sha(REPO / p) != h]
    accounting = ledger(folder)
    if not accounting['complete']:
        raise ValueError('Scientific ledger is incomplete')
    points = exports = 0
    for path in sorted((folder / 'requests').glob('*.json.gz')):
        req = load(path); result = load(folder / 'raw' / (req['key'] + '_worker.json.gz'))
        q = req['spec']['query']
        rebuilt = prepare(req['data'], q['counted'], Fraction(q['epsilon']), ceiling=q['ceiling'],
                          unseen=q['unseen'], fixed_support=q['fixed_support'])
        assert rebuilt == req['spec']
        if result.get('smt_file'):
            export = folder / result['smt_file']; assert sha(export) == result['smt_sha256']
            audit_smt(rebuilt, export.read_text()); exports += 1
        else:
            export = folder / 'artifacts' / (req['key'] + '_' + req['engine'] + '.smt2')
            if export.exists():
                audit_smt(rebuilt, export.read_text()); exports += 1
        if result.get('point'):
            a = audit_point(req['data'], result['point'], q['counted'], Fraction(q['epsilon']),
                            ceiling=q['ceiling'], unseen=q['unseen'], fixed_support=q['fixed_support'])
            assert a == result['audit'] and a['valid']; points += 1
    queries = {}
    for path in sorted((folder / 'queries').glob('*.json.gz')):
        r = load(path); b = bundles[r['context']]; q = r['spec']['query']
        expected = b['data'] if not r['excluded_reactions'] else bound_change(b['data'], {j: [0., 0.] for j in r['excluded_reactions']})
        assert r['data'] == expected
        assert q['counted'] == ([] if r['base_only'] else sorted(b['counted']))
        rebuilt = prepare(r['data'], q['counted'], Fraction(q['epsilon']),
                          ceiling=q['ceiling'], unseen=q['unseen'], fixed_support=q['fixed_support'])
        assert r['spec'] == rebuilt
        for result in [r['first']] + ([r['second']] if r['second'] else []):
            assert result == load(REPO / result['worker_output'])
            request = load(REPO / result['worker_input'])
            assert request['data'] == r['data'] and request['spec'] == r['spec']
            assert result['query_sha256'] == r['spec']['sha256']
        accepted, physical = [], []
        for result in [r['first']] + ([r['second']] if r['second'] else []):
            if result.get('point') and result['audit']['valid']:
                try:
                    w = lift(b, result['point'], Fraction(q['epsilon']), q['ceiling'], q['unseen'], q['fixed_support'])
                except ValueError:
                    assert r['base_only']; physical.append(result['point'])
                else:
                    assert not any(Fraction(w['point'][j]) for j in r['excluded_reactions'])
                    accepted.append(w)
        assert accepted == r['positives'] and physical == r['physical_only_points']
        if r['qualified_negative']:
            proof(r, folder)
        queries[r['key']] = r
    return {'source_changes': changes, 'ledger': accounting, 'points_checked': points,
            'smt_exports_checked': exports, 'queries': queries}


def projects(parent, child):
    if parent['counted'] != child['counted']:
        return False
    a, b = parent['untightened_data'], child['untightened_data']
    variables = {v['name']: v for v in b['variables']}
    rows = {r['name']: r for r in b['constraints']}
    indicators = {r['name']: r for r in b['indicators']}
    for v in a['variables']:
        w = variables.get(v['name'])
        if not w or w['type'] != v['type']:
            return False
        for key in ['lb', 'ub']:
            if v[key] is not None and (w[key] is None or
                (rat(w[key]) < rat(v[key]) if key == 'lb' else rat(w[key]) > rat(v[key]))):
                return False
    return all(rows.get(r['name']) == r for r in a['constraints']) and all(indicators.get(r['name']) == r for r in a['indicators'])


def main():
    protocol = load(OUT / 'protocol.json'); plan = protocol['plan']
    bundles = validate_families(protocol); audit = audit_phase(OUT, bundles)
    queries = audit['queries']; unions = []
    for path in sorted((OUT / 'unions').glob('*.json.gz')):
        r = load(path); b = bundles[r['context']]; known = set()
        for w in r['witnesses']:
            assert lift(b, w['point'], r['epsilon'], r['absolute_ceiling']) == w
            known.update(w['support'])
        assert r['a_minus'] == sorted(known)
        decisive = r['decisive_negative_query']
        if decisive:
            q = queries[decisive]
            assert q['qualified_negative'] and q['spec']['query']['ceiling'] == r['absolute_ceiling']
            assert possible(b) - known <= set(q['spec']['query']['unseen'])
        closed = bool(decisive) or known == possible(b)
        assert closed == r['union_closed'] and r['a_plus'] == sorted(known if closed else possible(b))
        unions.append({k: r[k] for k in ['key', 'context', 'absolute_ceiling', 'epsilon', 'a_minus', 'a_plus', 'union_closed', 'decisive_negative_query']})
        new_inner = set()
        for w in r['witnesses']:
            try:
                new_inner.update(lift(b, w['point'], plan['sensitivity_epsilon'], r['absolute_ceiling'])['support'])
            except ValueError:
                pass
        assert rat(plan['sensitivity_epsilon']) >= rat(r['epsilon'])
        unions.append({'key': r['key'] + '_higher_floor', 'context': r['context'],
                       'absolute_ceiling': r['absolute_ceiling'], 'epsilon': plan['sensitivity_epsilon'],
                       'a_minus': sorted(new_inner), 'a_plus': r['a_plus'],
                       'union_closed': sorted(new_inner) == r['a_plus'],
                       'basis': 'Fresh complete-point audits and inclusion in the qualified lower-floor family'})
    minima = []
    for path in sorted((OUT / 'minima').glob('*.json')):
        m = load(path); local = [queries[k] for k in m['queries']]
        witnesses = [w for r in local for w in r['positives']]
        lower = max([0] + [r['spec']['query']['ceiling'] + 1 for r in local if r['qualified_negative'] and r['spec']['query']['fixed_support'] is None])
        upper = min((len(w['support']) for w in witnesses), default=None)
        assert (lower, upper) == (m['minimum_lower'], m['minimum_upper'])
        assert m['qualified_minimum'] == (upper is not None and lower == upper)
        assert sorted(witnesses, key=lambda w: (len(w['support']), w['support'])) == m['witnesses']
        minima.append({k: m[k] for k in ['context', 'minimum_lower', 'minimum_upper', 'qualified_minimum', 'decisive_negative_queries']})
    decisions = []
    for task in plan['tasks']:
        for layer in plan['layers']:
            context = task + '_' + layer; stem = context + '_C' + str(plan['common_ceiling'])
            present, absent = queries[stem + '_EDD_present'], queries[stem + '_EDD_absent']
            nonempty = bool(present['positives'] or absent['positives'])
            state = 'empty family' if present['qualified_negative'] and absent['qualified_negative'] else \
                    'budget-required' if present['positives'] and absent['qualified_negative'] else \
                    'excluded participant' if absent['positives'] and present['qualified_negative'] else \
                    'optional' if present['positives'] and absent['positives'] else 'unresolved'
            decisions.append({'context': context, 'absolute_ceiling': plan['common_ceiling'],
                              'EDD_present_witnessed': bool(present['positives']), 'EDD_present_excluded': present['qualified_negative'],
                              'EDD_absent_witnessed': bool(absent['positives']), 'EDD_absent_excluded': absent['qualified_negative'],
                              'nonempty_witnessed': nonempty, 'classification': state,
                              'queries': [present['key'], absent['key']]})
    full = []
    for task in plan['tasks']:
        r = queries[task + '_full_fba_EDD_absent_no_budget']
        full.append({'context': r['context'], 'EDD_absent_witnessed': bool(r['positives']),
                     'support_sizes': [len(w['support']) for w in r['positives']],
                     'qualified_negative': r['qualified_negative'], 'query': r['key'],
                     'scope': 'Full native FBA, no cardinality budget; accepted points pass the full counted activity-floor audit'})
    report = {'qualification_passed': not audit['source_changes'], 'source_changes': audit['source_changes'], 'errors': [],
              'plan': plan, 'candidate_size': protocol['candidate_size'], 'native_counted_size': protocol['native_counted_size'],
              'native_balance_rows': protocol['native_balance_rows'], 'minima': minima, 'unions': unions,
              'decisions': decisions, 'full_family_checks': full, 'ledger': audit['ledger'],
              'exact_points_checked': audit['points_checked'], 'exported_smt_queries_checked': audit['smt_exports_checked'],
              'n_queries': len(queries), 'qualified_negative_queries': [k for k, r in queries.items() if r['qualified_negative']],
              'solver_library_required_for_reanalysis': False,
              'scope': 'Independent-organism task comparison in a predeclared central-metabolite family. Full native rows retained. Larger-family negatives, physiological pathway usage and gene essentiality are not inferred.'}
    save(OUT / 'summary.json', report)
    print('Application reanalysis passed', report['qualification_passed'], 'queries', len(queries),
          'points', audit['points_checked'], 'SMT exports', audit['smt_exports_checked'])


if __name__ == '__main__':
    main()
