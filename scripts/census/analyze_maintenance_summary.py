#!/usr/bin/env python
"""Independently combine task evidence without expanding any negative scope."""
from copy import deepcopy
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from analyze_maintenance_application import (REPO, audit_phase, bound_change, lift,
                                      possible, projects, sha, validate_families)
from census_process_queries import load, save
from census_rational_smt import rat
from census_zero_elimination import replay

PARENT = REPO / 'results/census/maintenance_application'
FOCUSED = REPO / 'results/census/maintenance_refinement'
OUT = REPO / 'results/census/maintenance_summary'


def separating_layer(data, reactions, annotations):
    """Reconstruct the loopless mathematics without loading a solver package."""
    expected = deepcopy(data)
    bounds = {v['name']: (v['lb'], v['ub']) for v in data['variables']}
    internal = [j for j in reactions if bounds[j] != (0., 0.)
                and not annotations[j]['boundary'] and j != 'ATPM']
    metabolites = sorted({m for j in internal for m in reactions[j][0]})
    expected['variables'] += [{'name': 'LL_mu_' + m, 'lb': None, 'ub': None, 'type': 'continuous'} for m in metabolites]
    for j in internal:
        sto = reactions[j][0]; lb, ub = bounds[j]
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
    expected['sha256'] = hashlib.sha256(json.dumps(
        {k: v for k, v in expected.items() if k != 'sha256'}, sort_keys=True, allow_nan=False).encode()).hexdigest()
    return expected, sorted(internal)


def extension_families(bundles, parent_queries):
    result = {}
    for task in ['maintenance', 'pyruvate_export']:
        name = task + '_full_EDD_free_loopless_extension'
        path = FOCUSED / 'frozen' / (name + '.json.gz')
        if not path.exists():
            continue
        b = load(path); source = bundles[task + '_full_fba']
        q = parent_queries[task + '_full_fba_EDD_absent_no_budget']
        support = q['positives'][0]['support']
        restricted = bound_change(source['original_data'], {j: [0., 0.] for j in set(source['counted']) - set(support)})
        expected, internal = separating_layer(restricted, source['case']['reactions'], source['annotations'])
        assert b['original_data'] == source['original_data']
        assert b['counted'] == source['counted'] and b['pool'] == support
        assert b['conditioning_source'] == q['key'] and b['layer'] == 'loopless'
        assert b['untightened_data'] == expected and b['loopless_reactions'] == internal
        assert replay(expected, b['zero_certificate']) == b['data']
        result[name] = b
    return result


def unrestricted_loopless_certificate(bundle, point, epsilon):
    """Check one global separating potential for all nonzero native fluxes."""
    w = lift(bundle, point, epsilon)
    checked = []
    for j, (sto, _, _) in bundle['case']['reactions'].items():
        flux = Fraction(point[j])
        if not flux or bundle['annotations'][j]['boundary'] or j == 'ATPM':
            continue
        g = sum((rat(c) * Fraction(point.get('LL_mu_' + m, '0')) for m, c in sto.items()), Fraction(0))
        assert (g <= -1 if flux > 0 else g >= 1), 'Invalid native separating energy: ' + j
        checked.append(j)
    assert not Fraction(point['EDD'])
    assert set(w['support']) - {'ATPM'} == set(checked)
    return {'valid': True, 'support': w['support'], 'support_size': len(w['support']),
            'native_balance_rows': len(bundle['original_data']['constraints']),
            'nonzero_internal_reactions_checked': len(checked),
            'potential_sha256': hashlib.sha256(json.dumps(
                {k: v for k, v in point.items() if k.startswith('LL_mu_')}, sort_keys=True).encode()).hexdigest(),
            'scope': 'Complete native physical point and global separating potentials; zero internal fluxes impose no strict energy sign. This is a loopless witness, not a measured Gibbs-energy fit.'}


def whole_negative(query):
    q = query['spec']['query']
    return (query['qualified_negative'] and q['ceiling'] is not None and
            q['unseen'] is None and q['fixed_support'] is None and
            not query['excluded_reactions'] and not query['base_only'])


def main():
    parent_protocol = load(PARENT / 'protocol.json')
    primary = load(PARENT / 'summary.json')
    assert primary['qualification_passed']
    bundles = validate_families(parent_protocol)
    print('Reconstructed six primary native/task families', flush=True)
    parent_audit = audit_phase(PARENT, bundles)
    print('Audited primary queries, complete points and refutations', flush=True)
    parent_queries = parent_audit['queries']
    bundles.update(extension_families(bundles, parent_queries))
    focused_audit = audit_phase(FOCUSED, bundles)
    print('Audited focused queries and support extensions', flush=True)
    focused_queries = focused_audit['queries']
    focused_plan = load(FOCUSED / 'protocol.json')['plan']
    plan = parent_protocol['plan']; epsilon = plan['epsilon']
    contexts = [t + '_' + layer for t in plan['tasks'] for layer in plan['layers']]
    records = [(PARENT.name + '/' + k, q) for k, q in parent_queries.items()]
    records += [(FOCUSED.name + '/' + k, q) for k, q in focused_queries.items()]
    raw_unions = [load(p) for p in sorted((PARENT / 'unions').glob('*.json.gz'))]

    # Reconstruct primary minimum evidence, including subsequently closed empty
    # absolute-ceiling unions; never promote a fixed-support negative globally.
    parent_lower = {c: 0 for c in contexts}
    for c in contexts:
        target = bundles[c]
        for m in primary['minima']:
            if projects(bundles[m['context']], target):
                parent_lower[c] = max(parent_lower[c], m['minimum_lower'])
        for r in raw_unions:
            if r['union_closed'] and not r['a_plus'] and projects(bundles[r['context']], target):
                parent_lower[c] = max(parent_lower[c], r['absolute_ceiling'] + 1)
        assert focused_plan['initial_bounds'][c]['lower'] <= parent_lower[c]

    focused_minima = {}
    for c in contexts:
        m = load(FOCUSED / 'minima' / (c + '.json'))
        target = bundles[c]
        initial = [lift(target, w['point'], epsilon) for q in parent_queries.values()
                   if q['context'] == c for w in q['positives']]
        local = [focused_queries[k] for k in m['queries']]
        expected = initial + [w for q in local for w in q['positives']]
        lower = focused_plan['initial_bounds'][c]['lower']
        if c.endswith('_loopless'):
            fba = focused_minima[c.removesuffix('_loopless') + '_fba']
            assert projects(bundles[c.removesuffix('_loopless') + '_fba'], target)
            lower = max(lower, fba['minimum_lower'])
        lower = max([lower] + [q['spec']['query']['ceiling'] + 1 for q in local if whole_negative(q)])
        upper = min((len(w['support']) for w in expected), default=None)
        assert m['witnesses'] == sorted(expected, key=lambda w: (len(w['support']), w['support']))
        assert (lower, upper) == (m['minimum_lower'], m['minimum_upper'])
        assert m['qualified_minimum'] == (upper is not None and lower == upper)
        focused_minima[c] = m

    # Pool only witnesses that pass a fresh audit in the actual target family.
    # Projection permits child positives in their parent, never the reverse.
    candidates = []
    for key, q in records:
        for w in q['positives']:
            candidates.append((key, bundles[q['context']], w['point']))
    accepted = {}
    for c in contexts:
        for eps in [epsilon, plan['sensitivity_epsilon']]:
            points, seen = [], set()
            target = bundles[c]
            for key, source, point in candidates:
                if not projects(target, source):
                    continue
                identity = hashlib.sha256(json.dumps(point, sort_keys=True).encode()).hexdigest()
                if identity in seen:
                    continue
                seen.add(identity)
                try:
                    w = lift(target, point, eps)
                except (ValueError, KeyError):
                    continue
                points.append({'source': key, 'support': w['support'], 'point_sha256': identity})
            accepted[c, eps] = points
            print('Fresh target audits', c, eps, len(points), flush=True)

    minima = []
    for c in contexts:
        for eps in [epsilon, plan['sensitivity_epsilon']]:
            target = bundles[c]; lower = 0; basis = []
            for source_c, m in focused_minima.items():
                if projects(bundles[source_c], target):
                    lower = max(lower, m['minimum_lower']); basis.append('focused minimum: ' + source_c)
            for key, q in records:
                qq = q['spec']['query']
                if whole_negative(q) and rat(qq['epsilon']) <= rat(eps) and projects(bundles[q['context']], target):
                    lower = max(lower, qq['ceiling'] + 1); basis.append(key)
            for r in raw_unions:
                if r['union_closed'] and not r['a_plus'] and projects(bundles[r['context']], target):
                    lower = max(lower, r['absolute_ceiling'] + 1); basis.append('empty union: ' + r['key'])
            upper = min((len(w['support']) for w in accepted[c, eps]), default=None)
            assert upper is None or lower <= upper
            minima.append({'context': c, 'task': bundles[c]['task'], 'layer': bundles[c]['layer'],
                           'epsilon': eps, 'minimum_lower': lower, 'minimum_upper': upper,
                           'qualified_minimum': upper is not None and lower == upper,
                           'lower_basis': sorted(set(basis))})

    def union(c, ceiling, eps):
        target = bundles[c]; witnesses = [w for w in accepted[c, eps] if len(w['support']) <= ceiling]
        inner = {j for w in witnesses for j in w['support']}; outer = possible(target); basis = []
        for r in raw_unions:
            if r['union_closed'] and r['absolute_ceiling'] >= ceiling and rat(r['epsilon']) <= rat(eps) and projects(bundles[r['context']], target):
                outer &= set(r['a_plus']); basis.append('closed parent: ' + r['key'])
        for key, q in records:
            qq = q['spec']['query']
            if (q['qualified_negative'] and qq['ceiling'] is not None and qq['ceiling'] >= ceiling
                and rat(qq['epsilon']) <= rat(eps) and not q['excluded_reactions']
                and qq['fixed_support'] is None and not q['base_only'] and projects(bundles[q['context']], target)):
                if qq['unseen'] is not None:
                    outer -= set(qq['unseen']); basis.append(key)
                else:
                    outer.clear(); basis.append(key)
        assert inner <= outer, (c, ceiling, eps, inner - outer)
        return {'context': c, 'task': target['task'], 'layer': target['layer'], 'absolute_ceiling': ceiling,
                'epsilon': eps, 'participants': sorted(inner), 'outer': sorted(outer),
                'inner_size': len(inner), 'outer_size': len(outer), 'union_closed': inner == outer,
                'witness_sources': sorted({w['source'] for w in witnesses}), 'outer_basis': sorted(set(basis))}

    unions = []
    shared_task_ceilings = {r['absolute_ceiling'] for r in raw_unions if r['context'].startswith('pyruvate_export_')}
    shared_task_ceilings |= {q['spec']['query']['ceiling'] for q in focused_queries.values()
                            if q['context'].startswith('pyruvate_export_') and
                            ('_EDD_present' in q['key'] or '_EDD_absent' in q['key'])}
    for c in contexts:
        ceilings = {r['absolute_ceiling'] for r in raw_unions if r['context'] == c}
        ceilings |= {q['spec']['query']['ceiling'] for q in focused_queries.values()
                     if q['context'] == c and ('_EDD_present' in q['key'] or '_EDD_absent' in q['key'])}
        # Matched-budget task interpretations can follow from audited child
        # positives in the parent; no additional native query is implied.
        if c.startswith('maintenance_'):
            ceilings |= shared_task_ceilings
        for ceiling in sorted(ceilings):
            for eps in [epsilon, plan['sensitivity_epsilon']]:
                unions.append(union(c, ceiling, eps))

    decisions = []
    for u in unions:
        c, ceiling, eps = u['context'], u['absolute_ceiling'], u['epsilon']; target = bundles[c]
        witnesses = [w for w in accepted[c, eps] if len(w['support']) <= ceiling]
        present = any('EDD' in w['support'] for w in witnesses)
        absent = any('EDD' not in w['support'] for w in witnesses)
        present_negative = 'EDD' not in u['outer']; absent_negative = False; basis = []
        for key, q in records:
            qq = q['spec']['query']
            if (not q['qualified_negative'] or qq['ceiling'] is None or qq['ceiling'] < ceiling
                or rat(qq['epsilon']) > rat(eps) or qq['fixed_support'] is not None
                or not projects(bundles[q['context']], target)):
                continue
            if q['excluded_reactions'] == ['EDD'] and qq['unseen'] is None:
                absent_negative = True; basis.append(key)
        empty = u['union_closed'] and not u['outer']
        if empty:
            present_negative = absent_negative = True
        assert not (present and present_negative) and not (absent and absent_negative)
        state = ('empty family' if empty else 'budget-required' if present and absent_negative else
                 'excluded participant' if absent and present_negative else 'optional' if present and absent else 'unresolved')
        decisions.append({'context': c, 'task': target['task'], 'layer': target['layer'],
                          'absolute_ceiling': ceiling, 'epsilon': eps, 'classification': state,
                          'EDD_present_witnessed': present, 'EDD_present_excluded': present_negative,
                          'EDD_absent_witnessed': absent, 'EDD_absent_excluded': absent_negative,
                          'nonempty_witnessed': bool(witnesses), 'absence_negative_basis': sorted(set(basis))})

    full_checks = []
    for task in plan['tasks']:
        q = parent_queries[task + '_full_fba_EDD_absent_no_budget']
        row = {'task': task, 'fba_EDD_absent_witnessed': bool(q['positives']),
               'fba_support_sizes': [len(w['support']) for w in q['positives']], 'fba_query': q['key'],
               'loopless_EDD_absent_witnessed': False, 'loopless_certificates': [],
               'scope': 'No cardinality budget; positives apply to the unrestricted native model. Candidate-family and fixed-support negatives do not.'}
        name = task + '_full_EDD_free_loopless_extension'
        ext = focused_queries.get(name + '_positive')
        if ext:
            certificates = [unrestricted_loopless_certificate(bundles[name], w['point'], epsilon) for w in ext['positives']]
            row.update(loopless_EDD_absent_witnessed=bool(certificates), loopless_certificates=certificates,
                       extension_qualified_negative=ext['qualified_negative'], extension_query=ext['key'],
                       extension_negative_scope='Selected support only')
        full_checks.append(row)

    primary_old = load(REPO / 'results/census/validation_summary/summary.json')
    assert primary_old['qualification_passed'] and primary_old['all_ledgers_closed']
    ledgers = [parent_audit['ledger'], focused_audit['ledger']]
    changes = sorted(set(parent_audit['source_changes'] + focused_audit['source_changes']))
    report = {'qualification_passed': not changes, 'source_changes': changes, 'errors': [],
              'candidate_size': parent_protocol['candidate_size'], 'native_counted_size': parent_protocol['native_counted_size'],
              'native_balance_rows': parent_protocol['native_balance_rows'], 'minima': minima, 'unions': unions,
              'decisions': decisions, 'full_family_checks': full_checks,
              'primary_raw_minima': primary['minima'], 'ledgers': ledgers,
              'all_ledgers_closed': all(r['complete'] for r in ledgers),
              'reserved_operations': sum(r['reserved_operations'] for r in ledgers),
              'native_solver_api_calls': sum(r['native_solver_api_calls'] for r in ledgers),
              'external_proof_checks': sum(r['external_proof_checks'] for r in ledgers),
              'exact_points_checked': parent_audit['points_checked'] + focused_audit['points_checked'],
              'exported_smt_queries_checked': parent_audit['smt_exports_checked'] + focused_audit['smt_exports_checked'],
              'new_qualified_negative_queries': [key for key, q in records if q['qualified_negative']],
              'parent_application_summary_sha256': sha(PARENT / 'summary.json'),
              'parent_validation_summary_sha256': sha(REPO / 'results/census/validation_summary/summary.json'),
              'solver_library_required_for_reanalysis': False,
              'scope': 'Declared task and budget participation in an independent organism; independently checked full-row points, model inclusions and query-bound refutations. No physiological pathway-use, gene-essentiality, generic union-priority or universal speed claim.'}
    OUT.mkdir(parents=True, exist_ok=True); save(OUT / 'summary.json', report)
    if changes:
        raise RuntimeError('Frozen scientific inputs changed: ' + str(changes))
    print('Maintenance application qualification passed; operations', report['reserved_operations'], flush=True)
    for m in minima:
        print('minimum', m['context'], m['epsilon'], m['minimum_lower'], m['minimum_upper'])
    for d in decisions:
        if d['epsilon'] == epsilon:
            print('EDD', d['context'], d['absolute_ceiling'], d['classification'])


if __name__ == '__main__':
    main()
