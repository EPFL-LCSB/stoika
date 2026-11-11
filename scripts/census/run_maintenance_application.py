#!/usr/bin/env python
"""Bounded exact task-specific participation study in P. putida."""
import argparse
from fractions import Fraction

from census_boolean_cardinality import prepare
from census_ledger import CensusLedger
from census_mixed_exact import audit_point
from census_maintenance_application import CONFIG, OUT, REPO, checked_point, freeze, possible, set_bounds
from census_process_queries import load, save, solve
from census_rational_smt import check_proof, negative_qualified


def query(bundle, plan, ledger, *, key, ceiling=None, unseen=None, fixed_support=None,
          excluded=None, base_only=False):
    dest = OUT / 'queries' / (key + '.json.gz')
    if dest.exists():
        return load(dest)
    data = bundle['data']
    if excluded:
        data = set_bounds(data, {j: [0., 0.] for j in excluded})
    counted = [] if base_only else bundle['counted']
    spec = prepare(data, counted, plan['epsilon'], ceiling=ceiling,
                   unseen=unseen, fixed_support=fixed_support)
    limit = plan['full_solver_sec'] if base_only else plan['solver_sec']
    first = solve(spec, data, ledger, engine='z3', limit_sec=limit, key=key, folder=OUT)
    second = check = None
    if first['status'] != 'sat' or not first['audit']['valid']:
        second = solve(spec, data, ledger, engine='cvc5', limit_sec=limit, key=key, folder=OUT)
        if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
            check = check_proof(second, ledger, folder=OUT, key=key, limit_sec=plan['checker_sec'])
    qualified = bool(second and check and negative_qualified(first, second, check))
    positives, physical_only = [], []
    for result in [first] + ([second] if second else []):
        if result.get('point') and result['audit']['valid']:
            try:
                positive = checked_point(bundle, result['point'], plan['epsilon'], ceiling,
                                         unseen=unseen, fixed_support=fixed_support)
            except ValueError:
                if not base_only:
                    raise
                physical_only.append(result['point'])
            else:
                if excluded and any(Fraction(positive['point'][j]) for j in excluded):
                    raise ValueError('Excluded reaction has nonzero flux')
                positives.append(positive)
    report = {'key': key, 'context': bundle['context'], 'data': data, 'spec': spec,
              'first': first, 'second': second, 'proof_check': check,
              'qualified_negative': qualified, 'positives': positives,
              'physical_only_points': physical_only, 'excluded_reactions': excluded or [],
              'base_only': base_only, 'family_file': str((OUT / 'frozen' / (bundle['context'] + '.json.gz')).relative_to(REPO)),
              'negative_scope': 'fixed-support subfamily' if fixed_support is not None else
                                'reaction-absent subfamily' if excluded else 'declared queried family'}
    save(dest, report)
    print(key, first['status'], second['status'] if second else '-',
          'exact_points', len(positives), 'qualified_negative', qualified, flush=True)
    return report


def minimise(bundle, plan, ledger):
    dest = OUT / 'minima' / (bundle['context'] + '.json')
    if dest.exists():
        return load(dest)
    records, witnesses = [], []
    if bundle['layer'] == 'loopless':
        parent = load(OUT / 'minima' / (bundle['task'] + '_fba.json'))
        if parent['witnesses']:
            support = parent['witnesses'][0]['support']
            r = query(bundle, plan, ledger, key=bundle['context'] + '_support_extension',
                      ceiling=len(support), fixed_support=support)
            records.append(r['key']); witnesses += r['positives']
    if not witnesses:
        r = query(bundle, plan, ledger, key=bundle['context'] + '_initial_C' + str(plan['initial_minimum_ceiling']),
                  ceiling=plan['initial_minimum_ceiling'])
        records.append(r['key']); witnesses += r['positives']
    lower = 0
    upper = min((len(w['support']) for w in witnesses), default=None)
    decisive = []
    for iteration in range(plan['maximum_minimum_queries']):
        if upper is None or lower >= upper:
            break
        ceiling = (lower + upper - 1) // 2
        r = query(bundle, plan, ledger, key=bundle['context'] + '_minimum_C' + str(ceiling), ceiling=ceiling)
        records.append(r['key'])
        if r['positives']:
            witnesses += r['positives']; upper = min(upper, *(len(w['support']) for w in r['positives']))
        elif r['qualified_negative']:
            lower = ceiling + 1; decisive.append(r['key'])
        else:
            break
    witnesses.sort(key=lambda w: (len(w['support']), w['support']))
    r = {'context': bundle['context'], 'minimum_lower': lower, 'minimum_upper': upper,
         'qualified_minimum': upper is not None and lower == upper,
         'queries': records, 'decisive_negative_queries': decisive, 'witnesses': witnesses}
    save(dest, r)
    print(bundle['context'], 'minimum interval', lower, upper, flush=True)
    return r


def union(bundle, plan, ledger, ceiling, seeds):
    key = bundle['context'] + '_C' + str(ceiling)
    dest = OUT / 'unions' / (key + '.json.gz')
    if dest.exists():
        return load(dest)
    witnesses, known = [], set()
    for point in seeds:
        try:
            w = checked_point(bundle, point, plan['epsilon'], ceiling)
        except ValueError:
            continue
        if not set(w['support']) <= known:
            witnesses.append(w); known.update(w['support'])
    queries = []; decisive = None
    for iteration in range(plan['max_union_queries']):
        unseen = sorted(possible(bundle) - known)
        if not unseen:
            break
        r = query(bundle, plan, ledger, key=key + '_unseen_' + str(iteration), ceiling=ceiling, unseen=unseen)
        queries.append(r['key'])
        for w in r['positives']:
            if not set(w['support']) - known:
                raise RuntimeError('Residual positive does not extend the union')
            witnesses.append(w); known.update(w['support'])
        if r['qualified_negative']:
            decisive = r['key']; break
        if not r['positives']:
            break
    closed = decisive is not None or known == possible(bundle)
    r = {'key': key, 'context': bundle['context'], 'absolute_ceiling': ceiling,
         'epsilon': plan['epsilon'], 'a_minus': sorted(known),
         'a_plus': sorted(known if closed else possible(bundle)),
         'union_closed': closed, 'witnesses': witnesses, 'queries': queries,
         'decisive_negative_query': decisive}
    save(dest, r)
    print(key, 'union', len(r['a_minus']), len(r['a_plus']), closed, flush=True)
    return r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['freeze', 'minima', 'unions', 'decisions', 'all'], required=True)
    args = parser.parse_args(); plan = load(CONFIG); freeze(plan)
    if args.stage == 'freeze':
        print('Application families frozen', flush=True); return
    ledger = CensusLedger.open(OUT / 'native_calls.jsonl', phase_id=plan['phase_id'],
                              call_cap=plan['call_cap'], wall_cap_sec=plan['wall_cap_sec'])
    try:
        if args.stage in {'minima', 'all'}:
            for task in plan['tasks']:
                for layer in plan['layers']:
                    minimise(load(OUT / 'frozen' / (task + '_' + layer + '.json.gz')), plan, ledger)
        if args.stage in {'unions', 'all'}:
            for task in plan['tasks']:
                for layer in plan['layers']:
                    b = load(OUT / 'frozen' / (task + '_' + layer + '.json.gz'))
                    m = load(OUT / 'minima' / (b['context'] + '.json'))
                    ceilings = {plan['common_ceiling']}
                    if m['minimum_upper'] is not None:
                        ceilings |= {m['minimum_upper'], m['minimum_upper'] + 1}
                    seeds = [w['point'] for w in m['witnesses']]
                    for ceiling in sorted(ceilings):
                        r = union(b, plan, ledger, ceiling, seeds)
                        seeds += [w['point'] for w in r['witnesses']]
        if args.stage in {'decisions', 'all'}:
            for task in plan['tasks']:
                for layer in plan['layers']:
                    b = load(OUT / 'frozen' / (task + '_' + layer + '.json.gz'))
                    ceiling = plan['common_ceiling']
                    query(b, plan, ledger, key=b['context'] + '_C' + str(ceiling) + '_EDD_present', ceiling=ceiling, unseen=['EDD'])
                    query(b, plan, ledger, key=b['context'] + '_C' + str(ceiling) + '_EDD_absent', ceiling=ceiling, excluded=['EDD'])
                b = load(OUT / 'frozen' / (task + '_full_fba.json.gz'))
                query(b, plan, ledger, key=b['context'] + '_EDD_absent_no_budget', excluded=['EDD'], base_only=True)
    finally:
        ledger.close()


if __name__ == '__main__':
    main()
