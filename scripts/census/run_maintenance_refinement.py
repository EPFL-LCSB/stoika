#!/usr/bin/env python
"""Separate focused continuation; preserve the original short-budget phase."""
import argparse
from fractions import Fraction
from pathlib import Path
import shutil

from census_boolean_cardinality import prepare
from census_ledger import CensusLedger
from census_maintenance_application import REPO, SOURCES, checked_point, redigest, set_bounds, sha
from census_process_queries import load, save, solve
from census_publication_models import add_loopless
from census_reference import Case
from census_rational_smt import check_proof, negative_qualified
from census_zero_elimination import derive

PARENT = REPO / 'results/census/maintenance_application'
OUT = REPO / 'results/census/maintenance_refinement'
CONFIG = REPO / 'configs/census/maintenance_refinement.json'


def freeze(plan):
    parent = load(PARENT / 'protocol.json')
    for p, h in parent['source_sha256'].items():
        if sha(REPO / p) != h:
            raise ValueError('Parent source changed: ' + p)
    if not load(PARENT / 'summary.json')['qualification_passed']:
        raise RuntimeError('Independent parent reanalysis has not passed')
    OUT.mkdir(parents=True, exist_ok=True)
    if not (OUT / 'proof_tools').exists():
        shutil.copytree(PARENT / 'proof_tools', OUT / 'proof_tools')
    inputs = {CONFIG, PARENT / 'protocol.json', PARENT / 'summary.json', Path(__file__).resolve()}
    inputs |= {REPO / 'scripts/census' / s for s in SOURCES}
    inputs |= set((PARENT / 'frozen').glob('*.json.gz'))
    inputs |= set((PARENT / 'minima').glob('*.json'))
    inputs |= set((PARENT / 'unions').glob('*.json.gz'))
    inputs |= set((PARENT / 'queries').glob('*.json.gz'))
    inputs |= {p for p in (OUT / 'proof_tools').rglob('*') if p.is_file()}
    for task in plan['tasks']:
        b = load(PARENT / 'frozen' / (task + '_full_fba.json.gz'))
        r = load(PARENT / 'queries' / (task + '_full_fba_EDD_absent_no_budget.json.gz'))
        if not r['positives']:
            continue
        support = r['positives'][0]['support']
        data = set_bounds(b['original_data'], {j: [0., 0.] for j in set(b['counted']) - set(support)})
        bounds = {v['name']: (v['lb'], v['ub']) for v in data['variables']}
        rx = {j: (sto, *bounds[j]) for j, (sto, lb, ub) in b['case']['reactions'].items() if bounds[j] != (0., 0.)}
        name = task + '_full_EDD_free_loopless_extension'
        case = Case(name, rx, tuple(j for j in b['counted'] if j in rx), ('ATPM', plan['native_atpm']))
        untightened = add_loopless(data, case, b['annotations'])
        reduced, certificate = derive(untightened)
        bundle = {**b, 'context': name, 'layer': 'loopless', 'data': reduced,
                  'untightened_data': untightened, 'zero_certificate': certificate,
                  'pool': support, 'conditioning_source': r['key'],
                  'loopless_reactions': sorted(j for j in rx if not b['annotations'][j]['boundary'] and j != 'ATPM'),
                  'family_scope': 'Full-row support extension; positives lift to the full loopless family, negatives constrain only this selected support'}
        path = OUT / 'frozen' / (name + '.json.gz')
        if path.exists() and load(path) != bundle:
            raise ValueError('Frozen extension changed')
        if not path.exists():
            save(path, bundle)
        inputs.add(path)
    protocol = {'plan': plan, 'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in sorted(inputs)}}
    p = OUT / 'protocol.json'
    if p.exists() and load(p) != protocol:
        raise RuntimeError('Frozen focused protocol changed')
    if not p.exists():
        save(p, protocol)


def query(b, plan, ledger, *, key, ceiling=None, unseen=None, fixed_support=None, excluded=None, epsilon=None):
    dest = OUT / 'queries' / (key + '.json.gz')
    if dest.exists():
        return load(dest)
    epsilon = plan['epsilon'] if epsilon is None else epsilon
    data = b['data'] if not excluded else set_bounds(b['data'], {j: [0., 0.] for j in excluded})
    spec = prepare(data, b['counted'], epsilon, ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
    first = solve(spec, data, ledger, engine='z3', limit_sec=plan['solver_sec'], key=key, folder=OUT)
    second = check = None
    if first['status'] != 'sat' or not first['audit']['valid']:
        second = solve(spec, data, ledger, engine='cvc5', limit_sec=plan['solver_sec'], key=key, folder=OUT)
        if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
            check = check_proof(second, ledger, folder=OUT, key=key, limit_sec=plan['checker_sec'])
    qualified = bool(second and check and negative_qualified(first, second, check))
    positives = []
    for r in [first] + ([second] if second else []):
        if r.get('point') and r['audit']['valid']:
            w = checked_point(b, r['point'], epsilon, ceiling, unseen, fixed_support)
            if excluded and any(Fraction(w['point'][j]) for j in excluded):
                raise ValueError('Excluded participant is active')
            positives.append(w)
    report = {'key': key, 'context': b['context'], 'data': data, 'spec': spec,
              'first': first, 'second': second, 'proof_check': check,
              'qualified_negative': qualified, 'positives': positives,
              'physical_only_points': [], 'excluded_reactions': excluded or [], 'base_only': False,
              'family_file': str((OUT / 'frozen' / (b['context'] + '.json.gz') if 'conditioning_source' in b else
                                  PARENT / 'frozen' / (b['context'] + '.json.gz')).relative_to(REPO)),
              'negative_scope': 'fixed-support subfamily' if fixed_support is not None else
                                'reaction-absent subfamily' if excluded else 'declared queried family'}
    save(dest, report)
    print(key, first['status'], second['status'] if second else '-', 'exact_points', len(positives),
          'qualified_negative', qualified, flush=True)
    return report


def parent_points(context):
    points = []
    for path in sorted((PARENT / 'queries').glob('*.json.gz')):
        r = load(path)
        if r['context'] == context:
            points += [w['point'] for w in r['positives']]
    return points


def minimal(b, plan, ledger):
    dest = OUT / 'minima' / (b['context'] + '.json')
    if dest.exists():
        return load(dest)
    lower = plan['initial_bounds'][b['context']]['lower']
    known = [checked_point(b, p, plan['epsilon']) for p in parent_points(b['context'])]
    queries = []
    if b['layer'] == 'loopless':
        fba = load(OUT / 'minima' / (b['task'] + '_fba.json'))
        if fba['witnesses']:
            support = min(fba['witnesses'], key=lambda w: len(w['support']))['support']
            r = query(b, plan, ledger, key=b['context'] + '_new_minimum_support_extension', ceiling=len(support), fixed_support=support)
            known += r['positives']; queries.append(r['key'])
        # The reanalysis independently checks the physical family inclusion.
        lower = max(lower, fba['minimum_lower'])
    upper = min((len(w['support']) for w in known), default=None)
    if b['layer'] == 'fba':
        for iteration in range(plan['max_minimum_queries']):
            if upper is None or lower >= upper:
                break
            ceiling = (lower + upper - 1) // 2
            r = query(b, plan, ledger, key=b['context'] + '_focused_minimum_C' + str(ceiling), ceiling=ceiling)
            queries.append(r['key']); known += r['positives']
            if r['positives']:
                upper = min(upper, *(len(w['support']) for w in r['positives']))
            elif r['qualified_negative']:
                lower = ceiling + 1
            else:
                break
    known.sort(key=lambda w: (len(w['support']), w['support']))
    r = {'context': b['context'], 'minimum_lower': lower, 'minimum_upper': upper,
         'qualified_minimum': upper is not None and lower == upper, 'queries': queries, 'witnesses': known}
    save(dest, r); print(b['context'], 'focused minimum interval', lower, upper, flush=True)
    return r


def sensitivity(plan, ledger):
    count = 0
    for layer in plan['layers']:
        context = 'maintenance_' + layer; b = load(PARENT / 'frozen' / (context + '.json.gz'))
        points = parent_points(context)
        for ceiling in plan['maintenance_sensitivity_ceilings']:
            parent = load(PARENT / 'unions' / ('maintenance_fba_C' + str(ceiling) + '.json.gz'))
            target = set(parent['a_plus']); known = set()
            for point in points:
                try:
                    known.update(checked_point(b, point, plan['sensitivity_epsilon'], ceiling)['support'])
                except ValueError:
                    pass
            for j in sorted(target - known):
                if j in known or count >= plan['max_support_extensions']:
                    continue
                eligible = []
                for point in points:
                    try:
                        w = checked_point(b, point, plan['epsilon'], ceiling)
                    except ValueError:
                        continue
                    if j in w['support']:
                        eligible.append(w['support'])
                if not eligible:
                    continue
                support = min(eligible, key=lambda s: (len(s), s))
                r = query(b, plan, ledger, key=context + '_C' + str(ceiling) + '_higher_floor_' + j,
                          ceiling=ceiling, unseen=[j], fixed_support=support, epsilon=plan['sensitivity_epsilon'])
                count += 1
                for w in r['positives']:
                    known.update(w['support']); points.append(w['point'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['freeze', 'focused', 'sensitivity', 'all'], required=True)
    args = parser.parse_args(); plan = load(CONFIG); freeze(plan)
    if args.stage == 'freeze':
        return
    ledger = CensusLedger.open(OUT / 'native_calls.jsonl', phase_id=plan['phase_id'],
                              call_cap=plan['call_cap'], wall_cap_sec=plan['wall_cap_sec'])
    try:
        if args.stage in {'focused', 'all'}:
            for task in plan['tasks']:
                for layer in plan['layers']:
                    b = load(PARENT / 'frozen' / (task + '_' + layer + '.json.gz'))
                    m = minimal(b, plan, ledger)
                    if task == 'pyruvate_export' and m['minimum_upper'] is not None:
                        for ceiling in [m['minimum_upper'], m['minimum_upper'] + 1]:
                            stem = b['context'] + '_C' + str(ceiling)
                            query(b, plan, ledger, key=stem + '_EDD_present', ceiling=ceiling, unseen=['EDD'])
                            query(b, plan, ledger, key=stem + '_EDD_absent', ceiling=ceiling, excluded=['EDD'])
                extension = OUT / 'frozen' / (task + '_full_EDD_free_loopless_extension.json.gz')
                if extension.exists():
                    b = load(extension)
                    query(b, plan, ledger, key=b['context'] + '_positive', ceiling=None, fixed_support=b['pool'])
        if args.stage in {'sensitivity', 'all'}:
            sensitivity(plan, ledger)
    finally:
        ledger.close()


if __name__ == '__main__':
    main()
