#!/usr/bin/env python
"""Recover a curated ATP participation union with proof-checked rational queries."""
from __future__ import annotations

import argparse
from copy import deepcopy
import csv
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys

from census_ledger import CensusLedger
from census_zero_elimination import derive
from census_rational_smt_reduced import audit_point, check_proof, digest, negative_qualified, prepare, rat, solve

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "results/census/exact_biology_reduced"
CONFIG = REPO / "configs/census/exact_biology_reduced.json"


def load(path):
    if path.name.endswith('.gz'):
        with gzip.open(path, 'rt') as stream: return json.load(stream)
    return json.loads(path.read_text())


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(value, indent=2, sort_keys=True) + '\n').encode()
    if path.name.endswith('.gz'):
        with path.open('wb') as stream, gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0) as gz:
            gz.write(raw)
    else:
        path.write_bytes(raw)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def freeze(plan):
    parent = REPO / plan['source_phase']
    qualified = REPO / plan['qualification_phase']
    if not load(qualified / 'verification.json')['qualification_passed']:
        raise RuntimeError('Exact query backend has not qualified')
    OUT.mkdir(parents=True, exist_ok=True)
    if not (OUT / 'proof_tools').exists():
        shutil.copytree(qualified / 'proof_tools', OUT / 'proof_tools')
    annotation = load(REPO / plan['annotation_model'])
    reactions = {r['id']: r for r in annotation['reactions']}
    subsystems = set(plan['candidate_subsystems'])
    pool = {j for j, r in reactions.items() if r.get('subsystem') in subsystems}
    explicit = set(plan['candidate_extra_reactions'] + plan['candidate_transports'])
    if not explicit <= set(reactions): raise ValueError('Unknown explicit candidate: ' + str(explicit - set(reactions)))
    pool |= explicit
    inputs = [Path(__file__).resolve(), CONFIG, REPO / plan['annotation_model'],
              qualified / 'protocol.json', qualified / 'verification.json',
              REPO / 'scripts/census/census_rational_smt.py', REPO / 'scripts/census/census_rational_smt_reduced.py',
              REPO / 'scripts/census/census_zero_elimination.py', REPO / 'scripts/census/census_ledger.py',
              REPO / plan['equivalence_parent'] / 'protocol.json']
    for context in plan['contexts']:
        source = parent / 'frozen' / (context + '.json.gz')
        inputs += [source, parent / 'raw' / (context + '_minimum.json.gz')]
        b = load(source)
        J = b['case']['counted']
        if not pool <= set(J): raise ValueError('Candidate missing from native counted universe')
        restricted = deepcopy(b['problem'])
        changed = []
        for variable in restricted['variables']:
            j = variable['name']
            if j in J and j not in pool:
                if (variable['lb'] is not None and variable['lb'] > 0) or (variable['ub'] is not None and variable['ub'] < 0):
                    raise ValueError('Restriction conflicts with a nonzero native bound: ' + j)
                variable['lb'] = variable['ub'] = 0.
                changed.append(j)
        restricted['sha256'] = digest({k: v for k, v in restricted.items() if k != 'sha256'})
        parent_family = REPO / plan['equivalence_parent'] / 'frozen' / (context + '.json.gz')
        inputs.append(parent_family)
        if load(parent_family)['data'] != restricted:
            raise RuntimeError('Curated biological family changed')
        untightened = deepcopy(restricted)
        restricted, zero_certificate = derive(restricted)
        frozen = {'untightened_data': untightened, 'zero_certificate': zero_certificate, 'data': restricted, 'original_data': b['problem'], 'counted': J,
                  'pool': sorted(pool), 'bound_restricted_reactions': sorted(changed),
                  'context': context, 'parent_sha256': sha(source), 'family_policy': plan['family_policy']}
        path = OUT / 'frozen' / (context + '.json.gz')
        if path.exists():
            if load(path) != frozen: raise RuntimeError('Frozen candidate family changed')
        else:
            save(path, frozen)
        inputs.append(path)
    rows = [{'reaction': j, 'name': reactions[j]['name'], 'subsystem': reactions[j].get('subsystem', ''),
             'selection': 'explicit transport/anchor' if j in explicit else 'declared subsystem'} for j in sorted(pool)]
    catalog = OUT / 'candidate_reactions.tsv'
    with catalog.open('w') as stream:
        writer = csv.DictWriter(stream, delimiter='\t', fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    inputs += [catalog, *[p for p in (OUT / 'proof_tools').rglob('*') if p.is_file()]]
    protocol = {'plan': plan, 'candidate_size': len(pool),
                'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in inputs}}
    path = OUT / 'protocol.json'
    if path.exists():
        if load(path) != protocol: raise RuntimeError('Frozen exact-biological protocol changed')
    else:
        save(path, protocol)
    return protocol


def run_query(b, plan, ledger, *, key, ceiling=None, unseen=None, fixed_support=None, data=None, counted=None):
    path = OUT / 'raw' / (key + '.json.gz')
    if path.exists(): return load(path)
    data = b['data'] if data is None else data
    J = b['counted'] if counted is None else counted
    spec = prepare(data, J, plan['epsilon'], ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
    first = solve(spec, data, ledger, engine='z3', limit_sec=plan['query_sec'], key=key, folder=OUT)
    second = None
    proof_check = None
    # Independent exact compilation checks decisive negatives and supplies a
    # discovery fallback after an unknown. Every returned positive is audited.
    if first['status'] != 'sat' or not first['audit']['valid']:
        second = solve(spec, data, ledger, engine='cvc5', limit_sec=plan['query_sec'], key=key, folder=OUT)
        if second['status'] == 'unsat':
            proof_check = check_proof(second, ledger, folder=OUT, key=key, limit_sec=plan['checker_sec'])
    positives = []
    for result in [first] + ([second] if second else []):
        if result['point'] is not None and result['audit']['valid']:
            original = audit_point(b['original_data'], result['point'], J, plan['epsilon'],
                                   ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
            family = audit_point(b['untightened_data'], result['point'], J, plan['epsilon'],
                                 ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
            if not family['valid']: raise RuntimeError('Point fails original curated family')
            if not original['valid']: raise RuntimeError('Restricted point does not lift to the full native rows')
            positives.append({'point': result['point'], 'support': result['audit']['support'], 'audit': result['audit'],
                              'full_native_audit': original, 'untightened_audit': family, 'engine': result['engine'], 'query_sha256': spec['sha256']})
    qualified = bool(second and proof_check and negative_qualified(first, second, proof_check))
    report = {'key': key, 'context': b['context'], 'spec': spec,
              'first': first, 'second': second, 'proof_check': proof_check,
              'positives': positives, 'qualified_negative': qualified}
    save(path, report)
    print(f"{key}: {first['status']}/{second['status'] if second else '-'} positive={len(positives)} negative={qualified}", flush=True)
    return report


def compact(report):
    return {'key': report['key'], 'query_sha256': report['spec']['sha256'],
            'first_status': report['first']['status'],
            'second_status': report['second']['status'] if report['second'] else None,
            'qualified_negative': report['qualified_negative'],
            'support_sizes': [len(p['support']) for p in report['positives']],
            'raw_file': 'results/census/exact_biology_reduced/raw/' + report['key'] + '.json.gz'}


def minimum(b, plan, ledger):
    context = b['context']
    done = OUT / (context + '_minimum.json')
    if done.exists(): return load(done)
    old = load(REPO / plan['source_phase'] / 'raw' / (context + '_minimum.json.gz'))['witness']
    seed = run_query(b, plan, ledger, key=context + '_fixed_seed', ceiling=len(old['support']), fixed_support=old['support'])
    queries = [compact(seed)]
    if not seed['positives']:
        report = {'context': context, 'lower': 0, 'upper': None, 'closed': False, 'queries': queries,
                  'reason': 'no exact seed point'}
        save(done, report); return report
    point = seed['positives'][0]
    low, high = 0, len(point['support'])
    index = 0
    while low < high:
        ceiling = (low + high - 1) // 2
        query = run_query(b, plan, ledger, key=f'{context}_min_C{ceiling}_{index}', ceiling=ceiling)
        queries.append(compact(query))
        if query['qualified_negative']:
            low = ceiling + 1
        elif query['positives']:
            point = min(query['positives'], key=lambda p: len(p['support']))
            high = len(point['support'])
        else:
            break
        index += 1
    report = {'context': context, 'lower': low, 'upper': high, 'closed': low == high,
              'incumbent': point, 'queries': queries,
              'scope': 'Curated candidate family; full native rows, exact rational positives and externally checked negatives'}
    save(done, report); return report


def union(b, plan, ledger, ceiling):
    context = b['context']
    done = OUT / f'{context}_C{ceiling}.json'
    if done.exists(): return
    minimum_report = load(OUT / (context + '_minimum.json'))
    if ceiling < minimum_report['lower']:
        save(done, {'context': context, 'absolute_ceiling': ceiling, 'a_minus': [], 'a_plus': [],
                    'union_closed': True, 'empty_family': True, 'initial_seen': [], 'queries': [], 'witnesses': [],
                    'analytical_exclusions': [], 'candidate_size': len(b['pool']),
                    'minimum_lower_bound': minimum_report['lower'],
                    'closure_basis': 'Externally checked minimum lower bound exceeds this absolute ceiling',
                    'scope': plan['family_policy']})
        return
    counted = set(b['counted'])
    variables = {v['name']: v for v in b['data']['variables']}
    # Analytical exclusions are only literal flux bounds, not a topology pass.
    possible = {j for j in counted if (variables[j]['ub'] is None or rat(variables[j]['ub']) >= rat(plan['epsilon'])) or
                (variables[j]['lb'] is None or rat(variables[j]['lb']) <= -rat(plan['epsilon']))}
    seeds = []
    for path in sorted((OUT / 'raw').glob(context + '_*.json.gz')):
        seeds += [p for p in load(path)['positives'] if len(p['support']) <= ceiling]
    seen = set().union(*(set(p['support']) for p in seeds)) if seeds else set()
    initial_seen = sorted(seen)
    queries = []
    closed = seen == possible
    for index in range(plan['max_union_queries']):
        if closed: break
        query = run_query(b, plan, ledger, key=f'{context}_C{ceiling}_unseen_{index}', ceiling=ceiling,
                          unseen=sorted(possible - seen))
        queries.append(compact(query))
        if query['qualified_negative']:
            closed = True; break
        if not query['positives']: break
        for point in query['positives']:
            seen |= set(point['support']); seeds.append(point)
        closed = seen == possible
        save(done.with_suffix('.progress.json'), {'initial_seen': initial_seen, 'a_minus': sorted(seen), 'queries': queries})
    report = {'context': context, 'absolute_ceiling': ceiling, 'a_minus': sorted(seen),
              'a_plus': sorted(seen if closed else possible), 'union_closed': closed,
              'initial_seen': initial_seen, 'queries': queries, 'witnesses': seeds,
              'analytical_exclusions': sorted(counted - possible), 'candidate_size': len(b['pool']),
              'scope': plan['family_policy']}
    save(done, report)
    if done.with_suffix('.progress.json').exists(): done.with_suffix('.progress.json').unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', required=True, choices=['minimum', 'union', 'energy', 'all'])
    args = parser.parse_args()
    from census_toolchain import exact_deps  # docs/census/TOOLCHAIN.md
    sys.path.insert(0, str(exact_deps()))
    plan = load(CONFIG)
    freeze(plan)
    ledger = CensusLedger.open(OUT / 'native_calls.jsonl', phase_id=plan['phase_id'],
                              call_cap=plan['call_cap'], wall_cap_sec=plan['wall_cap_sec'])
    try:
        stages = ['minimum', 'union', 'energy'] if args.stage == 'all' else [args.stage]
        for stage in stages:
          for context in plan['contexts']:
            b = load(OUT / 'frozen' / (context + '.json.gz'))
            if stage == 'minimum':
                report = minimum(b, plan, ledger)
                print(context, 'minimum bracket', report['lower'], report['upper'], flush=True)
            elif stage == 'union':
                for ceiling in plan['absolute_ceilings']: union(b, plan, ledger, ceiling)
            else:
                data = deepcopy(b['data'])
                for v in data['variables']:
                    if v['name'].startswith('EX_') and v['name'] not in {'EX_h_e', 'EX_h2o_e'}:
                        v['lb'] = max(0., v['lb'] or 0.)
                data['sha256'] = digest({k: v for k, v in data.items() if k != 'sha256'})
                report = run_query(b, plan, ledger, key=context + '_substrate_free', data=data, counted=[])
                save(OUT / (context + '_energy.json'), compact(report))
    finally:
        ledger.close()


if __name__ == '__main__': main()
