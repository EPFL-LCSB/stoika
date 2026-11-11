"""Frozen independent-organism task comparison; no native optimisation here."""
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction
import csv
import hashlib
from pathlib import Path
import shutil

from census_mixed_exact import audit_point
from census_process_queries import load, save
from census_publication_models import add_loopless
from census_reference import Case
from census_rational_smt import digest, rat
from census_zero_elimination import derive

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'results/census/maintenance_application'
CONFIG = REPO / 'configs/census/maintenance_application.json'
SOURCES = ['census_maintenance_application.py', 'run_maintenance_application.py',
           'census_boolean_cardinality.py', 'census_mixed_exact.py',
           'census_process_queries.py', 'census_validation_worker.py',
           'census_smt_audit_fast.py', 'census_lpx_union.py',
           'census_rational_smt.py', 'census_rational_smt_reduced.py',
           'census_zero_elimination.py', 'census_ledger.py',
           'census_publication_models.py', 'census_union_thermo.py',
           'census_reference.py']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def redigest(data):
    data['sha256'] = digest({k: v for k, v in data.items() if k != 'sha256'})
    return data


def set_bounds(data, changes):
    out = deepcopy(data)
    names = {v['name'] for v in out['variables']}
    if not set(changes) <= names:
        raise ValueError('Unknown bound identity')
    for v in out['variables']:
        if v['name'] in changes:
            v['lb'], v['ub'] = changes[v['name']]
    return redigest(out)


def candidate_pool(source, plan):
    rx = source['case']['reactions']
    anchors = set(plan['common_reaction_anchors'] + plan['putida_reaction_anchors'])
    if not anchors <= set(source['case']['counted']):
        raise ValueError('Unknown counted anchor')
    metabolites = {m for j in anchors for m in rx[j][0]}
    pool = {j for j in source['case']['counted'] if set(rx[j][0]) <= metabolites}
    return pool, metabolites, anchors


def task_data(source, plan, task):
    variables = {v['name']: v for v in source['problem']['variables']}
    if plan['source_native_atpm_bounds'] != source['info']['native_atpm_bounds']:
        raise ValueError('Literal source maintenance bound changed')
    changes = {'ATPM': plan['source_native_atpm_bounds'],
               'EX_co2_e': [0., variables['EX_co2_e']['ub']],
               'EX_hco3_e': [0., variables['EX_hco3_e']['ub']]}
    if task == 'pyruvate_export':
        changes['EX_pyr_e'] = [plan['pyruvate_export_requirement'], variables['EX_pyr_e']['ub']]
    elif task != 'maintenance':
        raise ValueError('Unknown task')
    return set_bounds(source['problem'], changes)


def freeze(plan):
    qualified = REPO / plan['qualification_phase']
    if not load(qualified / 'verification.json')['qualification_passed']:
        raise RuntimeError('Exact Boolean backend has not qualified')
    source_path = REPO / plan['source_family']
    source = load(source_path)
    for p, expected in source['info']['source_sha256'].items():
        if sha(REPO / p) != expected:
            raise RuntimeError('Original model/medium changed: ' + p)
    OUT.mkdir(parents=True, exist_ok=True)
    if not (OUT / 'proof_tools').exists():
        shutil.copytree(qualified / 'proof_tools', OUT / 'proof_tools')
    pool, mets, anchors = candidate_pool(source, plan)
    catalog = OUT / 'candidate_reactions.tsv'
    rows = [{'reaction': j, 'name': source['annotations'][j]['name'],
             'selection': 'anchor' if j in anchors else 'complete declared metabolite set'} for j in sorted(pool)]
    with catalog.open('w') as stream:
        writer = csv.DictWriter(stream, delimiter='\t', fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    inputs = {CONFIG, source_path, catalog, qualified / 'protocol.json', qualified / 'verification.json'}
    inputs |= {REPO / p for p in plan['pool_anchor_origins']}
    inputs |= {REPO / p for p in source['info']['source_sha256']}
    inputs |= {REPO / 'scripts/census' / p for p in SOURCES}
    inputs |= {p for p in (OUT / 'proof_tools').rglob('*') if p.is_file()}
    for task in plan['tasks']:
        original = task_data(source, plan, task)
        counted = source['case']['counted']
        restricted = set_bounds(original, {j: [0., 0.] for j in set(counted) - pool})
        for layer in plan['layers'] + ['full_fba']:
            name = task + '_' + layer
            data = original if layer == 'full_fba' else restricted
            loopless_reactions = []
            if layer == 'loopless':
                bounds = {v['name']: (v['lb'], v['ub']) for v in data['variables']}
                rx = {j: (sto, *bounds[j]) for j, (sto, lb, ub) in source['case']['reactions'].items()
                      if bounds[j] != (0., 0.)}
                case = Case(name, rx, tuple(j for j in counted if j in rx), ('ATPM', plan['source_native_atpm_bounds'][0]))
                data = add_loopless(data, case, source['annotations'])
                loopless_reactions = sorted(j for j in rx if not source['annotations'][j]['boundary'] and j != 'ATPM')
            reduced, certificate = derive(data)
            bundle = {'context': name, 'task': task, 'layer': layer,
                      'data': reduced, 'untightened_data': data, 'original_data': original,
                      'counted': counted, 'pool': sorted(counted) if layer == 'full_fba' else sorted(pool),
                      'annotations': source['annotations'], 'case': source['case'],
                      'zero_certificate': certificate, 'loopless_reactions': loopless_reactions,
                      'parent_sha256': sha(source_path),
                      'family_scope': 'full native counted universe' if layer == 'full_fba' else 'predeclared central-metabolite restriction'}
            path = OUT / 'frozen' / (name + '.json.gz')
            if path.exists() and load(path) != bundle:
                raise RuntimeError('Frozen family changed: ' + name)
            if not path.exists():
                save(path, bundle)
            inputs.add(path)
    protocol = {'plan': plan, 'candidate_size': len(pool), 'metabolite_set': sorted(mets),
                'native_counted_size': len(source['case']['counted']),
                'native_balance_rows': len(source['problem']['constraints']),
                'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in sorted(inputs)}}
    p = OUT / 'protocol.json'
    if p.exists() and load(p) != protocol:
        raise RuntimeError('Frozen application protocol changed')
    if not p.exists():
        save(p, protocol)
    return protocol


def checked_point(bundle, point, epsilon, ceiling=None, unseen=None, fixed_support=None):
    audits = {}
    for label in ['data', 'untightened_data', 'original_data']:
        data = bundle[label]
        x = {v['name']: point[v['name']] for v in data['variables']}
        audits[label] = audit_point(data, x, bundle['counted'], epsilon,
                                   ceiling=ceiling, unseen=unseen, fixed_support=fixed_support)
    if not all(a['valid'] for a in audits.values()):
        raise ValueError('Positive does not lift to all native physical rows')
    return {'point': point, 'support': audits['data']['support'], 'audits': audits}


def possible(bundle):
    counted = set(bundle['counted'])
    return {v['name'] for v in bundle['data']['variables']
            if v['name'] in counted and (v['lb'], v['ub']) != (0., 0.)}
