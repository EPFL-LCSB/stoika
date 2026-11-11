#!/usr/bin/env python3
"""Prespecify a nested historical AGORA2 panel without inspecting solve outcomes.

Acquisition and exact source validation only; numerical scaling remains gated on
the smaller source-sensitivity and amortisation campaigns. No source model repair.
"""
from __future__ import annotations

import argparse
import copy
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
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


CFG = ROOT / 'configs/strata/cohort/scale'
DATA = _in_archive(ROOT, 'data/cohort/scale')
OLD = _in_archive(ROOT, 'configs/strata/cohort/original/cohort_registry.json')
SELECTION = CFG / 'selection.json'
REGISTRY = _in_archive(ROOT, (CFG / 'cohort_registry.json').relative_to(ROOT))
spec = importlib.util.spec_from_file_location('historical_source_acquisition',
    ROOT / 'scripts/strata/cohort/acquire_models_original.py')
shared = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shared)
shared.DATA = DATA


def rank(value):
    return hashlib.sha256(('STRATA-scale-2026-09-30:' + value).encode()).hexdigest()


def write(path, value):
    shared.write(path, value)


def plan():
    if SELECTION.exists():
        selected = json.loads(SELECTION.read_text())
        assert shared.sha(OLD) == selected['baseline_registry_sha256']
        for item in selected['catalogue_inputs']:
            assert shared.sha(_in_archive(ROOT, item['path'])) == item['sha256']
        print('Existing prespecified 100-model selection verified; no reselection.')
        return selected
    old = json.loads(OLD.read_text())
    baseline = [e['model_id'] for e in old['models']]
    assert len(baseline) == 25
    catalogues = []
    entries = {}
    for p in sorted((_in_archive(ROOT, 'data/cohort/original/archive_metadata')).glob('*/entries.json')):
        catalogues.append({'path':shared.relative(p), 'sha256':shared.sha(p)})
        for e in json.loads(p.read_text())['entries']:
            if not e['entry_name'].endswith('.mat'):
                continue
            name = Path(e['entry_name']).stem
            assert name not in entries
            entries[name] = e
    prefixes = {name.split('_')[0] for name in baseline}
    groups = {}
    for name in entries:
        if name not in baseline:
            groups.setdefault(name.split('_')[0], []).append(name)
    for values in groups.values():
        values.sort(key=rank)
    related = []
    # Round-robin across original filename-prefix groups. One original group has
    # no further archive members; the second round fills the predeclared quota.
    ordered_prefixes = sorted(prefixes, key=rank)
    depth = 0
    while len(related) < 25:
        additions = [groups[p][depth] for p in ordered_prefixes if len(groups.get(p, [])) > depth]
        assert additions, 'Insufficient candidates under the declared selection rule.'
        related.extend(additions[:25-len(related)])
        depth += 1
    other_prefixes = sorted(set(groups)-prefixes, key=rank)
    assert len(other_prefixes) >= 50
    broad = [groups[p][0] for p in other_prefixes[:50]]
    names = baseline + related + broad
    assert len(names) == len(set(names)) == 100
    selected = {
        'schema_version':1, 'campaign':'cohort_scale_v1',
        'created_utc':datetime.now(timezone.utc).isoformat(),
        'state':'selection_frozen_before_new_model_solves',
        'numerical_optimizations_performed':0,
        'source_collection':'historical AGORA2 2.01 MAT archives',
        'baseline_registry':shared.relative(OLD), 'baseline_registry_sha256':shared.sha(OLD),
        'catalogue_inputs':catalogues, 'catalogue_models':len(entries),
        'selection_algorithm':'Keep original25. Add25 deterministic SHA256-ranked archive names by round-robin over original filename-prefix groups. Add50 first-ranked members of50 distinct remaining filename-prefix groups. No outcome or timing filtering; retain acquisition failures without replacement.',
        'selection_seed':'STRATA-scale-2026-09-30:',
        'prefix_caveat':'Filename prefix is a selection stratum, not verified taxonomy or a measured structural-similarity guarantee. Actual stoichiometric overlap is measured after acquisition.',
        'subsets':{'baseline25':baseline,'related50':baseline+related,
                   'broad50':baseline+broad[:25],'full100':names},
        'new_model_ids':related+broad,
        'models':[{'model_id':name,'selection_group':('baseline' if name in baseline else 'same_prefix' if name in related else 'new_prefix'),
                   'archive_entry':entries[name]} for name in names],
        'scaling_gate':'No timing campaign until cohort_source_sensitivity_v1 and cohort_amortization_v1 qualification reviewed. 250-model extension remains conditional and unselected.',
        'acquisition_script_sha256':shared.sha(Path(__file__)),
        'shared_acquisition_script_sha256':shared.sha(ROOT/'scripts/strata/cohort/acquire_models_original.py'),
    }
    write(SELECTION, selected)
    print(json.dumps({'selected':100,'retained_original':25,'new':75,
                      'subsets':{k:len(v) for k,v in selected['subsets'].items()},
                      'selection_sha256':shared.sha(SELECTION)}))
    return selected


def acquire(limit):
    selected = plan()
    if REGISTRY.exists():
        registry = json.loads(REGISTRY.read_text())
        assert registry['selection_sha256'] == shared.sha(SELECTION)
    else:
        baseline = {e['model_id']:e for e in json.loads(OLD.read_text())['models']}
        models = []
        for item in selected['models']:
            name = item['model_id']
            if name in baseline:
                entry = copy.deepcopy(baseline[name])
                entry['retained_original_source'] = True
            else:
                entry = {'model_id':name, 'organism':name.replace('_',' '),
                    'genus':name.split('_')[0], 'genus_label_basis':'filename prefix; unverified taxonomy',
                    'format':'mat','source_url':item['archive_entry']['archive_url'],
                    'archive_entry':item['archive_entry'], 'acquisition_status':'planned',
                    'original_path':shared.relative(DATA/'originals'/f'{name}.mat'),
                    'canonical_path':shared.relative(DATA/'canonical'/f'{name}.json')}
            entry['selection_group'] = item['selection_group']
            models.append(entry)
        registry = {'schema_version':1,'campaign':'cohort_scale_v1',
                    'selection_path':shared.relative(SELECTION), 'selection_sha256':shared.sha(SELECTION),
                    'numerical_optimizations_performed':0, 'models':models}
        write(REGISTRY,registry)
    processed = 0
    for entry in registry['models']:
        if entry['acquisition_status'] == 'ready':
            assert shared.sha(_in_archive(ROOT, entry['original_path'])) == entry['sha256']
            assert shared.sha(_in_archive(ROOT, entry['canonical_path'])) == entry['canonical_sha256']
            continue
        if entry['acquisition_status'] in ('invalid_source','acquisition_failed'):
            continue
        if limit is not None and processed >= limit:
            break
        try:
            shared.retrieve(entry)
            entry['acquisition_status'] = 'retrieved'
            version = shared.convert(entry)
            registry['canonicalization'] = {'library':'COBRApy','version':version,
                'solver_attached_during_loading':'glpk','optimize_called':False,
                'validation':'independent exact original MAT S/lb/ub/c/b/csense check'}
        except Exception as exc:
            entry['acquisition_status'] = 'invalid_source' if entry['acquisition_status']=='retrieved' else 'acquisition_failed'
            entry['error'] = str(exc)
            entry['traceback'] = traceback.format_exc()
            print('Retained failure:',entry['model_id'],entry['error'],flush=True)
        processed += 1
        write(REGISTRY,registry)
    registry['ready_models'] = sum(e['acquisition_status']=='ready' for e in registry['models'])
    registry['acquisition_complete'] = all(e['acquisition_status'] not in ('planned','retrieved') for e in registry['models'])
    write(REGISTRY,registry)
    print(json.dumps({'ready':registry['ready_models'],'complete':registry['acquisition_complete'],
                      'numerical_optimizations':0}),flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['plan','acquire'])
    parser.add_argument('--limit',type=int)
    args=parser.parse_args()
    if args.stage=='plan':plan()
    else:acquire(args.limit)
