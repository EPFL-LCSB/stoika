#!/usr/bin/env python3
"""Source-qualified 25/100-model scaling; reuse C2 numerical paths unchanged."""
from __future__ import annotations

import argparse
import copy
import fcntl
import importlib.util
import itertools
import json
from pathlib import Path
import random
import shutil
from datetime import datetime, timezone
import subprocess
import sys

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


HERE = Path(__file__).resolve().parent
CFG = ROOT / 'configs/strata/cohort/scaling'
OUT = ROOT / 'results/strata/cohort/scaling'
DOC = ROOT / 'docs/strata/evidence/cohort_scaling_v2'
OLD = ROOT / 'scripts/strata/cohort'
SOURCE_CFG = ROOT / 'configs/strata/cohort/scale'
COHORTS = ['baseline25', 'full100']


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


R = load_module('scaling_shared_c2', OLD / 'amortization.py')
# The old artifact/analyzer modules import `run_pilot`. Bind that import only
# while loading, then restore the caller's module. Their numerical functions
# retain their original globals and source bytes; only campaign paths change.
previous = sys.modules.get('run_pilot')
sys.modules['run_pilot'] = R
A = load_module('scaling_shared_artifacts', OLD / 'native_artifacts.py')
AN = load_module('scaling_shared_analysis', OLD / 'amortization_analysis.py')
if previous is None:
    del sys.modules['run_pilot']
else:
    sys.modules['run_pilot'] = previous
sys.modules['native_artifacts'] = A
sha, write_json, relative = R.sha, R.write_json, R.relative


def configure(cohort):
    assert cohort in COHORTS
    R.CFG = CFG / cohort
    R.OUT = OUT / cohort


def verify_master(require_review=False):
    path = CFG / 'pilot_policy.json'
    policy = json.loads(path.read_text())
    assert sha(_in_archive(ROOT, policy['preflight_path'])) == policy['preflight_sha256'], 'Frozen preflight changed'
    for p, digest in policy['script_sha256'].items():
        assert sha(_in_archive(ROOT, p)) == digest, f'Frozen producer changed: {p}'
    for item in policy['source_files']:
        assert sha(_in_archive(ROOT, item['path'])) == item['sha256'], item['path']
    for label, item in policy['cohorts'].items():
        assert sha(_in_archive(ROOT, item['policy_path'])) == item['policy_sha256'], label
    if require_review:
        review = json.loads((CFG / 'review_gate.json').read_text())
        assert review['state'] == 'passed' and review['policy_sha256'] == sha(path)
    return policy


def raw_source_gate(entry, data):
    """Fresh scipy MAT-to-canonical comparison; no COBRA/solver import."""
    import numpy as np
    from scipy.io import loadmat
    from scipy import sparse
    import zlib

    original = _in_archive(ROOT, entry['original_path'])
    canonical = _in_archive(ROOT, entry['canonical_path'])
    assert sha(original) == entry['sha256']
    assert sha(canonical) == entry['canonical_sha256']
    assert zlib.crc32(original.read_bytes()) & 0xffffffff == entry['archive_entry']['crc32']
    assert entry['raw_mat_validation']['state'] == 'passed_exact_numeric_input'
    contents = loadmat(original, simplify_cells=True)
    candidates = [v for k, v in contents.items() if not k.startswith('__') and isinstance(v, dict) and 'S' in v and 'rxns' in v]
    assert len(candidates) == 1
    raw = candidates[0]
    assert list(np.asarray(raw['rxns']).reshape(-1).astype(str)) == [r['id'] for r in data['reactions']]
    assert list(np.asarray(raw['mets']).reshape(-1).astype(str)) == [m['id'] for m in data['metabolites']]
    S, lb, ub = R.shared.source_matrix(data)
    delta = sparse.csc_matrix(raw['S']) - S
    delta.eliminate_zeros()
    assert delta.nnz == 0
    objective = np.asarray([r.get('objective_coefficient', 0) for r in data['reactions']])
    for key, value in [('lb', lb), ('ub', ub), ('c', objective)]:
        assert np.array_equal(np.asarray(raw[key]).reshape(-1), value), (entry['model_id'], key)
    b = np.asarray(raw['b']).reshape(-1)
    assert b.shape == (len(data['metabolites']),) and np.all(b == 0)
    if 'csense' in raw:
        sense = np.asarray(raw['csense']).reshape(-1).astype(str)
        assert sense.shape == b.shape and np.all(sense == 'E')
    sense = str(raw.get('osenseStr', 'max' if raw.get('osense', -1) == -1 else 'min'))
    assert sense == data.get('objective_direction', 'max') == 'max'
    if 'A' in raw and getattr(raw['A'], 'size', 0):
        difference = sparse.csc_matrix(raw['A']) - S
        difference.eliminate_zeros()
        assert difference.nnz == 0
    assert np.isfinite(S.data).all() and np.isfinite(lb).all() and np.isfinite(ub).all()
    assert not np.any((np.abs(S.data) > 0) & (np.abs(S.data) <= 1e-9)), 'Unrepresentable source coefficient; stop without filtering'
    assert np.any(objective) and np.all(lb <= ub)
    return {'state': 'passed_fresh_exact_raw_mat_canonical', 'rows': S.shape[0], 'columns': S.shape[1], 'nonzeros': S.nnz,
            'sha256': entry['sha256'], 'canonical_sha256': entry['canonical_sha256'], 'zip_crc32_recomputed': True}


def selected_entry(entry, data):
    objective = {r['id']: float(r.get('objective_coefficient', 0)) for r in data['reactions'] if r.get('objective_coefficient', 0)}
    queries = [{'name': 'growth', 'coefficients': objective, 'state': 'selected'}]
    for target, aliases in [('acetate', ['EX_ac(e)', 'EX_ac_e', 'EX_ac[e]', 'EX_ac_e_']),
                            ('butyrate', ['EX_but(e)', 'EX_but_e', 'EX_but[e]', 'EX_but_e_'])]:
        candidates = [r for r in data['reactions'] if r['id'] in aliases and len(r['metabolites']) == 1]
        if len(candidates) == 1:
            rxn = candidates[0]
            stoich = float(next(iter(rxn['metabolites'].values())))
            assert stoich != 0
            queries.append({'name': target, 'state': 'selected', 'coefficients': {rxn['id']: -stoich},
                            'reaction': rxn['id'], 'exchange_coefficient': stoich})
        else:
            queries.append({'name': target, 'state': 'unavailable', 'reason': 'no_unique_prespecified_exchange', 'candidate_ids': aliases})
    return {'model_id': entry['model_id'], 'canonical_path': entry['canonical_path'], 'canonical_sha256': entry['canonical_sha256'],
            'queries': queries, 'reactions': len(data['reactions']), 'metabolites': len(data['metabolites'])}


def prepare():
    assert not (CFG / 'pilot_policy.json').exists(), 'Preserve frozen campaign'
    assert not any((CFG / c / 'pilot_policy.json').exists() for c in COHORTS), 'Partial prior freeze requires review'
    oldpath = ROOT / 'configs/strata/cohort/amortization/pilot_policy.json'
    old = json.loads(oldpath.read_text())
    R.verify_policy(old)
    selection_path = SOURCE_CFG / 'selection.json'
    registry_path = _in_archive(ROOT, (SOURCE_CFG / 'cohort_registry.json').relative_to(ROOT))
    selection = json.loads(selection_path.read_text())
    registry = json.loads(registry_path.read_text())
    assert registry['selection_sha256'] == sha(selection_path)
    entries = {e['model_id']: e for e in registry['models']}
    assert len(entries) == len(registry['models']) == 100
    assert set(entries) == set(selection['subsets']['full100'])
    assert all(e['acquisition_status'] == 'ready' for e in entries.values()), 'Require all100; no replacements or partial cohort'
    models = {n: json.loads((_in_archive(ROOT, e['canonical_path'])).read_text()) for n, e in entries.items()}
    gates = {n: raw_source_gate(e, models[n]) for n, e in entries.items()}
    chosen = {n: selected_entry(e, models[n]) for n, e in entries.items()}
    assert [chosen[n] for n in selection['subsets']['baseline25']] == old['models']
    mapping, distinct, changed = {}, {}, {}
    for name, data in models.items():
        values = [R.condition_bounds(data, c) for c in old['conditions']]
        mapping[name] = {c['id']: meta for c, (_, meta) in zip(old['conditions'], values)}
        distinct[name] = len({R.digest_object(b) for b, _ in values})
        changed[name] = {old['conditions'][i]['id'] + '__' + old['conditions'][j]['id']: sum(a != b for a, b in zip(values[i][0], values[j][0])) for i, j in itertools.combinations(range(3), 2)}
    structure = load_module('scaling_structure', ROOT / 'scripts/strata/cohort/audit_structure.py')
    source_inputs = {}
    structures = {label: structure.audit_subset(selection['subsets'][label], entries, source_inputs) for label in COHORTS}
    deps = [Path(__file__), HERE / 'scaling_analysis.py', DOC / 'PROTOCOL.md', OLD / 'amortization.py', OLD / 'native_artifacts.py', OLD / 'amortization_analysis.py', ROOT / 'scripts/strata/cohort/audit_structure.py']
    dependencies = dict(old['script_sha256'])
    dependencies.update({relative(p): sha(p) for p in deps})
    # Freeze the current production implementation too, including the recent
    # thermodynamic correction even though this campaign solves plain FBA.
    dependencies.update({relative(p): sha(p) for p in sorted((ROOT / 'src/stoika').rglob('*.py'))})
    sources = {item['path']: item['sha256'] for item in old['source_files']}
    sources.update(source_inputs)
    for p in [oldpath, selection_path, registry_path]:
        sources[relative(p)] = sha(p)
    source_files = [{'path': p, 'sha256': h} for p, h in sorted(sources.items())]
    cohort_info = {}
    condition_ids = [c['id'] for c in old['conditions']]
    rotations = [condition_ids[i:] + condition_ids[:i] for i in range(3)]
    for label in COHORTS:
        names = selection['subsets'][label]
        policy = copy.deepcopy(old)
        schedules = {}
        for phase, blocks in [('smoke', 1), ('screen', 3)]:
            schedules[phase] = []
            for block in range(blocks):
                # Rank globally, then restrict: shared baseline order is identical across cohorts.
                order = list(selection['subsets']['full100'])
                seed = (1003100 if phase == 'smoke' else 1003200) + block
                random.Random(seed).shuffle(order)
                arms = copy.deepcopy(R.ARMS)
                random.Random(seed + 100).shuffle(arms)
                schedules[phase].append({'block': block, 'model_order': [n for n in order if n in names],
                                         'condition_order': rotations[block], 'arms': arms})
        policy.update({'campaign': 'cohort_scaling_v2', 'cohort': label, 'created_date': '2026-10-03',
                       'models': [chosen[n] for n in names], 'condition_mapping': {n: mapping[n] for n in names},
                       'condition_pairwise_changed_bounds': {n: changed[n] for n in names},
                       'distinct_conditions_per_member': {n: distinct[n] for n in names},
                       'requested_member_conditions': len(names) * 3, 'novel_member_conditions': sum(distinct[n] for n in names),
                       'source_files': source_files, 'script_sha256': dependencies, 'execution_blocks': schedules,
                       'order_scope': 'Three screening Latin rotations balance condition positions; every arm/cohort shares each block condition order, and common members preserve relative order. Cohort execution order alternates by block (2:1, partial).',
                       'confirmation_scope': 'Screening only. Any independent confirmation is separately registered after review; no automatic continuation.',
                       'selection_path': relative(selection_path), 'source_registry': relative(registry_path),
                       'source_registry_sha256': sha(registry_path), 'structure': structures[label]})
        path = CFG / label / 'pilot_policy.json'
        write_json(path, policy)
        cohort_info[label] = {'members': len(names), 'policy_path': relative(path), 'policy_sha256': sha(path)}
    preflight = {'state': 'passed_solver_free', 'models': 100, 'source_gates': gates, 'structures': structures,
                 'source_selection_sha256': sha(selection_path), 'source_registry_sha256': sha(registry_path),
                 'conditions': old['conditions'], 'query_availability': {label: {q: sum(any(x['name'] == q and x['state'] == 'selected' for x in chosen[n]['queries']) for n in selection['subsets'][label]) for q in ['growth', 'acetate', 'butyrate']} for label in COHORTS},
                 'requested_and_distinct': {label: {'requested': len(selection['subsets'][label]) * 3, 'distinct': sum(distinct[n] for n in selection['subsets'][label])} for label in COHORTS},
                 'solver_calls': 0, 'native_models': 0}
    write_json(OUT / 'preflight.json', preflight)
    master = {'campaign': 'cohort_scaling_v2', 'created_date': '2026-10-03', 'state': 'frozen_before_native_execution',
              'cohorts': cohort_info, 'source_files': source_files, 'script_sha256': dependencies,
              'preflight_path': relative(OUT / 'preflight.json'), 'preflight_sha256': sha(OUT / 'preflight.json'),
              'smoke': {'cohort': 'baseline25', 'first_members': 4, 'blocks': 1, 'trials': 8},
              'screen': {'blocks': 3, 'trials': 48, 'cohort_order': [COHORTS, list(reversed(COHORTS)), COHORTS]},
              'confirmation': 'not_registered_not_executed', 'review_required': True}
    write_json(CFG / 'pilot_policy.json', master)
    print(json.dumps({'state': preflight['state'], 'policy_sha256': sha(CFG / 'pilot_policy.json'),
                      'cohorts': cohort_info, 'requested_and_distinct': preflight['requested_and_distinct'],
                      'union_columns': {k: v['union_columns'] for k, v in structures.items()}}, indent=2))


def artifact_prepare(cohort, phase, block, limit):
    master = verify_master(True)
    configure(cohort)
    policy = json.loads((R.CFG / 'pilot_policy.json').read_text())
    R.verify_policy(policy)
    destination = R.OUT / phase / f'artifacts_b{block}'
    assert not destination.exists()
    destination.mkdir(parents=True)
    with open(policy['compute_lock'], 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for kind in ['members', 'union']:
            cmd = [sys.executable, str(Path(__file__)), 'artifact-package', '--cohort', cohort, '--phase', phase,
                   '--kind', kind, '--destination', str(destination)]
            if limit:
                cmd += ['--limit', str(limit)]
            with (destination / (kind + '_preparation.log')).open('w') as stream:
                subprocess.run(cmd, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=True)
        members = json.loads((destination / 'members_preparation.json').read_text())
        union = json.loads((destination / 'union_preparation.json').read_text())
        write_json(destination / 'manifest.json', {'state': 'completed', 'policy_sha256': sha(R.CFG / 'pilot_policy.json'),
                   'master_policy_sha256': sha(CFG / 'pilot_policy.json'), 'members': members['members'],
                   'member_package': {k: v for k, v in members.items() if k != 'members'}, 'union': union})


def preserve_attempt(paths, destination):
    destination.mkdir(parents=True, exist_ok=False)
    for path in paths:
        if path.exists():
            shutil.copy2(path, destination / path.name)


def technical_failure(text):
    return any(token in text.lower() for token in [
        'license', 'hostid', 'host id', 'failed to connect', 'connection refused',
        'network is unreachable', 'temporary failure in name resolution',
        'no module named', 'cannot open shared object file'])


def run(phase, resume_technical=False):
    master = verify_master(True)
    if phase == 'screen':
        gate = json.loads((OUT / 'smoke' / 'parity.json').read_text())
        assert gate['state'] == 'passed' and gate['master_policy_sha256'] == sha(CFG / 'pilot_policy.json')
    aggregate_path = OUT / phase / 'manifest.json'
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    if aggregate_path.exists():
        assert resume_technical, 'Existing campaign requires explicit --resume-technical'
        state = json.loads(aggregate_path.read_text())
        assert state['state'] in ['failed', 'running'] and state['master_policy_sha256'] == sha(CFG / 'pilot_policy.json')
        # Classify all unsuccessful attempts before changing any manifest.
        failure_logs = [_in_archive(ROOT, r['log']) for r in state['trials'] if r['exit_code'] != 0]
        failure_texts = [p.read_text() for p in failure_logs]
        for cohort in (['baseline25'] if phase == 'smoke' else COHORTS):
            old_manifest = OUT / cohort / phase / 'manifest.json'
            if old_manifest.exists():
                prior = json.loads(old_manifest.read_text())
                for row in prior['artifact_preparations']:
                    if row['exit_code'] != 0:
                        parent = _in_archive(ROOT, row['log'])
                        artifact_dir = old_manifest.parent / f"artifacts_b{row['block']}"
                        children = sorted(artifact_dir.glob('*_preparation.log'))
                        failure_texts.append('\n'.join(p.read_text() for p in [parent, *children]))
        assert failure_texts and all(technical_failure(text) for text in failure_texts), 'Resume restricted to recorded technical startup/license/network failures'
        preserve_attempt([aggregate_path], OUT / phase / 'attempts' / stamp)
        state['trials'] = [r for r in state['trials'] if r['exit_code'] == 0]
        state['state'] = 'running'
    else:
        assert not resume_technical, 'No previous failed attempt to resume'
        state = {'state': 'running', 'phase': phase, 'master_policy_sha256': sha(CFG / 'pilot_policy.json'), 'trials': []}
    write_json(aggregate_path, state)
    cohorts = ['baseline25'] if phase == 'smoke' else COHORTS
    manifests = {}
    for cohort in cohorts:
        configure(cohort)
        p = R.OUT / phase / 'manifest.json'
        if p.exists():
            assert resume_technical
            prior = json.loads(p.read_text())
            assert prior['policy_sha256'] == sha(R.CFG / 'pilot_policy.json')
            preserve_attempt([p], R.OUT / phase / 'attempts' / stamp)
            prior['trials'] = [r for r in prior['trials'] if r['exit_code'] == 0]
            prior['artifact_preparations'] = [r for r in prior['artifact_preparations'] if r['exit_code'] == 0]
            prior['state'] = 'running'
            manifests[cohort] = prior
        else:
            manifests[cohort] = {'state': 'running', 'phase': phase, 'policy_sha256': sha(R.CFG / 'pilot_policy.json'), 'trials': [], 'artifact_preparations': []}
        write_json(p, manifests[cohort])
    for block in range(1 if phase == 'smoke' else 3):
        order = cohorts if phase == 'smoke' else master['screen']['cohort_order'][block]
        for cohort in order:
            configure(cohort)
            policy = json.loads((R.CFG / 'pilot_policy.json').read_text())
            target = R.OUT / phase
            manifest = manifests[cohort]
            cmd = [sys.executable, str(Path(__file__)), 'prepare-artifacts', '--cohort', cohort, '--phase', phase, '--block', str(block)]
            if phase == 'smoke':
                cmd += ['--limit', '4']
            log = target / f'artifacts_b{block}.log'
            artifact_dir = target / f'artifacts_b{block}'
            prior_preparation = [r for r in manifest['artifact_preparations'] if r['block'] == block]
            if prior_preparation:
                assert len(prior_preparation) == 1 and prior_preparation[0]['exit_code'] == 0
                saved = json.loads((artifact_dir / 'manifest.json').read_text())
                assert saved['state'] == 'completed' and saved['policy_sha256'] == sha(R.CFG / 'pilot_policy.json')
                result = subprocess.CompletedProcess(cmd, 0)
            else:
                if artifact_dir.exists():
                    assert resume_technical
                    artifact_dir.rename(target / 'attempts' / stamp / artifact_dir.name)
                if log.exists():
                    assert resume_technical
                    log.rename(target / 'attempts' / stamp / log.name)
                with log.open('w') as stream:
                    result = subprocess.run(cmd, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT)
                manifest['artifact_preparations'].append({'block': block, 'exit_code': result.returncode, 'log': relative(log)})
            write_json(target / 'manifest.json', manifest)
            if result.returncode:
                state['state'] = manifest['state'] = 'failed'
                write_json(target / 'manifest.json', manifest)
                write_json(aggregate_path, state)
                raise SystemExit(result.returncode)
            for arm in policy['execution_blocks'][phase][block]['arms']:
                name = f"{arm['framework']}__{arm['strategy']}__b{block}"
                output = target / (name + '.json')
                completed = [r for r in manifest['trials'] if (r['framework'], r['strategy'], r['block']) == (arm['framework'], arm['strategy'], block)]
                if completed:
                    assert len(completed) == 1 and completed[0]['exit_code'] == 0
                    saved = json.loads(output.read_text())
                    assert saved['state'] == 'completed' and saved['policy_sha256'] == sha(R.CFG / 'pilot_policy.json')
                    continue
                if output.exists():
                    assert resume_technical
                    saved = json.loads(output.read_text())
                    assert saved['state'] == 'failed' and technical_failure(saved.get('error', '') + saved.get('traceback', ''))
                    output.rename(target / 'attempts' / stamp / output.name)
                cmd = [sys.executable, str(Path(__file__)), 'worker', '--cohort', cohort, '--phase', phase, '--block', str(block),
                       '--framework', arm['framework'], '--strategy', arm['strategy'], '--destination', str(output)]
                if phase == 'smoke':
                    cmd += ['--limit', '4']
                # A failed union worker can leave its source-only union sidecar.
                # Preserve it with the failed attempt instead of replacing it.
                sidecar = target / (name + '_union.json')
                if sidecar.exists():
                    assert resume_technical
                    sidecar.rename(target / 'attempts' / stamp / sidecar.name)
                log = target / (name + '.log')
                if log.exists():
                    assert resume_technical
                    log.rename(target / 'attempts' / stamp / log.name)
                with log.open('w') as stream:
                    result = subprocess.run(cmd, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT)
                row = dict(arm, block=block, file=relative(output), log=relative(log), exit_code=result.returncode)
                manifest['trials'].append(row)
                state['trials'].append(dict(row, cohort=cohort))
                write_json(target / 'manifest.json', manifest)
                write_json(aggregate_path, state)
                print(json.dumps(dict(row, cohort=cohort)), flush=True)
                if result.returncode:
                    state['state'] = manifest['state'] = 'failed'
                    write_json(target / 'manifest.json', manifest)
                    write_json(aggregate_path, state)
                    raise SystemExit(result.returncode)
    for cohort, manifest in manifests.items():
        manifest['state'] = 'completed'
        write_json(OUT / cohort / phase / 'manifest.json', manifest)
    state['state'] = 'completed'
    write_json(aggregate_path, state)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=['prepare', 'verify', 'run', 'worker', 'prepare-artifacts', 'artifact-package'])
    p.add_argument('--phase', choices=['smoke', 'screen'], default='smoke')
    p.add_argument('--cohort', choices=COHORTS, default='baseline25')
    p.add_argument('--block', type=int, default=0)
    p.add_argument('--limit', type=int)
    p.add_argument('--resume-technical', action='store_true')
    p.add_argument('--framework', choices=['cobra', 'strata', 'native'])
    p.add_argument('--strategy', choices=sorted({a['strategy'] for a in R.ARMS}))
    p.add_argument('--destination', type=Path)
    p.add_argument('--kind', choices=['members', 'union'])
    a = p.parse_args()
    if a.action == 'prepare':
        prepare()
    elif a.action == 'verify':
        master = verify_master()
        assert sha(_in_archive(ROOT, master['preflight_path'])) == master['preflight_sha256']
        for cohort in COHORTS:
            configure(cohort)
            R.verify_policy(json.loads((R.CFG / 'pilot_policy.json').read_text()))
        print('All frozen policies, sources and producers verified; no native models or solves.')
    else:
        verify_master(True)
        configure(a.cohort)
        if a.action == 'run':
            run(a.phase, a.resume_technical)
        elif a.action == 'prepare-artifacts':
            artifact_prepare(a.cohort, a.phase, a.block, a.limit)
        elif a.action == 'artifact-package':
            assert a.kind and a.destination
            A.prepare_one(a.kind, a.destination, a.limit)
        else:
            assert {'framework': a.framework, 'strategy': a.strategy} in R.ARMS
            assert a.destination and not a.destination.exists()
            R.worker(a.framework, a.strategy, a.phase, a.block, a.destination, a.limit)


if __name__ == '__main__':
    main()
