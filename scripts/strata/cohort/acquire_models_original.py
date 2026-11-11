#!/usr/bin/env python3
"""Recover preselected historical AGORA2 MAT files using verified HTTP ranges.

No numerical solves, no model repairs, no new model selection.
"""
from __future__ import annotations

import argparse
import collections
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import traceback
from urllib.parse import urlencode
import zlib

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


DATA = _in_archive(ROOT, 'data/cohort/original')
REGISTRY = _in_archive(ROOT, 'configs/strata/cohort/original/cohort_registry.json')
POLICY = REGISTRY.with_name('pilot_policy.json')
SELECTION = _in_archive(ROOT, 'configs/strata/cohort/pilot/cohort_registry.json')
API = 'https://vmh.life/api/reconstructionFiles'
ARCHIVES = [
    ('A_C', 'AGORA2_annotatedMat_A_C.zip.zip', 558889572),
    ('D_F', 'AGORA2_annotatedMat_D_F.zip.zip', 784970477),
    ('G_P', 'AGORA2_annotatedMat_G_P.zip.zip', 460994623),
    ('R_Y', 'AGORA2_annotatedMat_R_Y.zip', 638128925),
]
ALIASES = {'acetate': ['EX_ac(e)', 'EX_ac[e]', 'EX_ac_e', 'EX_ac_e_'],
           'butyrate': ['EX_but(e)', 'EX_but[e]', 'EX_but_e', 'EX_but_e_']}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_frozen_inputs():
    """Once benchmark policy exists, acquisition becomes read-only verification."""
    if not POLICY.exists():
        return False
    policy = json.loads(POLICY.read_text())
    if (_in_archive(ROOT, policy['source_registry'])).resolve() != REGISTRY.resolve():
        raise ValueError('Frozen policy references a different cohort registry')
    if sha(REGISTRY) != policy['source_registry_sha256']:
        raise ValueError('Frozen cohort registry hash mismatch')
    registry = json.loads(REGISTRY.read_text())
    by_id = {entry['model_id']: entry for entry in registry['models']}
    verified = 0
    for entry in registry['models']:
        for path_key, hash_key in [('original_path', 'sha256'),
                                   ('canonical_path', 'canonical_sha256')]:
            if hash_key not in entry:
                if entry.get('acquisition_status') == 'ready':
                    raise ValueError(f"Missing frozen {hash_key}: {entry['model_id']}")
                continue
            if sha(ROOT / entry[path_key]) != entry[hash_key]:
                raise ValueError(f"Frozen {path_key} hash mismatch: {entry['model_id']}")
            verified += 1
    for model in policy['models']:
        entry = by_id[model['model_id']]
        if (model['canonical_path'] != entry['canonical_path'] or
                model['canonical_sha256'] != entry['canonical_sha256']):
            raise ValueError(f"Policy/registry canonical input mismatch: {model['model_id']}")
    print(f'Frozen cohort verified: registry and {verified} raw/canonical files; '
          'no downloads or writes performed.', flush=True)
    return True


def relative(path):
    return str(path.relative_to(ROOT))


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(data, indent=2) + '\n')
    tmp.replace(path)


def fetch_range(url, start, stop, total, target):
    """Require exact HTTP 206 response and byte count; cap the transfer size."""
    target.parent.mkdir(parents=True, exist_ok=True)
    headers = target.with_suffix(target.suffix + '.headers')
    size = stop - start + 1
    if not target.exists():
        partial = target.with_suffix(target.suffix + '.download')
        subprocess.run(['curl', '--fail', '--location', '--silent', '--show-error',
                        '--max-time', '90', '--retry', '2', '--retry-delay', '1',
                        '--max-filesize', str(size), '--range', f'{start}-{stop}',
                        '--user-agent', 'Mozilla/5.0', '--dump-header', str(headers),
                        url, '--output', str(partial)], check=True)
        partial.replace(target)
    expected = f'content-range: bytes {start}-{stop}/{total}'
    if target.stat().st_size != size or expected not in headers.read_text().lower():
        raise ValueError(f'Unexpected HTTP range response for {target}')
    return target.read_bytes()


def catalogue():
    archives = []
    all_entries = {}
    for group, filename, size in ARCHIVES:
        path = f'AGORA2/version2.01/mat_files/zipped/{filename}'
        url = API + '?' + urlencode({'download': path})
        cache = DATA / 'archive_metadata' / group
        tailpath = cache / 'zip_tail.bin'
        tail = fetch_range(url, size - 65557, size - 1, size, tailpath)
        end = tail.rfind(b'PK\x05\x06')
        if end < 0:
            raise ValueError('ZIP end record missing')
        eocd = struct.unpack_from('<4s4H2IH', tail, end)
        n_entries, central_size, central_start = eocd[4], eocd[5], eocd[6]
        centralpath = cache / 'central_directory.bin'
        central = fetch_range(url, central_start, central_start + central_size - 1,
                              size, centralpath)
        pos = 0
        entries = []
        while pos < len(central):
            fields = struct.unpack_from('<4s6H3I5H2I', central, pos)
            assert fields[0] == b'PK\x01\x02'
            namelen, extralen, commentlen = fields[10:13]
            name = central[pos + 46:pos + 46 + namelen].decode()
            entry = {'archive_group': group, 'archive_url': url, 'archive_bytes': size,
                     'entry_name': name, 'compression_method': fields[4],
                     'crc32': fields[7], 'compressed_bytes': fields[8],
                     'uncompressed_bytes': fields[9], 'local_header_offset': fields[16],
                     'general_purpose_flags': fields[3]}
            entries.append(entry)
            base = Path(name).name
            if base in all_entries:
                raise ValueError(f'Ambiguous archive entry {base}')
            all_entries[base] = entry
            pos += 46 + namelen + extralen + commentlen
        assert len(entries) == n_entries
        meta = {'group': group, 'url': url, 'archive_path': path, 'archive_bytes': size,
                'central_directory_path': relative(centralpath),
                'central_directory_sha256': sha(centralpath),
                'central_directory_offset': central_start, 'central_directory_bytes': central_size,
                'zip_tail_path': relative(tailpath), 'zip_tail_sha256': sha(tailpath),
                'entry_count': n_entries, 'entries': entries}
        write(cache / 'entries.json', meta)
        archives.append({k: v for k, v in meta.items() if k != 'entries'})
        print(f'Indexed {filename}: {n_entries} entries, {central_size} directory bytes', flush=True)
    return archives, all_entries


def plan():
    selection = json.loads(SELECTION.read_text())
    archives, entries = catalogue()
    registry = {
        'schema_version': 1, 'cohort_id': 'agora2_201_historical_mat_same_selection_v1',
        'source_collection': 'AGORA2', 'source_version': '2.01',
        'source_publication': selection['source_publication'],
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'selection_registry_path': relative(SELECTION), 'selection_registry_sha256': sha(SELECTION),
        'selection': {'rule': 'Exactly the same 25 organisms selected before the original pilot. Match original MAT archive entry names exactly to those selected names. No selection by growth, numerical feasibility, or timing.',
                      'retained_invalid_current_api_export': True},
        'source_scope': 'Individual original MAT entries retrieved from versioned AGORA2 2.01 ZIP archives by HTTP Range; ZIP CRC and uncompressed length verified.',
        'archives': archives,
        'biological_condition': {'bounds': 'Original MAT bounds retained unchanged.',
                                 'objective': 'Original MAT objective retained unchanged.',
                                 'interpretation': 'As-archived capability screen; no common diet imposed.'},
        'query_plan': dict(selection['query_plan'], product_aliases=ALIASES,
                           alias_provenance='Fixed aliases inherited from the original pilot policy; original MAT exchange identifiers verified directly, including EX_ac(e) and EX_but(e).'),
        'numerical_optimizations_performed_by_acquisition': 0,
        'models': [],
    }
    for old in selection['models']:
        expected = old['model_id'] + '.mat'
        entry = entries.get(expected)
        model = {'model_id': old['model_id'], 'organism': old['organism'], 'genus': old['genus'],
                 'format': 'mat', 'original_path': relative(DATA / 'originals' / expected),
                 'canonical_path': relative(DATA / 'canonical' / (old['model_id'] + '.json')),
                 'previous_api_acquisition_status': old['acquisition_status'],
                 'previous_api_source_sha256': old.get('sha256'),
                 'previous_api_canonical_sha256': old.get('canonical_sha256'),
                 'source_version_metadata': old['source_version_metadata'],
                 'acquisition_status': 'planned' if entry else 'missing_archive_entry'}
        if entry:
            model.update(source_url=entry['archive_url'], archive_entry=entry)
        registry['models'].append(model)
    write(REGISTRY, registry)
    return registry


def retrieve(entry):
    original = _in_archive(ROOT, entry['original_path'])
    source = entry['archive_entry']
    cache = DATA / 'archive_payloads' / entry['model_id']
    start = source['local_header_offset']
    header = fetch_range(source['archive_url'], start, start + 29,
                         source['archive_bytes'], cache / 'local_header.bin')
    fields = struct.unpack('<4s5H3I2H', header)
    assert fields[0] == b'PK\x03\x04'
    assert fields[3] == source['compression_method']
    namelen, extralen = fields[-2:]
    raw_name = fetch_range(source['archive_url'], start + 30, start + 29 + namelen,
                           source['archive_bytes'], cache / 'entry_name.bin')
    assert raw_name.decode() == source['entry_name']
    payload_start = start + 30 + namelen + extralen
    compressed_path = cache / 'compressed_payload.bin'
    compressed = fetch_range(source['archive_url'], payload_start,
                             payload_start + source['compressed_bytes'] - 1,
                             source['archive_bytes'], compressed_path)
    if source['compression_method'] == 8:
        raw = zlib.decompress(compressed, -15)
    elif source['compression_method'] == 0:
        raw = compressed
    else:
        raise ValueError('Unsupported ZIP compression method')
    assert len(raw) == source['uncompressed_bytes']
    assert (zlib.crc32(raw) & 0xffffffff) == source['crc32']
    if original.exists() and original.read_bytes() != raw:
        raise ValueError(f'Frozen original changed: {original}')
    original.parent.mkdir(parents=True, exist_ok=True)
    original.write_bytes(raw)
    entry.update(sha256=sha(original), bytes=len(raw), zip_crc32_verified=True,
                 compressed_payload_sha256=sha(compressed_path),
                 compressed_payload_path=relative(compressed_path),
                 retrieved_utc=datetime.now(timezone.utc).isoformat())


def convert(entry):
    import cobra
    import numpy as np
    from scipy.io import loadmat
    from scipy import sparse
    from cobra.util.array import create_stoichiometric_matrix
    from cobra.util.solver import linear_reaction_coefficients
    cobra.Configuration().solver = 'glpk'
    model = cobra.io.load_matlab_model(str(_in_archive(ROOT, entry['original_path'])))
    objective = {r.id: float(c) for r, c in linear_reaction_coefficients(model).items()}
    if not objective:
        raise ValueError('No original MAT objective')
    raw = loadmat(str(_in_archive(ROOT, entry['original_path'])), simplify_cells=True)
    structures = [value for key, value in raw.items() if not key.startswith('__')
                  and isinstance(value, dict) and 'S' in value and 'rxns' in value]
    assert len(structures) == 1
    raw = structures[0]
    raw_rxns = np.asarray(raw['rxns']).reshape(-1).astype(str)
    raw_mets = np.asarray(raw['mets']).reshape(-1).astype(str)
    assert list(raw_rxns) == [r.id for r in model.reactions]
    assert list(raw_mets) == [m.id for m in model.metabolites]
    raw_s = sparse.csc_matrix(raw['S'])
    loaded_s = sparse.csc_matrix(create_stoichiometric_matrix(model, array_type='lil'))
    assert raw_s.shape == loaded_s.shape == (len(raw_mets), len(raw_rxns))
    difference = raw_s - loaded_s
    difference.eliminate_zeros()
    assert difference.nnz == 0
    for field, observed in [('lb', [r.lower_bound for r in model.reactions]),
                            ('ub', [r.upper_bound for r in model.reactions]),
                            ('c', [objective.get(r.id, 0) for r in model.reactions])]:
        values = np.asarray(raw[field]).reshape(-1)
        assert values.shape == (len(raw_rxns),)
        assert np.array_equal(values, np.asarray(observed))
    b = np.asarray(raw['b']).reshape(-1)
    assert b.shape == (len(raw_mets),) and np.all(b == 0)
    if 'csense' in raw:
        senses = np.asarray(raw['csense']).reshape(-1).astype(str)
        assert senses.shape == (len(raw_mets),) and np.all(senses == 'E')
    raw_sense = str(raw.get('osenseStr', 'max' if raw.get('osense', -1) == -1 else 'min'))
    assert raw_sense == model.objective.direction
    if 'A' in raw and getattr(raw['A'], 'size', 0):
        extra = sparse.csc_matrix(raw['A'])
        assert extra.shape == raw_s.shape
        difference = extra - raw_s
        difference.eliminate_zeros()
        assert difference.nnz == 0
    entry['raw_mat_validation'] = {
        'state': 'passed_exact_numeric_input', 'raw_loader': 'scipy.io.loadmat',
        'reaction_and_metabolite_order_exact': True, 'S_exact': True,
        'lb_ub_c_exact': True, 'b_all_zero': True,
        'csense_all_equalities': True, 'objective_sense': raw_sense,
        'A_if_present_identical_to_S': True,
        'rows': len(raw_mets), 'columns': len(raw_rxns),
        'nonzeros': int(raw_s.nnz),
    }
    canonical = _in_archive(ROOT, entry['canonical_path'])
    canonical.parent.mkdir(parents=True, exist_ok=True)
    cobra.io.save_json_model(model, str(canonical), sort=False, pretty=False)
    encoded = json.loads(canonical.read_text())
    reactions = {r.id: r for r in model.reactions}
    for r in encoded['reactions']:
        original = reactions[r['id']]
        assert (r['lower_bound'], r['upper_bound']) == original.bounds
        assert r.get('objective_coefficient', 0) == objective.get(r['id'], 0)
        assert r['metabolites'] == {m.id: c for m, c in original.metabolites.items()}
    reloaded = cobra.io.load_json_model(str(canonical))
    assert len(reloaded.reactions) == len(model.reactions)
    assert {r.id: float(c) for r, c in linear_reaction_coefficients(reloaded).items()} == objective
    queries = [{'name': 'growth', 'available': True, 'objective': objective,
                'sense': model.objective.direction,
                'objective_reaction_names': {rid: reactions[rid].name for rid in objective}}]
    for product, aliases in ALIASES.items():
        matches = [rid for rid in aliases if rid in reactions]
        if len(matches) > 1:
            raise ValueError(f'Ambiguous {product} exchange')
        if not matches:
            queries.append({'name': product, 'available': False, 'reason': 'No predeclared exchange alias in original MAT model.'})
        else:
            rxn = reactions[matches[0]]
            assert len(rxn.metabolites) == 1
            met, c = next(iter(rxn.metabolites.items()))
            queries.append({'name': product, 'available': True, 'reaction_id': rxn.id,
                            'reaction_name': rxn.name, 'metabolite_id': met.id, 'metabolite_name': met.name,
                            'objective': {rxn.id: 1.0 if c < 0 else -1.0}, 'sense': 'max',
                            'stoichiometry': float(c), 'original_bounds': list(rxn.bounds)})
    supports = collections.defaultdict(list)
    for r in model.reactions:
        for m, c in r.metabolites.items():
            supports[m.id].append({'reaction_id': r.id, 'coefficient': float(c)})
    singleton = {rid: {m.id: supports[m.id] for m in reactions[rid].metabolites if len(supports[m.id]) == 1}
                 for rid in objective}
    numerical = [{'id': r.id, 'bounds': list(r.bounds), 'objective': objective.get(r.id, 0),
                  'metabolites': sorted((m.id, float(c)) for m, c in r.metabolites.items())}
                 for r in model.reactions]
    entry.update(canonical_sha256=sha(canonical), canonical_bytes=canonical.stat().st_size,
                 source_model_id=model.id, n_reactions=len(model.reactions),
                 n_metabolites=len(model.metabolites), n_genes=len(model.genes),
                 n_nonzero_stoichiometry=sum(len(r.metabolites) for r in model.reactions),
                 objective=objective, objective_sense=model.objective.direction,
                 bounds_preserved=True, objective_preserved=True, stoichiometry_preserved=True,
                 numerical_input_sha256=hashlib.sha256(json.dumps(numerical, sort_keys=True).encode()).hexdigest(),
                 queries=queries, singleton_objective_metabolites=singleton, acquisition_status='ready')
    print(f"Ready {entry['model_id']}: {len(model.reactions)} reactions, objective {objective}, singleton biomass rows {singleton}", flush=True)
    return cobra.__version__


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int)
    args = parser.parse_args()
    if verify_frozen_inputs():
        return
    registry = json.loads(REGISTRY.read_text()) if REGISTRY.exists() else plan()
    for entry in registry['models'][:args.limit]:
        if entry['acquisition_status'] == 'ready':
            assert sha(_in_archive(ROOT, entry['original_path'])) == entry['sha256']
            assert sha(_in_archive(ROOT, entry['canonical_path'])) == entry['canonical_sha256']
            if entry.get('raw_mat_validation', {}).get('state') == 'passed_exact_numeric_input':
                continue
        if entry['acquisition_status'] == 'missing_archive_entry':
            print(f"Missing original entry {entry['model_id']}", flush=True)
            continue
        retrieve(entry)
        try:
            version = convert(entry)
            registry['canonicalization'] = {'library': 'COBRApy', 'version': version,
                'loader': 'cobra.io.load_matlab_model', 'writer': 'cobra.io.save_json_model',
                'solver_attached_during_loading': 'glpk', 'optimize_called': False}
        except Exception as error:
            entry.update(acquisition_status='invalid_source', load_error=str(error),
                         load_error_traceback=traceback.format_exc())
            print(f"Invalid original {entry['model_id']}: {error}", flush=True)
        write(REGISTRY, registry)
    registry['ready_models'] = sum(e['acquisition_status'] == 'ready' for e in registry['models'])
    registry['acquisition_complete'] = all(e['acquisition_status'] != 'planned' for e in registry['models'])
    write(REGISTRY, registry)
    print('Registry SHA256:', sha(REGISTRY), flush=True)


if __name__ == '__main__':
    main()
