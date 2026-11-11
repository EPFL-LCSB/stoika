#!/usr/bin/env python
"""Recheck selected preserved timeout proofs under a separately declared budget."""
import gzip
import hashlib
import json
from pathlib import Path
import shutil
from census_ledger import CensusLedger
from census_rational_smt import check_proof, negative_qualified

REPO = Path(__file__).resolve().parents[2]
SOURCE = REPO / 'results/census/exact_biology_reduced'
OUT = REPO / 'results/census/exact_proof_extension'
KEYS = ['glcd_unavailable_min_C13_2', 'native_C10_unseen_1', 'glcd_unavailable_C15_unseen_1']
LIMITS = {'glcd_unavailable_min_C13_2': 360, 'native_C10_unseen_1': 360,
          'glcd_unavailable_C15_unseen_1': 900}


def load(path):
    if path.suffix == '.gz':
        with gzip.open(path, 'rt') as stream: return json.load(stream)
    return json.loads(path.read_text())
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path, data): path.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    inputs = [Path(__file__).resolve(), REPO / 'scripts/census/census_ledger.py',
              REPO / 'scripts/census/census_rational_smt.py', SOURCE / 'protocol.json']
    if not (OUT / 'proof_tools').exists(): shutil.copytree(SOURCE / 'proof_tools', OUT / 'proof_tools')
    reports = []
    for key in KEYS:
        raw = SOURCE / 'raw' / (key + '.json.gz'); r = load(raw)
        if r['first']['status'] != r['second']['status'] or r['first']['status'] != 'unsat':
            raise RuntimeError('Selected query has no matching exact negatives')
        inputs.append(raw)
        for name in [r['second']['smt_file'], r['second']['proof_file']]:
            src = SOURCE / name; dst = OUT / name; dst.parent.mkdir(exist_ok=True)
            if not dst.exists(): shutil.copy2(src, dst)
            if sha(src) != sha(dst): raise RuntimeError('Copied proof or input differs')
            inputs += [src, dst]
        reports.append(r)
    inputs += [p for p in (OUT / 'proof_tools').rglob('*') if p.is_file()]
    protocol = {'phase_id': 'census_exact_proof_extension_20261004b', 'call_cap': 8, 'wall_cap_sec': 3600,
        'checker_sec_by_key': LIMITS, 'keys': KEYS, 'source_phase': str(SOURCE.relative_to(REPO)),
        'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in inputs},
        'scope': 'External checks of unchanged preserved cvc5 refutations after original checker timeouts. No new SMT solving; original protocols, records, logs and open brackets remain unchanged.'}
    protocol_path = OUT / 'protocol.json'
    if protocol_path.exists() and load(protocol_path) != protocol: raise RuntimeError('Frozen proof-extension inputs changed')
    if not protocol_path.exists(): save(protocol_path, protocol)
    ledger = CensusLedger.open(OUT / 'native_calls.jsonl', phase_id=protocol['phase_id'],
                              call_cap=protocol['call_cap'], wall_cap_sec=protocol['wall_cap_sec'])
    results = []
    try:
        for r in reports:
            path = OUT / (r['key'] + '.json')
            if path.exists(): results.append(load(path)); continue
            checked = check_proof(r['second'], ledger, folder=OUT, key=r['key'], limit_sec=protocol['checker_sec_by_key'][r['key']])
            result = {'key': r['key'], 'query_sha256': r['spec']['sha256'], 'proof_check': checked,
                      'qualified_negative': negative_qualified(r['first'], r['second'], checked),
                      'original_raw_file': str((SOURCE / 'raw' / (r['key'] + '.json.gz')).relative_to(REPO))}
            save(path, result); results.append(result)
            print(r['key'], 'extended proof check', result['qualified_negative'], checked['wall_sec'], flush=True)
        save(OUT / 'verification.json', {'results': results, 'all_selected_refutations_checked': all(r['qualified_negative'] for r in results),
                                        'external_calls': ledger.used, 'native_optimization_started': False})
    finally:
        ledger.close()


if __name__ == '__main__': main()
