"""Parent-owned ledger and process deadlines for exact validation operations."""
import gzip
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

from census_mixed_exact import prepare
from census_rational_smt import check_proof, negative_qualified

REPO = Path(__file__).resolve().parents[2]


def load(path):
    path = Path(path)
    if path.name.endswith('.gz'):
        with gzip.open(path, 'rt') as stream: return json.load(stream)
    return json.loads(path.read_text())


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(value, indent=2, sort_keys=True) + '\n').encode()
    temp = path.with_name(path.name + '.tmp')
    if path.name.endswith('.gz'):
        with temp.open('wb') as stream, gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0) as gz:
            gz.write(raw)
    else: temp.write_bytes(raw)
    temp.replace(path)


def operation(request, ledger, *, folder, key, limit_sec):
    folder = Path(folder)
    output = folder / 'raw' / (key + '_worker.json.gz')
    if output.exists(): return load(output)
    inp = folder / 'requests' / (key + '.json.gz')
    marker = folder / 'requests' / (key + '_started.json')
    checkpoint = folder / 'raw' / (key + '_points.jsonl')
    request = {**request, 'folder': str(folder), 'key': key, 'limit_sec': limit_sec,
               'marker': str(marker), 'output': str(output), 'checkpoint': str(checkpoint)}
    save(inp, request)
    output.parent.mkdir(parents=True, exist_ok=True)
    logs = folder / 'logs'; logs.mkdir(exist_ok=True)
    t0 = time.perf_counter()
    with ledger.call(stage='bounded_' + request.get('engine', 'clingo_lpx_brave'), kind=request['kind'],
                     detail={'key': key, 'hard_process_deadline_sec': limit_sec,
                             'query_sha256': request.get('spec', {}).get('sha256')}) as record:
        with (logs / (key + '.log')).open('w') as stream:
            child = subprocess.Popen([sys.executable, str(REPO / 'scripts/census/census_validation_worker_translation_audit.py'), str(inp)],
                                     cwd=REPO, stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
            killed = False
            try: child.wait(timeout=limit_sec)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid, signal.SIGKILL); child.wait(); killed = True
        if output.exists():
            result = load(output)
        else:
            result = {'status': 'process_timeout' if killed else 'worker_error',
                      'engine': request.get('engine', 'clingo_lpx_brave'), 'point': None,
                      'audit': None, 'proof_file': None, 'proposed_closed': False,
                      'query_sha256': request.get('spec', {}).get('sha256')}
            if checkpoint.exists():
                updates = [json.loads(line) for line in checkpoint.read_text().splitlines()]
                known = {j for row in updates if row['audit']['valid'] for j in row['audit']['support']}
                result.update(updates=updates, a_minus=sorted(known), brave_atoms=updates[-1]['atoms'] if updates else [])
        result.update(process_wall_sec=time.perf_counter() - t0, hard_process_deadline_sec=limit_sec,
                      killed_at_deadline=killed, native_api_started=marker.exists(), returncode=child.returncode,
                      worker_input=str(inp.relative_to(REPO)), worker_output=str(output.relative_to(REPO)),
                      worker_log=str((logs / (key + '.log')).relative_to(REPO)))
        record.done(status=result['status'], runtime_sec=result['process_wall_sec'],
                    native_api_started=result['native_api_started'], killed_at_deadline=killed,
                    worker_returncode=child.returncode)
    save(output, result)
    return result


def solve(spec, data, ledger, *, engine, limit_sec, key, folder, seed=0):
    return operation({'kind': 'smt', 'spec': spec, 'data': data, 'engine': engine, 'seed': seed}, ledger,
                     folder=folder, key=key + '_' + engine, limit_sec=limit_sec)


def qualify_negative(spec, data, ledger, *, folder, key, solver_sec, checker_sec, seed=0):
    first = solve(spec, data, ledger, engine='z3', limit_sec=solver_sec, key=key, folder=folder, seed=seed)
    second = solve(spec, data, ledger, engine='cvc5', limit_sec=solver_sec, key=key, folder=folder, seed=seed)
    proof = check_proof(second, ledger, folder=folder, key=key, limit_sec=checker_sec) if second['status'] == 'unsat' else None
    return {'spec': spec, 'first': first, 'second': second, 'proof_check': proof,
            'qualified_negative': bool(proof and negative_qualified(first, second, proof))}
