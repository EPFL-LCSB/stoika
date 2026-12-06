#!/usr/bin/env python
"""C10 union closure attempts on the iML1515 glucose ATP task (atp_full, atp_expanded).

New phase results/census/genome_closure.

  exact      (4b) one residual Boolean-counter query (sum z <= 10, some unseen z = 1) run with z3 and
             cvc5 CONCURRENTLY as two worker processes; Ethos only if both are UNSAT.
  numerical  (4a) Gurobi expansion loop with the sanctioned explicit linear activity formulation, each
             Gurobi call in its own OS process (never forked from a process holding Gurobi). Every
             feasible point is audited numerically, then made exact (z3/cvc5, support inside S) and
             checked against all rows before it counts. An INFEASIBLE residual is numerical only.
  scip       optional SCIP (presolve off) cross-check of the final numerical residual.

Each stage invocation is one OS process with its own ledger file and phase_id.
"""
from __future__ import annotations

import argparse
from datetime import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import sys
import time

from census_ledger import CensusLedger

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'results/census/genome_closure'
CONFIG = REPO / 'configs/census/genome_closure.json'
WORKER = REPO / 'scripts/census/census_validation_worker.py'
MODULES = ['run_genome_closure.py', 'census_boolean_cardinality.py', 'census_mixed_exact.py',
           'census_rational_smt.py', 'census_rational_smt_reduced.py', 'census_ledger.py',
           'census_validation_worker.py', 'census_smt_audit_fast.py', 'census_lpx_union.py',
           'census_linear_activity.py', 'census_activity_numerics.py', 'census_union_thermo.py', 'census_union.py',
           'census_reference.py', 'qualify_publication_numerics.py', 'census_scip_linear.py',
           'run_validation_campaign.py', 'run_validation_targeted.py', 'run_cofactor_union_study.py',
           'census_process_queries.py']
GB = 1024 ** 3
AMENDMENT = ('v2 (2026-10-08, after v1 launches): adds --encoding arithmetic to the exact stage '
             '(census_mixed_exact arithmetic cardinality, the encoding of validation_campaign_20261005, qualified in '
             'mixed_validation_qualification_v3_20261005; identical proof tools) and a summarize stage. v1 processes '
             '(exact boolean atp_full/atp_expanded, numerical atp_full, scip atp_full) were launched under protocol_v1.json; '
             'the code paths they execute are unchanged in v2. '
             'v3: adds a minimum stage (exact C9 refutation attempt, Boolean counter; the archived targeted query) '
             'so that k* = 10 can be stated exactly if it qualifies; all earlier code paths unchanged. '
             'v4: adds a numerical-minimum stage (Gurobi C9 feasibility, Presolve=0, 12 threads to stay within the '
             '20-core budget while exact workers run); run_gurobi tolerates unseen=None and records the requested threads. '
             'v5: adds an exact-chunk stage: the residual unseen set is split into N deterministic contiguous chunks of the '
             'sorted list; each chunk query (sum z <= 10 and some chunk z = 1) goes through the same gate. The residual is '
             'refuted iff every chunk is refuted (its unseen disjunction is the OR of the chunk disjunctions). '
             'v6: adds cvc5-variant: the identical saved query run by cvc5 through the unchanged worker v4 smt() with an '
             'option override (nocheck: internal proof checking off, full strict proofs still produced, no trust, Ethos '
             'remains the external check; noproof: diagnostic only, never qualifies). run_engines gains optional '
             'child/extra_request parameters whose defaults keep v1-v5 behaviour.')


def load(path):
    path = Path(path)
    if path.name.endswith('.gz'):
        with gzip.open(path, 'rt') as stream: return json.load(stream)
    return json.loads(path.read_text())


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(value, indent=2, sort_keys=True, default=str) + '\n').encode()
    temp = path.with_name(path.name + '.tmp')
    if path.name.endswith('.gz'):
        with temp.open('wb') as stream, gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0) as gz:
            gz.write(raw)
    else:
        temp.write_bytes(raw)
    temp.replace(path)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b''): h.update(chunk)
    return h.hexdigest()


def now_local():
    return datetime.now().strftime('%Y-%m-%dT%H:%M:%S')


def hard_stop(plan):
    return datetime.fromisoformat(plan['hard_stop_local']).timestamp()


def note_pid(pid, role, key):
    with (OUT / 'pids.txt').open('a') as stream:
        stream.write(f'{pid}\t{os.getpgid(pid)}\t{role}\t{key}\t{now_local()}\n')


def mem_available_gb():
    for line in Path('/proc/meminfo').read_text().splitlines():
        if line.startswith('MemAvailable:'): return int(line.split()[1]) / 1024 ** 2
    return float('inf')


def limit_memory(gb):
    def apply():
        limit = int(gb * GB)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    return apply


# ---------------------------------------------------------------- freeze
def freeze(plan):
    OUT.mkdir(parents=True, exist_ok=True)
    tools = REPO / plan['proof_tools_source']
    if not load(tools / 'verification.json')['qualification_passed']: raise RuntimeError('Boolean backend not qualified')
    if not (OUT / 'proof_tools').exists(): shutil.copytree(tools / 'proof_tools', OUT / 'proof_tools')
    for p in (tools / 'proof_tools').rglob('*'):
        if p.is_file() and sha(p) != sha(OUT / 'proof_tools' / p.relative_to(tools / 'proof_tools')):
            raise RuntimeError('Copied proof tool differs')
    inputs = [CONFIG, tools / 'protocol.json', tools / 'verification.json',
              REPO / 'results/census/validation_campaign/protocol.json',
              REPO / 'results/census/validation_targeted/protocol.json',
              REPO / plan['cofactor_frozen']]
    if sha(REPO / plan['cofactor_frozen']) != plan['cofactor_frozen_sha256']: raise RuntimeError('Cofactor family changed')
    for pool, spec in plan['pools'].items():
        if sha(REPO / spec['frozen']) != spec['frozen_sha256']: raise RuntimeError('Frozen family changed: ' + pool)
        inputs += [REPO / spec['frozen'], REPO / spec['archived_target'], REPO / spec['archived_minimum_C9']]
    mixed = REPO / 'results/census/mixed_validation_qualification_final'
    if not load(mixed / 'verification.json')['qualification_passed']: raise RuntimeError('Arithmetic backend not qualified')
    inputs += [mixed / 'protocol.json', mixed / 'verification.json']
    inputs += [REPO / 'scripts/census' / name for name in MODULES]
    inputs += sorted(p for p in (OUT / 'proof_tools').rglob('*') if p.is_file())
    from census_toolchain import exact_deps  # docs/census/TOOLCHAIN.md
    sys.path.insert(0, str(exact_deps()))
    import z3, cvc5
    protocol = {'plan': plan, 'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in sorted(set(inputs))},
                'toolchain': {'z3': z3.get_version_string(), 'cvc5': cvc5.__version__,
                              'ethos_sha256': sha(OUT / 'proof_tools/ethos'), 'python': sys.version},
                'worker': str(WORKER.relative_to(REPO)),
                'previous_protocols': {p.name: sha(p) for p in sorted(OUT.glob('protocol_v*.json'))},
                'amendment': AMENDMENT}
    path = OUT / 'protocol.json'
    if path.exists():
        if load(path) != protocol: raise RuntimeError('Frozen genome_closure protocol changed')
    else:
        save(path, protocol)
    return protocol


# ---------------------------------------------------------------- exact helpers
def checked_point(b, point, epsilon, ceiling, unseen=None):
    """Same three audits as run_validation_campaign.checked_point."""
    from census_mixed_exact import audit_point
    result = audit_point(b['data'], point, b['counted'], epsilon, ceiling=ceiling, unseen=unseen)
    family = audit_point(b['untightened_data'], point, b['counted'], epsilon, ceiling=ceiling, unseen=unseen)
    projected = {v['name']: point[v['name']] for v in b['original_data']['variables']}
    native = audit_point(b['original_data'], projected, b['counted'], epsilon, ceiling=ceiling, unseen=unseen)
    if not all(r['valid'] for r in [result, family, native]):
        raise RuntimeError('Exact positive does not lift to original rows: ' +
                           json.dumps([r['failures'][:3] for r in [result, family, native]]))
    return {'point': point, 'support': result['support'], 'audit': result, 'untightened_audit': family, 'native_audit': native}


def possible_set(b):
    return {v['name'] for v in b['data']['variables'] if v['name'] in b['counted'] and (v['lb'], v['ub']) != (0., 0.)}


def archived_seeds(b, plan, pool):
    spec = plan['pools'][pool]
    target = load(REPO / spec['archived_target'])
    seeds = [checked_point(b, w['point'], plan['epsilon'], plan['ceiling']) for w in target['witnesses']]
    seen = set().union(*(set(w['support']) for w in seeds))
    if seen != set(spec['expected_a_minus']) or seen != set(target['a_minus']):
        raise RuntimeError('Archived inner set not reproduced')
    possible = possible_set(b)
    if len(possible) != spec['expected_possible'] or possible != set(target['a_plus']):
        raise RuntimeError('Admissible outer set not reproduced')
    return seeds, seen, possible


def run_engines(spec, data, ledger, plan, *, key, engines, solver_sec, hard_sec, memory_gb, cancel_on_positive=True,
                child_stage=None, extra_request=None):
    """Launch exact workers concurrently; parent owns the ledger; disk and memory guards."""
    ex = plan['exact']
    for folder in ['raw', 'requests', 'logs', 'artifacts']:
        (OUT / folder).mkdir(parents=True, exist_ok=True)
    children = {}
    t0 = time.time()
    deadline = min(t0 + hard_sec, hard_stop(plan))
    for engine in engines:
        output = OUT / 'raw' / f'{key}_{engine}_worker.json.gz'
        if output.exists():
            children[engine] = {'done': True, 'result': load(output)}
            continue
        request = {'kind': 'smt', 'spec': spec, 'data': data, 'engine': engine, 'seed': 0,
                   'folder': str(OUT), 'key': key, 'limit_sec': solver_sec,
                   'marker': str(OUT / 'requests' / f'{key}_{engine}_started.json'),
                   'output': str(output), 'checkpoint': str(OUT / 'raw' / f'{key}_{engine}_points.jsonl'),
                   **(extra_request or {})}
        inp = OUT / 'requests' / f'{key}_{engine}.json.gz'
        save(inp, request)
        record = ledger.reserve(stage='exact_' + engine + ('_' + child_stage if child_stage else ''), kind='smt',
                                detail={'key': key, 'query_sha256': spec['sha256'], 'ceiling': spec['query']['ceiling'],
                                        'unseen_size': None if spec['query']['unseen'] is None else len(spec['query']['unseen']),
                                        'fixed_support': spec['query'].get('fixed_support'),
                                        'solver_limit_sec': solver_sec, 'hard_process_deadline_sec': hard_sec,
                                        'concurrent_engines': engines, 'address_space_gb': memory_gb})
        log = (OUT / 'logs' / f'{key}_{engine}.log').open('w')
        command = ([sys.executable, str(WORKER), str(inp)] if child_stage is None else
                   [sys.executable, str(Path(__file__).resolve()), '--stage', child_stage, '--request', str(inp)])
        child = subprocess.Popen(command, cwd=REPO, stdout=log,
                                 stderr=subprocess.STDOUT, start_new_session=True, preexec_fn=limit_memory(memory_gb))
        note_pid(child.pid, 'smt_' + engine, key)
        children[engine] = {'done': False, 'child': child, 'record': record, 'log': log, 'inp': inp, 'output': output,
                            'killed': False, 'kill_reason': None, 't0': time.time()}

    def kill(engine, reason):
        c = children[engine]
        c['killed'], c['kill_reason'] = True, reason
        try: os.killpg(c['child'].pid, signal.SIGKILL)
        except ProcessLookupError: pass
        finish(engine)

    def finish(engine):
        c = children[engine]
        c['child'].wait(); c['log'].close()
        if c['output'].exists():
            result = load(c['output'])
        else:
            result = {'status': 'process_timeout' if c['kill_reason'] == 'hard_deadline' else (c['kill_reason'] or 'worker_error'),
                      'engine': engine, 'point': None, 'audit': None, 'proof_file': None, 'query_sha256': spec['sha256']}
        sizes = {p.name: p.stat().st_size for p in (OUT / 'artifacts').glob(f'{key}_{engine}*') if p.is_file()}
        result.update(process_wall_sec=time.time() - c['t0'], hard_process_deadline_sec=hard_sec,
                      killed=c['killed'], kill_reason=c['kill_reason'], returncode=c['child'].returncode,
                      native_api_started=(OUT / 'requests' / f'{key}_{engine}_started.json').exists(),
                      artifact_bytes=sizes, worker_input=str(c['inp'].relative_to(REPO)),
                      worker_log=str((OUT / 'logs' / f'{key}_{engine}.log').relative_to(REPO)))
        save(c['output'], result)
        c['record'].done(status=result['status'], runtime_sec=result['process_wall_sec'], native_sec=result.get('native_sec'),
                         killed=c['killed'], kill_reason=c['kill_reason'], artifact_bytes=sizes)
        c.update(done=True, result=result)
        print(now_local(), key, engine, result['status'], 'native_sec', result.get('native_sec'),
              'kill', c['kill_reason'], flush=True)

    last_guard = 0.
    try:
        while not all(c['done'] for c in children.values()):
            for engine, c in children.items():
                if not c['done'] and c['child'].poll() is not None: finish(engine)
            positive = any(c['done'] and c['result'].get('point') and (c['result'].get('audit') or {}).get('valid')
                           for c in children.values())
            for engine, c in children.items():
                if c['done']: continue
                if cancel_on_positive and positive: kill(engine, 'cancelled_after_audited_positive')
                elif time.time() > deadline: kill(engine, 'hard_deadline')
            if time.time() - last_guard > 20:
                last_guard = time.time()
                free = shutil.disk_usage(OUT).free / GB
                for engine, c in children.items():
                    if c['done']: continue
                    biggest = max([p.stat().st_size for p in (OUT / 'artifacts').glob(f'{key}_{engine}*') if p.is_file()] + [0]) / GB
                    if biggest > ex['proof_size_cap_gb']: kill(engine, 'disk_guard_proof_size')
                    elif free < ex['min_free_disk_gb']: kill(engine, 'disk_guard_free_space')
                if mem_available_gb() < ex['min_mem_available_gb']:
                    alive = [e for e, c in children.items() if not c['done']]
                    if alive:
                        def rss(e):
                            try: return int(Path(f'/proc/{children[e]["child"].pid}/statm').read_text().split()[1])
                            except (FileNotFoundError, ProcessLookupError): return 0
                        kill(max(alive, key=rss), 'memory_guard')
            time.sleep(2)
    except BaseException:
        for c in children.values():
            if not c.get('done'):
                try: os.killpg(c['child'].pid, signal.SIGKILL)
                except ProcessLookupError: pass
                c['record'].interrupted('parent interrupted')
        raise
    return {engine: c['result'] for engine, c in children.items()}


def ethos(second, ledger, plan, *, key, memory_gb):
    from census_rational_smt import check_proof
    remaining = hard_stop(plan) - time.time() - 120
    if remaining < 120: return {'qualified': False, 'status': 'not_started_no_time'}
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    resource.setrlimit(resource.RLIMIT_AS, (int(memory_gb * GB), hard))
    try:
        proof = check_proof(second, ledger, folder=OUT, key=key, limit_sec=min(plan['exact']['checker_sec'], remaining))
    finally:
        resource.setrlimit(resource.RLIMIT_AS, (soft, hard))
    proof['proof_bytes'] = (OUT / second['proof_file']).stat().st_size
    proof['checker_limit_sec'] = min(plan['exact']['checker_sec'], remaining)
    return proof


# ---------------------------------------------------------------- 4b exact closure
def exact_stage(plan, pool, ledger, encoding='boolean'):
    if encoding == 'arithmetic':
        return exact_arithmetic_stage(plan, pool, ledger)
    from census_boolean_cardinality import prepare
    from census_rational_smt import negative_qualified
    ex = plan['exact']
    b = load(REPO / plan['pools'][pool]['frozen'])
    seeds, seen, possible = archived_seeds(b, plan, pool)
    eps, C = plan['epsilon'], plan['ceiling']
    # Encoding reproduction check against the archived targeted C9 minimum query.
    archived_c9 = load(REPO / plan['pools'][pool]['archived_minimum_C9'])
    c9 = prepare(b['data'], b['counted'], eps, ceiling=9)
    smoke = {'archived_query_sha256': archived_c9['spec']['sha256'], 'reproduced_query_sha256': c9['sha256'],
             'encoding_reproduced': c9['sha256'] == archived_c9['spec']['sha256'],
             'archived_z3_status': archived_c9['first']['status']}
    if not smoke['encoding_reproduced']:
        save(OUT / f'exact_{pool}_smoke.json', smoke); raise SystemExit('SMOKE FAILED: Boolean encoding not reproduced')
    if archived_c9['first']['status'] == 'unsat' and not (OUT / f'exact_{pool}_smoke.json').exists():
        r = run_engines(c9, b['data'], ledger, plan, key=f'smoke_{pool}_minimum_C9', engines=['z3'],
                        solver_sec=ex['smoke_solver_sec'], hard_sec=ex['smoke_solver_sec'] + 120,
                        memory_gb=ex['worker_address_space_gb'][pool])['z3']
        smoke.update(z3_status=r['status'], z3_native_sec=r.get('native_sec'),
                     z3_smt_text_identical=r.get('smt_sha256') == archived_c9['first'].get('smt_sha256'),
                     status_reproduced=r['status'] == 'unsat')
        save(OUT / f'exact_{pool}_smoke.json', smoke)
        print(now_local(), 'smoke', pool, json.dumps(smoke), flush=True)
        if r['status'] != 'unsat': raise SystemExit('SMOKE FAILED: archived z3 status not reproduced')
    elif not (OUT / f'exact_{pool}_smoke.json').exists():
        save(OUT / f'exact_{pool}_smoke.json', smoke)
    initial = sorted(seen)
    queries, closed = [], False
    for index in range(ex['max_queries']):
        unseen = sorted(possible - seen)
        if not unseen: closed = True; break
        remaining = hard_stop(plan) - time.time()
        if remaining < 1800: break
        key = f'exact_{pool}_C{C}_residual_{index}'
        spec = prepare(b['data'], b['counted'], eps, ceiling=C, unseen=unseen)
        print(now_local(), key, 'unseen', len(unseen), 'query sha256', spec['sha256'], 'helpers',
              spec['cardinality_encoding']['helper_definitions'], flush=True)
        solver_sec = int(min(ex['solver_sec'], remaining - 600))
        results = run_engines(spec, b['data'], ledger, plan, key=key, engines=['z3', 'cvc5'], solver_sec=solver_sec,
                              hard_sec=solver_sec + ex['process_margin_sec'], memory_gb=ex['worker_address_space_gb'][pool])
        first, second = results['z3'], results['cvc5']
        proof = None
        if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
            print(now_local(), key, 'both UNSAT; Ethos on', (OUT / second['proof_file']).stat().st_size, 'bytes', flush=True)
            proof = ethos(second, ledger, plan, key=key, memory_gb=ex['checker_address_space_gb'][pool])
        positives = []
        for r in [first, second]:
            if r.get('point') and (r.get('audit') or {}).get('valid'):
                w = checked_point(b, r['point'], eps, C, unseen)
                w['engine'] = r['engine']; positives.append(w)
        qualified = bool(proof and negative_qualified(first, second, proof))
        report = {'key': key, 'pool': pool, 'spec_sha256': spec['sha256'], 'query': spec['query'],
                  'cardinality_encoding': {k: v for k, v in spec['cardinality_encoding'].items() if k != 'counted_activity_bits'},
                  'first': first, 'second': second, 'proof_check': proof, 'positives': positives,
                  'qualified_negative': qualified, 'completed_local': now_local()}
        save(OUT / 'queries' / (key + '.json.gz'), report)
        queries.append({'key': key, 'unseen_size': len(unseen), 'query_sha256': spec['sha256'],
                        'z3': first['status'], 'z3_native_sec': first.get('native_sec'), 'z3_kill': first.get('kill_reason'),
                        'cvc5': second['status'], 'cvc5_native_sec': second.get('native_sec'), 'cvc5_kill': second.get('kill_reason'),
                        'ethos': (proof or {}).get('status'), 'ethos_wall_sec': (proof or {}).get('wall_sec'),
                        'proof_bytes': (proof or {}).get('proof_bytes'), 'qualified_negative': qualified,
                        'positive_supports': [w['support'] for w in positives]})
        save(OUT / f'exact_{pool}_C{C}.progress.json', {'queries': queries, 'a_minus': sorted(seen)})
        if qualified: closed = True; break
        if not positives: break
        for w in positives: seen |= set(w['support']); seeds.append(w)
    out = {'pool': pool, 'absolute_ceiling': C, 'epsilon': eps, 'initial_a_minus': initial, 'a_minus': sorted(seen),
           'a_plus_size': len(seen) if closed else len(possible), 'union_closed': closed,
           'closure_label': 'exact (z3+cvc5 UNSAT, Ethos-checked)' if closed else 'open',
           'new_participants': sorted(seen - set(initial)), 'queries': queries, 'smoke': smoke,
           'witness_supports': [w['support'] for w in seeds], 'completed_local': now_local(), 'scope': plan['scope']}
    save(OUT / f'exact_{pool}_C{C}.json', out)
    save(OUT / f'exact_{pool}_C{C}_witnesses.json.gz', seeds)
    print(now_local(), 'exact', pool, 'inner', len(seen), 'closed', closed, flush=True)


def exact_arithmetic_stage(plan, pool, ledger):
    """Same residual question with the arithmetic sum-of-ite cardinality (census_mixed_exact)."""
    from census_mixed_exact import prepare
    from census_rational_smt import negative_qualified
    ex = plan['exact']
    b = load(REPO / plan['pools'][pool]['frozen'])
    seeds, seen, possible = archived_seeds(b, plan, pool)
    eps, C = plan['epsilon'], plan['ceiling']
    target = load(REPO / plan['pools'][pool]['archived_target'])
    archived = target['qualification']['spec']
    again = prepare(b['data'], b['counted'], eps, ceiling=C, unseen=archived['query']['unseen'])
    smoke = {'archived_query_sha256': archived['sha256'], 'reproduced_query_sha256': again['sha256'],
             'encoding_reproduced': again['sha256'] == archived['sha256'],
             'archived_statuses': [target['qualification']['first']['status'], target['qualification']['second']['status']]}
    save(OUT / f'exact_arith_{pool}_smoke.json', smoke)
    print(now_local(), 'smoke arithmetic', pool, json.dumps(smoke), flush=True)
    if not smoke['encoding_reproduced']: raise SystemExit('SMOKE FAILED: arithmetic encoding not reproduced')
    initial = sorted(seen)
    queries, closed = [], False
    for index in range(ex['max_queries']):
        unseen = sorted(possible - seen)
        if not unseen: closed = True; break
        remaining = hard_stop(plan) - time.time()
        if remaining < 1800: break
        key = f'exact_arith_{pool}_C{C}_residual_{index}'
        spec = prepare(b['data'], b['counted'], eps, ceiling=C, unseen=unseen)
        print(now_local(), key, 'unseen', len(unseen), 'query sha256', spec['sha256'], flush=True)
        solver_sec = int(min(ex['solver_sec'], remaining - 600))
        results = run_engines(spec, b['data'], ledger, plan, key=key, engines=['z3', 'cvc5'], solver_sec=solver_sec,
                              hard_sec=solver_sec + ex['process_margin_sec'], memory_gb=ex['worker_address_space_gb'][pool])
        first, second = results['z3'], results['cvc5']
        proof = None
        if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
            print(now_local(), key, 'both UNSAT; Ethos on', (OUT / second['proof_file']).stat().st_size, 'bytes', flush=True)
            proof = ethos(second, ledger, plan, key=key, memory_gb=ex['checker_address_space_gb'][pool])
        positives = []
        for r in [first, second]:
            if r.get('point') and (r.get('audit') or {}).get('valid'):
                w = checked_point(b, r['point'], eps, C, unseen)
                w['engine'] = r['engine']; positives.append(w)
        qualified = bool(proof and negative_qualified(first, second, proof))
        report = {'key': key, 'pool': pool, 'encoding': 'arithmetic sum-of-ite (census_mixed_exact)',
                  'spec_sha256': spec['sha256'], 'query': spec['query'], 'first': first, 'second': second,
                  'proof_check': proof, 'positives': positives, 'qualified_negative': qualified, 'completed_local': now_local()}
        save(OUT / 'queries' / (key + '.json.gz'), report)
        queries.append({'key': key, 'unseen_size': len(unseen), 'query_sha256': spec['sha256'],
                        'z3': first['status'], 'z3_native_sec': first.get('native_sec'), 'z3_kill': first.get('kill_reason'),
                        'cvc5': second['status'], 'cvc5_native_sec': second.get('native_sec'), 'cvc5_kill': second.get('kill_reason'),
                        'ethos': (proof or {}).get('status'), 'ethos_wall_sec': (proof or {}).get('wall_sec'),
                        'proof_bytes': (proof or {}).get('proof_bytes'), 'qualified_negative': qualified,
                        'positive_supports': [w['support'] for w in positives]})
        save(OUT / f'exact_arith_{pool}_C{C}.progress.json', {'queries': queries, 'a_minus': sorted(seen)})
        if qualified: closed = True; break
        if not positives: break
        for w in positives: seen |= set(w['support']); seeds.append(w)
    out = {'pool': pool, 'encoding': 'arithmetic', 'absolute_ceiling': C, 'epsilon': eps, 'initial_a_minus': initial,
           'a_minus': sorted(seen), 'a_plus_size': len(seen) if closed else len(possible), 'union_closed': closed,
           'closure_label': 'exact (z3+cvc5 UNSAT, Ethos-checked)' if closed else 'open',
           'new_participants': sorted(seen - set(initial)), 'queries': queries, 'smoke': smoke,
           'witness_supports': [w['support'] for w in seeds], 'completed_local': now_local(), 'scope': plan['scope']}
    save(OUT / f'exact_arith_{pool}_C{C}.json', out)
    print(now_local(), 'exact arithmetic', pool, 'inner', len(seen), 'closed', closed, flush=True)


def minimum_stage(plan, pool, ledger):
    """Exact C=k-1 refutation attempt (same spec as validation_targeted_20261005 <pool>_minimum_C9)."""
    from census_boolean_cardinality import prepare
    from census_rational_smt import negative_qualified
    ex = plan['exact']
    b = load(REPO / plan['pools'][pool]['frozen'])
    seeds, seen, possible = archived_seeds(b, plan, pool)
    eps, C = plan['epsilon'], plan['ceiling'] - 1
    archived = load(REPO / plan['pools'][pool]['archived_minimum_C9'])
    spec = prepare(b['data'], b['counted'], eps, ceiling=C)
    if spec['sha256'] != archived['spec']['sha256']: raise SystemExit('SMOKE FAILED: C9 encoding not reproduced')
    key = f'exact_{pool}_minimum_C{C}'
    remaining = hard_stop(plan) - time.time()
    solver_sec = int(min(ex['solver_sec'], remaining - 600))
    print(now_local(), key, 'query sha256', spec['sha256'], 'solver_sec', solver_sec, flush=True)
    results = run_engines(spec, b['data'], ledger, plan, key=key, engines=['z3', 'cvc5'], solver_sec=solver_sec,
                          hard_sec=solver_sec + ex['process_margin_sec'], memory_gb=ex['worker_address_space_gb'][pool])
    first, second = results['z3'], results['cvc5']
    proof = None
    if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
        print(now_local(), key, 'both UNSAT; Ethos on', (OUT / second['proof_file']).stat().st_size, 'bytes', flush=True)
        proof = ethos(second, ledger, plan, key=key, memory_gb=ex['checker_address_space_gb'][pool])
    positives = [checked_point(b, r['point'], eps, C) for r in [first, second]
                 if r.get('point') and (r.get('audit') or {}).get('valid')]
    qualified = bool(proof and negative_qualified(first, second, proof))
    upper = min(len(w['support']) for w in seeds + positives)
    out = {'key': key, 'pool': pool, 'ceiling': C, 'query_sha256': spec['sha256'],
           'z3': first['status'], 'z3_native_sec': first.get('native_sec'), 'z3_kill': first.get('kill_reason'),
           'cvc5': second['status'], 'cvc5_native_sec': second.get('native_sec'), 'cvc5_kill': second.get('kill_reason'),
           'ethos': (proof or {}).get('status'), 'ethos_wall_sec': (proof or {}).get('wall_sec'),
           'proof_bytes': (proof or {}).get('proof_bytes'), 'qualified_negative': qualified,
           'positive_supports': [w['support'] for w in positives],
           'k_star_lower': C + 1 if qualified else None, 'k_star_upper_exact_witness': upper,
           'k_star_exact': upper if qualified and upper == C + 1 else None, 'completed_local': now_local()}
    save(OUT / 'queries' / (key + '.json.gz'), {**out, 'first': first, 'second': second, 'proof_check': proof})
    save(OUT / f'{key}.json', out)
    print(now_local(), key, json.dumps(out), flush=True)


def exact_chunk_stage(plan, pool, ledger, chunks, index):
    from census_boolean_cardinality import prepare
    from census_rational_smt import negative_qualified
    ex = plan['exact']
    b = load(REPO / plan['pools'][pool]['frozen'])
    seeds, seen, possible = archived_seeds(b, plan, pool)
    eps, C = plan['epsilon'], plan['ceiling']
    unseen = sorted(possible - seen)
    size = -(-len(unseen) // chunks)
    part = unseen[index * size:(index + 1) * size]
    key = f'exact_{pool}_C{C}_residual_0_chunk{index}of{chunks}'
    spec = prepare(b['data'], b['counted'], eps, ceiling=C, unseen=part)
    remaining = hard_stop(plan) - time.time()
    solver_sec = int(min(ex['solver_sec'], remaining - 1800))
    print(now_local(), key, 'chunk size', len(part), 'of', len(unseen), 'query sha256', spec['sha256'], 'solver_sec', solver_sec, flush=True)
    results = run_engines(spec, b['data'], ledger, plan, key=key, engines=['z3', 'cvc5'], solver_sec=solver_sec,
                          hard_sec=solver_sec + ex['process_margin_sec'], memory_gb=ex['worker_address_space_gb'][pool])
    first, second = results['z3'], results['cvc5']
    proof = None
    if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
        print(now_local(), key, 'both UNSAT; Ethos on', (OUT / second['proof_file']).stat().st_size, 'bytes', flush=True)
        proof = ethos(second, ledger, plan, key=key, memory_gb=ex['checker_address_space_gb'][pool])
    positives = []
    for r in [first, second]:
        if r.get('point') and (r.get('audit') or {}).get('valid'):
            w = checked_point(b, r['point'], eps, C, part); w['engine'] = r['engine']; positives.append(w)
    qualified = bool(proof and negative_qualified(first, second, proof))
    out = {'key': key, 'pool': pool, 'chunk_index': index, 'chunks': chunks, 'chunk_size': len(part),
           'residual_unseen_size': len(unseen), 'chunk_reactions': part, 'query_sha256': spec['sha256'],
           'z3': first['status'], 'z3_native_sec': first.get('native_sec'), 'z3_kill': first.get('kill_reason'),
           'cvc5': second['status'], 'cvc5_native_sec': second.get('native_sec'), 'cvc5_kill': second.get('kill_reason'),
           'ethos': (proof or {}).get('status'), 'ethos_wall_sec': (proof or {}).get('wall_sec'),
           'proof_bytes': (proof or {}).get('proof_bytes'), 'qualified_negative': qualified,
           'positive_supports': [w['support'] for w in positives], 'completed_local': now_local()}
    save(OUT / 'queries' / (key + '.json.gz'), {**out, 'first': first, 'second': second, 'proof_check': proof, 'positives': positives})
    save(OUT / f'{key}.json', out)
    print(now_local(), key, json.dumps({k: v for k, v in out.items() if k != 'chunk_reactions'}), flush=True)


VARIANTS = {'nocheck': {'check-proofs': 'false', 'check-proofs-complete': 'false'},
            'noproof': {'produce-proofs': 'false', 'check-proofs': 'false', 'check-proofs-complete': 'false',
                        'proof-mode': None, 'proof-granularity': None, 'proof-allow-trust': None}}


def smt_variant_child(request_path):
    """Child process: the unchanged worker v4 smt() with a cvc5 option override."""
    req = load(request_path)
    import census_validation_worker as worker
    import cvc5
    overrides = req['cvc5_overrides']
    base = cvc5.Solver

    class VariantSolver(base):
        def setOption(self, name, value):
            if name in overrides:
                if overrides[name] is None: return None
                value = overrides[name]
            return super().setOption(name, value)
    cvc5.Solver = VariantSolver
    try:
        result = worker.smt(req)
    except Exception as exc:
        import traceback
        result = {'status': 'error', 'error': repr(exc), 'traceback': traceback.format_exc(), 'point': None,
                  'audit': None, 'proof_file': None, 'engine': req['engine']}
    result['cvc5_overrides'] = overrides
    result['variant'] = req['variant']
    worker.save(req['output'], result)


def cvc5_variant_stage(plan, pool, ledger, variant, query):
    from census_boolean_cardinality import prepare
    from census_rational_smt import negative_qualified
    ex = plan['exact']
    b = load(REPO / plan['pools'][pool]['frozen'])
    seeds, seen, possible = archived_seeds(b, plan, pool)
    eps, C = plan['epsilon'], plan['ceiling']
    if query == 'residual':
        base_key = f'exact_{pool}_C{C}_residual_0'
        spec = prepare(b['data'], b['counted'], eps, ceiling=C, unseen=sorted(possible - seen))
    else:
        base_key = f'exact_{pool}_minimum_C{C - 1}'
        spec = prepare(b['data'], b['counted'], eps, ceiling=C - 1)
    original = load(OUT / 'requests' / f'{base_key}_z3.json.gz')['spec']['sha256']
    if spec['sha256'] != original: raise RuntimeError('Variant query differs from the saved query')
    key = f'{base_key}_v{variant}'
    remaining = hard_stop(plan) - time.time()
    solver_sec = int(min(ex['solver_sec'], remaining - (2400 if variant == 'nocheck' else 300)))
    print(now_local(), key, 'query sha256', spec['sha256'], 'solver_sec', solver_sec, 'overrides', VARIANTS[variant], flush=True)
    r = run_engines(spec, b['data'], ledger, plan, key=key, engines=['cvc5'], solver_sec=solver_sec,
                    hard_sec=solver_sec + ex['process_margin_sec'], memory_gb=ex['worker_address_space_gb'][pool],
                    child_stage='smt-variant-child', extra_request={'cvc5_overrides': VARIANTS[variant], 'variant': variant})['cvc5']
    z3_path = OUT / 'raw' / f'{base_key}_z3_worker.json.gz'
    z3 = load(z3_path) if z3_path.exists() else None
    proof = None
    if variant == 'nocheck' and r['status'] == 'unsat' and r.get('proof_file') and z3 and z3['status'] == 'unsat':
        print(now_local(), key, 'z3 and cvc5 UNSAT; Ethos on', (OUT / r['proof_file']).stat().st_size, 'bytes', flush=True)
        proof = ethos(r, ledger, plan, key=key, memory_gb=ex['checker_address_space_gb'][pool])
    qualified = bool(variant == 'nocheck' and proof and z3 and negative_qualified(z3, r, proof))
    out = {'key': key, 'pool': pool, 'query': query, 'variant': variant, 'overrides': VARIANTS[variant],
           'query_sha256': spec['sha256'], 'paired_z3': z3 and z3['status'], 'paired_z3_native_sec': z3 and z3.get('native_sec'),
           'cvc5': r['status'], 'cvc5_native_sec': r.get('native_sec'), 'cvc5_kill': r.get('kill_reason'),
           'ethos': (proof or {}).get('status'), 'ethos_wall_sec': (proof or {}).get('wall_sec'),
           'proof_bytes': (proof or {}).get('proof_bytes'), 'qualified_negative': qualified,
           'label': 'qualified negative (z3 UNSAT + cvc5 UNSAT + Ethos)' if qualified else
                    ('diagnostic only (no proof produced)' if variant == 'noproof' else 'not qualified'),
           'completed_local': now_local()}
    save(OUT / 'queries' / (key + '.json.gz'), {**out, 'second': r, 'proof_check': proof})
    save(OUT / f'{key}.json', out)
    print(now_local(), key, json.dumps(out), flush=True)


def summarize_stage(plan):
    C = plan['ceiling']
    summary = {'generated_local': now_local(), 'ceiling': C, 'epsilon': plan['epsilon'], 'pools': {}}
    for pool in plan['pools']:
        entry = {}
        for label, name in [('exact_boolean', f'exact_{pool}_C{C}.json'), ('exact_arithmetic', f'exact_arith_{pool}_C{C}.json'),
                            ('numerical_gurobi', f'numerical_{pool}_C{C}.json'), ('scip_crosscheck', f'scip_{pool}_C{C}.json'),
                            ('exact_boolean_progress', f'exact_{pool}_C{C}.progress.json'),
                            ('exact_minimum_C9', f'exact_{pool}_minimum_C{C - 1}.json'),
                            ('numerical_minimum_C9', f'numerical_{pool}_minimum_C{C - 1}.json'),
                            ('exact_arithmetic_progress', f'exact_arith_{pool}_C{C}.progress.json')]:
            path = OUT / name
            if path.exists():
                d = load(path)
                entry[label] = {k: v for k, v in d.items() if k not in ('final_residual_unseen', 'witness_supports', 'scope')}
        exact_closed = any(entry.get(k, {}).get('union_closed') for k in ['exact_boolean', 'exact_arithmetic'])
        numerical_closed = bool(entry.get('numerical_gurobi', {}).get('closure'))
        scip = entry.get('scip_crosscheck', {})
        entry['statement'] = {
            'exact_union_closed': exact_closed,
            'numerical_union_closed': numerical_closed,
            'scip_presolve_off_status': scip.get('status'),
            'label': 'exact' if exact_closed else ('numerical (Gurobi Presolve=0' + (', SCIP agrees' if scip.get('excluded') else '') + ')'
                                                    if numerical_closed else 'open')}
        summary['pools'][pool] = entry
    save(OUT / 'summary.json', summary)
    print(json.dumps({p: e['statement'] for p, e in summary['pools'].items()}, indent=1))


# ---------------------------------------------------------------- 4a numerical expansion
def gurobi_child(request_path):
    """Runs in its own OS process: build, solve, harvest, audit, write. No ledger here (parent-owned)."""
    from dataclasses import replace
    import gurobipy as gp
    from census_linear_activity import LinearActivityBackend
    from census_reference import Case, STATUS
    from census_union import solve_logged  # noqa: F401  (import parity with the sanctioned path)
    from qualify_publication_numerics import RootPolicy
    req = load(request_path)
    b = load(REPO / req['frozen'])
    cof = load(REPO / req['cofactor_frozen'])
    problem = b[req['problem_key']]
    d = b['case']
    case = Case(d['case_id'], d['reactions'], tuple(d['counted']), tuple(d['requirement']), d['counting_mode'])
    n = req['numerical']
    policy = replace(RootPolicy(**cof['policy'], method=0), threads=n['threads'], presolve=n['presolve'],
                     numeric_focus=n['numeric_focus'], feasibility_tol=n['feasibility_tol'],
                     optimality_tol=n['optimality_tol'], integrality_tol=n['integrality_tol'],
                     mip_gap=n['mip_gap'], mip_gap_abs=0.0, output_flag=1)
    backend = LinearActivityBackend(problem, arm='fba')
    t0 = time.perf_counter()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.start()
        model, flux, active = backend.build(case, policy, env, k_star=0, slack=req['ceiling'])
        if req['unseen'] is not None:
            model.addConstr(gp.quicksum(active[j] for j in req['unseen']) >= 1, name='some_unseen_participant')
        model.setObjective(0.)
        policy.apply(model, req['time_limit'])
        model.Params.DualReductions = 0
        model.Params.LogToConsole = 0
        model.Params.LogFile = req['log_file']
        settings = policy.read_back(model)
        settings.update(LogFile=model.Params.LogFile, IntegralityFocus=model.Params.IntegralityFocus)
        if settings['Presolve'] != 0 or settings['Threads'] != n['threads'] or settings['NumericFocus'] != 3:
            raise RuntimeError('Gurobi settings not applied')
        n_indicators = len(model.getGenConstrs())
        model.optimize()
        status = STATUS.get(model.Status, f'gurobi_{model.Status}')
        try:
            bound = float(model.ObjBound)
        except (AttributeError, gp.GurobiError):
            bound = None
        witness = backend.harvest(case, policy, model, flux, active, k_star=0, slack=req['ceiling']) if model.SolCount else None
        result = {'status': status, 'runtime_sec': model.Runtime, 'node_count': model.NodeCount, 'sol_count': model.SolCount,
                  'best_bound': bound, 'settings': settings, 'gurobi_version': '.'.join(map(str, gp.gurobi.version())),
                  'remaining_general_constraints': n_indicators, 'n_vars': model.NumVars, 'n_constrs': model.NumConstrs,
                  'n_binary': model.NumBinVars, 'problem_key': req['problem_key'], 'problem_sha256': problem['sha256'],
                  'witness': witness, 'wall_sec': time.perf_counter() - t0,
                  'valid_membership': bool(witness and witness['audit']['valid'] and
                                           (req['unseen'] is None or set(req['unseen']) & set(witness['support'])))}
        model.dispose()
    save(req['output'], result)


def run_gurobi(plan, ledger, *, key, request, limit):
    out = OUT / 'raw' / f'{key}_gurobi.json.gz'
    if out.exists(): return load(out)
    for folder in ['raw', 'requests', 'logs']: (OUT / folder).mkdir(parents=True, exist_ok=True)
    request.update(output=str(out), time_limit=limit, log_file=str(OUT / 'logs' / f'{key}_gurobi.log'))
    inp = OUT / 'requests' / f'{key}_gurobi.json.gz'
    save(inp, request)
    t0 = time.time()
    hard = min(t0 + limit + plan['numerical']['process_margin_sec'], hard_stop(plan))
    with ledger.call(stage='gurobi_linear_activity', kind='milp',
                     detail={'key': key, 'ceiling': request['ceiling'],
                             'unseen_size': None if request['unseen'] is None else len(request['unseen']),
                             'time_limit': limit, 'threads': request['numerical']['threads'], 'presolve': 0,
                             'separate_os_process': True}) as record:
        with (OUT / 'logs' / f'{key}_gurobi_child.log').open('w') as log:
            child = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), '--stage', 'gurobi-child',
                                      '--request', str(inp)], cwd=REPO, stdout=log, stderr=subprocess.STDOUT,
                                     start_new_session=True)
            note_pid(child.pid, 'gurobi_child', key)
            killed = False
            while child.poll() is None:
                if time.time() > hard:
                    os.killpg(child.pid, signal.SIGKILL); child.wait(); killed = True; break
                time.sleep(5)
        result = load(out) if out.exists() else {'status': 'process_killed' if killed else 'child_error', 'witness': None,
                                                  'valid_membership': False}
        result.update(process_wall_sec=time.time() - t0, killed=killed, returncode=child.returncode)
        record.done(status=result['status'], runtime_sec=result.get('runtime_sec'), objective=None,
                    best_bound=result.get('best_bound'), native_settings=result.get('settings'), killed=killed)
    save(out, result)
    w = result.get('witness')
    print(now_local(), key, 'gurobi', result['status'], 'runtime', result.get('runtime_sec'), 'nodes', result.get('node_count'),
          'support', w and w['support'], 'audit', w and w['audit']['valid'], flush=True)
    return result


def numerical_stage(plan, pool, ledger):
    from census_boolean_cardinality import prepare
    n = plan['numerical']
    b = load(REPO / plan['pools'][pool]['frozen'])
    cof = load(REPO / plan['cofactor_frozen'])
    if cof['problem'] != b['original_data'] or cof['case'] != b['case']: raise RuntimeError('Cofactor native problem differs')
    seeds, seen, possible = archived_seeds(b, plan, pool)
    eps, C = plan['epsilon'], plan['ceiling']
    exact_seen, numerical_seen = set(seen), set(seen)
    initial = sorted(seen)
    base_request = {'frozen': plan['pools'][pool]['frozen'], 'cofactor_frozen': plan['cofactor_frozen'],
                    'problem_key': plan['pools'][pool]['gurobi_problem'], 'ceiling': C, 'numerical': n}
    # Smoke: a known-feasible membership query (GLCtex_copy1 at C10) must return an audited point.
    smoke_key = f'numerical_{pool}_smoke_C{C}_GLCtex_copy1'
    smoke = run_gurobi(plan, ledger, key=smoke_key, request={**base_request, 'unseen': ['GLCtex_copy1']},
                       limit=n['smoke_time_limit_sec'])
    smoke_ok = bool(smoke.get('valid_membership'))
    save(OUT / f'numerical_{pool}_smoke.json', {k: v for k, v in smoke.items() if k != 'witness'} |
         {'support': (smoke.get('witness') or {}).get('support'), 'passed': smoke_ok})
    if not smoke_ok: raise SystemExit('Numerical smoke failed: no audited point on a known-feasible query')
    queries, closure = [], None
    for index in range(n['max_queries']):
        unseen = sorted(possible - numerical_seen)
        if not unseen: closure = 'numerical_seen_equals_admissible'; break
        limit = min(n['time_limit_sec'], hard_stop(plan) - time.time() - 900)
        if limit < 300: break
        key = f'numerical_{pool}_C{C}_residual_{index}'
        result = run_gurobi(plan, ledger, key=key, request={**base_request, 'unseen': unseen}, limit=limit)
        entry = {'key': key, 'unseen_size': len(unseen), 'status': result['status'], 'runtime_sec': result.get('runtime_sec'),
                 'node_count': result.get('node_count'), 'best_bound': result.get('best_bound'),
                 'settings': result.get('settings')}
        w = result.get('witness')
        if result['status'] == 'infeasible':
            closure = 'gurobi_infeasible_presolve0'
            queries.append(entry); break
        if not w:
            queries.append(entry); break
        S = sorted(w['support'])
        new = sorted(set(S) & set(unseen))
        entry.update(support=S, new=new, numerical_audit_valid=w['audit']['valid'],
                     numerical_audit_failures=w['audit']['failures'][:10])
        if not new:
            entry['note'] = 'Gurobi point has no unseen participant in its audited support'
            queries.append(entry); break
        # Exact step: a rational point with support inside S that still uses an unseen reaction.
        spec = prepare(b['data'], b['counted'], eps, ceiling=len(S), unseen=new, fixed_support=S)
        r = run_engines(spec, b['data'], ledger, plan, key=key + '_exact', engines=['z3', 'cvc5'],
                        solver_sec=n['exact_solver_sec'], hard_sec=n['exact_solver_sec'] + 300,
                        memory_gb=plan['exact']['worker_address_space_gb'][pool])
        exact = None
        for engine in ['z3', 'cvc5']:
            rr = r[engine]
            if rr.get('point') and (rr.get('audit') or {}).get('valid'):
                exact = checked_point(b, rr['point'], eps, C, unseen); exact['engine'] = engine; break
        entry['exact'] = {'z3': r['z3']['status'], 'cvc5': r['cvc5']['status'], 'query_sha256': spec['sha256'],
                          'exact_support': exact and exact['support'],
                          'support_equals_gurobi_support': bool(exact and exact['support'] == S)}
        numerical_seen |= set(S)
        if exact:
            exact_seen |= set(exact['support']); seeds.append(exact)
        queries.append(entry)
        save(OUT / f'numerical_{pool}_C{C}.progress.json', {'queries': queries, 'exact_a_minus': sorted(exact_seen),
                                                            'numerical_a_minus': sorted(numerical_seen)})
    out = {'pool': pool, 'absolute_ceiling': C, 'epsilon': eps, 'initial_a_minus': initial,
           'exact_a_minus': sorted(exact_seen), 'numerical_a_minus': sorted(numerical_seen),
           'new_exact_participants': sorted(exact_seen - set(initial)),
           'numerically_suggested_not_exact': sorted(numerical_seen - exact_seen),
           'closure': closure, 'closure_label': 'numerical only (Gurobi Presolve=0 INFEASIBLE residual)' if closure else 'open',
           'final_residual_unseen': sorted(possible - numerical_seen), 'queries': queries,
           'witness_supports': [w['support'] for w in seeds], 'completed_local': now_local(), 'scope': plan['scope']}
    save(OUT / f'numerical_{pool}_C{C}.json', out)
    save(OUT / f'numerical_{pool}_C{C}_witnesses.json.gz', seeds)
    print(now_local(), 'numerical', pool, 'exact inner', len(exact_seen), 'numerical inner', len(numerical_seen),
          'closure', closure, flush=True)


def numerical_minimum_stage(plan, pool, ledger, threads=12):
    """Numerical C=k-1 check: is any support of size <= 9 feasible? (Gurobi, Presolve=0)."""
    n = dict(plan['numerical'], threads=threads)
    b = load(REPO / plan['pools'][pool]['frozen'])
    cof = load(REPO / plan['cofactor_frozen'])
    if cof['problem'] != b['original_data'] or cof['case'] != b['case']: raise RuntimeError('Cofactor native problem differs')
    C = plan['ceiling'] - 1
    request = {'frozen': plan['pools'][pool]['frozen'], 'cofactor_frozen': plan['cofactor_frozen'],
               'problem_key': plan['pools'][pool]['gurobi_problem'], 'ceiling': C, 'numerical': n, 'unseen': None}
    limit = min(n['time_limit_sec'], hard_stop(plan) - time.time() - 900)
    key = f'numerical_{pool}_minimum_C{C}'
    result = run_gurobi(plan, ledger, key=key, request=request, limit=limit)
    w = result.get('witness')
    out = {'key': key, 'pool': pool, 'ceiling': C, 'status': result['status'], 'runtime_sec': result.get('runtime_sec'),
           'node_count': result.get('node_count'), 'settings': result.get('settings'),
           'witness_support': w and w['support'], 'witness_audit_valid': w and w['audit']['valid'],
           'label': 'numerical only (Gurobi Presolve=0)', 'completed_local': now_local()}
    save(OUT / f'{key}.json', out)
    print(now_local(), key, json.dumps(out), flush=True)


# ---------------------------------------------------------------- SCIP cross-check
def scip_stage(plan, pool, ledger):
    from census_toolchain import folder  # docs/census/TOOLCHAIN.md
    sys.path.insert(0, str(folder(plan['scip']['deps'])))
    import pyscipopt
    from pyscipopt import SCIP_PARAMSETTING
    base_model = pyscipopt.Model

    class PresolveOffModel(base_model):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.setPresolve(SCIP_PARAMSETTING.OFF)
    pyscipopt.Model = PresolveOffModel
    from dataclasses import replace
    from census_reference import Case
    from census_scip_linear import solve_scip_linear
    from qualify_publication_numerics import RootPolicy
    numerical = load(OUT / f'numerical_{pool}_C{plan["ceiling"]}.json')
    if not numerical['closure']: raise SystemExit('No numerical closure to cross-check')
    b = load(REPO / plan['pools'][pool]['frozen'])
    cof = load(REPO / plan['cofactor_frozen'])
    d = b['case']
    case = Case(d['case_id'], d['reactions'], tuple(d['counted']), tuple(d['requirement']), d['counting_mode'])
    policy = RootPolicy(**cof['policy'], method=0)
    problem = b[plan['pools'][pool]['gurobi_problem']]
    limit = min(plan['scip']['time_limit_sec'], hard_stop(plan) - time.time() - 300)
    unseen = numerical['final_residual_unseen']
    result = solve_scip_linear(problem, case, policy, ledger, limit=limit, ceiling=plan['ceiling'], unseen=unseen)
    result['presolve_disabled'] = True
    result['unseen'] = None
    result['unseen_size'] = len(unseen)
    save(OUT / f'scip_{pool}_C{plan["ceiling"]}.json', {k: v for k, v in result.items() if k != 'witness'} |
         {'witness_support': (result.get('witness') or {}).get('support'),
          'witness_audit_valid': ((result.get('witness') or {}).get('audit') or {}).get('valid')})
    print(now_local(), 'scip', pool, result['status'], result['native_sec'], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', required=True, choices=['freeze', 'exact', 'numerical', 'scip', 'gurobi-child', 'summarize', 'minimum', 'numerical-minimum', 'exact-chunk',
                                 'cvc5-variant', 'smt-variant-child'])
    parser.add_argument('--pool', choices=['atp_full', 'atp_expanded'])
    parser.add_argument('--encoding', choices=['boolean', 'arithmetic'], default='boolean')
    parser.add_argument('--chunks', type=int)
    parser.add_argument('--variant', choices=['nocheck', 'noproof'])
    parser.add_argument('--query', choices=['residual', 'minimum'], default='residual')
    parser.add_argument('--chunk-index', type=int)
    parser.add_argument('--request')
    args = parser.parse_args()
    if args.stage == 'gurobi-child':
        gurobi_child(args.request); return
    if args.stage == 'smt-variant-child':
        smt_variant_child(args.request); return
    plan = load(CONFIG)
    freeze(plan)
    if args.stage == 'freeze': print('frozen'); return
    if args.stage == 'summarize': summarize_stage(plan); return
    stage = args.stage + ('_arith' if args.stage == 'exact' and args.encoding == 'arithmetic' else '')
    if args.stage == 'exact-chunk': stage = f'exact_chunk{args.chunk_index}of{args.chunks}'
    if args.stage == 'cvc5-variant': stage = f'cvc5_{args.variant}_{args.query}'
    note_pid(os.getpid(), 'driver_' + stage, args.pool)
    ledger = CensusLedger.open(OUT / f'native_calls_{stage}_{args.pool}.jsonl',
                               phase_id=f"{plan['phase_id_prefix']}_{stage}_{args.pool}",
                               call_cap=plan['call_cap'], wall_cap_sec=plan['wall_cap_sec'])
    try:
        if args.stage == 'exact': exact_stage(plan, args.pool, ledger, args.encoding)
        elif args.stage == 'exact-chunk': exact_chunk_stage(plan, args.pool, ledger, args.chunks, args.chunk_index)
        elif args.stage == 'cvc5-variant': cvc5_variant_stage(plan, args.pool, ledger, args.variant, args.query)
        else: {'numerical': numerical_stage, 'scip': scip_stage, 'minimum': minimum_stage,
               'numerical-minimum': numerical_minimum_stage}[args.stage](plan, args.pool, ledger)
    finally:
        ledger.close()


if __name__ == '__main__': main()
