#!/usr/bin/env python
"""GLCDpp-unavailable curated ATP family: settle the C14 minimum query and attempt the C16 union.

New phase results/census/glcd_minimum. It mirrors run_query/union of
run_exact_biology_reduced.py (same census_rational_smt_reduced encoding, same
exact audits, same qualification gate) but runs z3 and cvc5 concurrently as two
separate OS processes (census_validation_worker.py), with a parent-owned
ledger. Archived records are read-only inputs pinned in protocol.json.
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
from census_rational_smt_reduced import prepare
from census_rational_smt import audit_point, check_proof, negative_qualified, rat

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'results/census/glcd_minimum'
CONFIG = REPO / 'configs/census/glcd_minimum.json'
WORKER = REPO / 'scripts/census/census_validation_worker.py'
MODULES = ['run_glcd_minimum.py', 'census_rational_smt_reduced.py', 'census_rational_smt.py',
           'census_ledger.py', 'census_validation_worker.py', 'census_mixed_exact.py',
           'census_smt_audit_fast.py', 'census_lpx_union.py', 'run_exact_biology_reduced.py',
           'extend_exact_proof_checks.py']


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
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def now_local():
    return datetime.now().strftime('%Y-%m-%dT%H:%M:%S')


def note_pid(pid, role, key):
    with (OUT / 'pids.txt').open('a') as stream:
        stream.write(f'{pid}\t{os.getpgid(pid) if pid else ""}\t{role}\t{key}\t{now_local()}\n')


def hard_stop(plan):
    return datetime.fromisoformat(plan['hard_stop_local']).timestamp()


def freeze(plan):
    source = REPO / plan['source_phase']
    extension = REPO / plan['proof_extension_phase']
    family = REPO / plan['frozen_family']
    if sha(family) != plan['frozen_family_sha256']:
        raise RuntimeError('Frozen GLCDpp-unavailable family changed')
    archived_protocol = load(source / 'protocol.json')['source_sha256']
    if archived_protocol[plan['frozen_family']] != plan['frozen_family_sha256']:
        raise RuntimeError('Pinned family sha differs from the archived protocol')
    OUT.mkdir(parents=True, exist_ok=True)
    if not (OUT / 'proof_tools').exists():
        shutil.copytree(source / 'proof_tools', OUT / 'proof_tools')
    for p in (source / 'proof_tools').rglob('*'):
        if p.is_file() and sha(p) != sha(OUT / 'proof_tools' / p.relative_to(source / 'proof_tools')):
            raise RuntimeError('Copied proof tool differs: ' + str(p))
    inputs = [CONFIG, family, source / 'protocol.json', extension / 'protocol.json', extension / 'verification.json',
              source / 'glcd_unavailable_minimum.json', source / 'glcd_unavailable_C15.json',
              source / 'glcd_unavailable_C16.json', REPO / 'configs/census/exact_biology_reduced.json']
    inputs += sorted((source / 'raw').glob('glcd_unavailable_*.json.gz'))
    inputs += [REPO / path for path in plan['archived_qualified_refutations'].values()]
    inputs += [REPO / 'scripts/census' / name for name in MODULES]
    inputs += sorted(p for p in (OUT / 'proof_tools').rglob('*') if p.is_file())
    from census_toolchain import exact_deps  # docs/census/TOOLCHAIN.md
    sys.path.insert(0, str(exact_deps()))
    import z3, cvc5
    protocol = {'plan': plan, 'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in sorted(set(inputs))},
                'toolchain': {'z3': z3.get_version_string(), 'cvc5': cvc5.__version__,
                              'ethos_sha256': sha(OUT / 'proof_tools/ethos'), 'python': sys.version},
                'worker': str(WORKER.relative_to(REPO))}
    path = OUT / 'protocol.json'
    if path.exists():
        if load(path) != protocol: raise RuntimeError('Frozen glcd_minimum protocol changed')
    else:
        save(path, protocol)
    return protocol


def limit_memory(gb):
    def apply():
        limit = int(gb * 1024 ** 3)
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    return apply


def run_pair(spec, data, ledger, plan, *, key, solver_sec, hard_sec, cancel_on_positive=True):
    """Launch z3 and cvc5 workers concurrently; parent owns every ledger record."""
    children = {}
    for folder in ['raw', 'requests', 'logs', 'artifacts']:
        (OUT / folder).mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    deadline = min(t0 + hard_sec, hard_stop(plan))
    for engine in ['z3', 'cvc5']:
        output = OUT / 'raw' / f'{key}_{engine}_worker.json.gz'
        if output.exists():
            children[engine] = {'done': True, 'result': load(output), 'record': None}
            continue
        request = {'kind': 'smt', 'spec': spec, 'data': data, 'engine': engine, 'seed': 0,
                   'folder': str(OUT), 'key': key, 'limit_sec': solver_sec,
                   'marker': str(OUT / 'requests' / f'{key}_{engine}_started.json'),
                   'output': str(output), 'checkpoint': str(OUT / 'raw' / f'{key}_{engine}_points.jsonl')}
        inp = OUT / 'requests' / f'{key}_{engine}.json.gz'
        save(inp, request)
        (OUT / 'logs').mkdir(exist_ok=True)
        record = ledger.reserve(stage='rational_' + engine, kind='smt',
                                detail={'key': key, 'query_sha256': spec['sha256'], 'ceiling': spec['query']['ceiling'],
                                        'unseen_size': None if spec['query']['unseen'] is None else len(spec['query']['unseen']),
                                        'solver_limit_sec': solver_sec, 'hard_process_deadline_sec': hard_sec,
                                        'concurrent_pair': True})
        log = (OUT / 'logs' / f'{key}_{engine}.log').open('w')
        child = subprocess.Popen([sys.executable, str(WORKER), str(inp)], cwd=REPO, stdout=log,
                                 stderr=subprocess.STDOUT, start_new_session=True,
                                 preexec_fn=limit_memory(plan['worker_address_space_gb']))
        note_pid(child.pid, 'smt_' + engine, key)
        children[engine] = {'done': False, 'child': child, 'record': record, 'log': log, 'inp': inp,
                            'output': output, 'killed': False, 'kill_reason': None, 't0': time.time()}
    def finish(engine):
        c = children[engine]
        c['child'].wait(); c['log'].close()
        if c['output'].exists():
            result = load(c['output'])
        else:
            result = {'status': 'process_timeout' if c['killed'] else 'worker_error', 'engine': engine,
                      'point': None, 'audit': None, 'proof_file': None, 'query_sha256': spec['sha256']}
        result.update(process_wall_sec=time.time() - c['t0'], hard_process_deadline_sec=hard_sec,
                      killed=c['killed'], kill_reason=c['kill_reason'], returncode=c['child'].returncode,
                      native_api_started=(OUT / 'requests' / f'{key}_{engine}_started.json').exists(),
                      worker_input=str(c['inp'].relative_to(REPO)), worker_log=str((OUT / 'logs' / f'{key}_{engine}.log').relative_to(REPO)))
        save(c['output'], result)
        c['record'].done(status=result['status'], runtime_sec=result['process_wall_sec'],
                         native_sec=result.get('native_sec'), killed=c['killed'], kill_reason=c['kill_reason'])
        c.update(done=True, result=result)
    try:
        while not all(c['done'] for c in children.values()):
            for engine, c in children.items():
                if not c['done'] and c['child'].poll() is not None:
                    finish(engine)
            positive = any(c['done'] and c['result'].get('point') and (c['result'].get('audit') or {}).get('valid')
                           for c in children.values())
            for engine, c in children.items():
                if c['done']: continue
                reason = None
                if cancel_on_positive and positive: reason = 'cancelled_after_audited_positive'
                elif time.time() > deadline: reason = 'hard_deadline'
                if reason:
                    c['killed'], c['kill_reason'] = True, reason
                    try: os.killpg(c['child'].pid, signal.SIGKILL)
                    except ProcessLookupError: pass
                    finish(engine)
            time.sleep(1)
    except BaseException:
        for c in children.values():
            if not c['done']:
                try: os.killpg(c['child'].pid, signal.SIGKILL)
                except ProcessLookupError: pass
                c['record'].interrupted('parent interrupted')
        raise
    return children['z3']['result'], children['cvc5']['result']


def exact_positive(b, result, plan, *, ceiling, unseen=None, fixed_support=None):
    J, eps = b['counted'], plan['epsilon']
    audits = {}
    for label in ['data', 'untightened_data', 'original_data']:
        audits[label] = audit_point(b[label], result['point'], J, eps, ceiling=ceiling, unseen=unseen,
                                    fixed_support=fixed_support)
    if not all(a['valid'] for a in audits.values()):
        raise RuntimeError('Exact point fails the curated or native rows: ' +
                           json.dumps({k: a['failures'][:5] for k, a in audits.items()}))
    return {'point': result['point'], 'support': audits['data']['support'], 'engine': result['engine'],
            'audit': audits['data'], 'untightened_audit': audits['untightened_data'],
            'full_native_audit': audits['original_data'], 'query_sha256': result['query_sha256']}


def exclusions(plan):
    """Reactions/ceilings excluded by archived qualified refutations (same family and floor)."""
    rules = []
    for key, path in plan['archived_qualified_refutations'].items():
        record = load(REPO / path)
        if not record.get('qualified_negative'):
            raise RuntimeError('Archived refutation not qualified: ' + key)
        raw = load(REPO / plan['source_phase'] / 'raw' / (key + '.json.gz'))
        q = raw['spec']['query']
        if q['epsilon'] != str(rat(plan['epsilon'])):
            raise RuntimeError('Archived refutation used another floor')
        rules.append({'key': key, 'ceiling': q['ceiling'], 'unseen': q['unseen'], 'query_sha256': raw['spec']['sha256']})
    return rules


def incident_check(plan, positive, rules, label):
    support = set(positive['support'])
    for rule in rules:
        if len(support) <= rule['ceiling'] and (rule['unseen'] is None or support & set(rule['unseen'])):
            text = ['# INCIDENT — glcd_minimum_20261008', '',
                    f'Detected {now_local()} while processing `{label}`.', '',
                    f'An exact, fully audited point of support size {len(support)} violates the archived qualified refutation '
                    f'`{rule["key"]}` (ceiling {rule["ceiling"]}, query sha256 {rule["query_sha256"]}).', '',
                    'Support: ' + ', '.join(sorted(support)), '',
                    'Offending reactions: ' + (', '.join(sorted(support & set(rule['unseen']))) if rule['unseen'] else 'any (pure ceiling refutation)'),
                    '', 'The phase stopped here. No further queries were run.']
            (OUT / 'INCIDENT.md').write_text('\n'.join(text) + '\n')
            raise SystemExit('INCIDENT: ' + rule['key'])


def query(b, plan, ledger, rules, *, key, ceiling, unseen=None):
    dest = OUT / 'queries' / (key + '.json.gz')
    if dest.exists(): return load(dest)
    spec = prepare(b['data'], b['counted'], plan['epsilon'], ceiling=ceiling, unseen=unseen)
    print(now_local(), key, 'query sha256', spec['sha256'], flush=True)
    first, second = run_pair(spec, b['data'], ledger, plan, key=key, solver_sec=plan['solver_sec'],
                             hard_sec=plan['solver_sec'] + plan['process_margin_sec'])
    proof = None
    if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
        remaining = hard_stop(plan) - time.time() - 60
        if remaining > 30:
            print(now_local(), key, 'both UNSAT; Ethos check, proof bytes', (OUT / second['proof_file']).stat().st_size, flush=True)
            proof = check_proof(second, ledger, folder=OUT, key=key, limit_sec=min(plan['checker_sec'], remaining))
            proof['proof_bytes'] = (OUT / second['proof_file']).stat().st_size
    positives = []
    for result in [first, second]:
        if result.get('point') and (result.get('audit') or {}).get('valid'):
            positive = exact_positive(b, result, plan, ceiling=ceiling, unseen=unseen)
            incident_check(plan, positive, rules, key)
            positives.append(positive)
    qualified = bool(proof and negative_qualified(first, second, proof))
    report = {'key': key, 'context': b['context'], 'spec_sha256': spec['sha256'], 'query': spec['query'],
              'equivalent_constant_folding': spec.get('equivalent_constant_folding'),
              'first': first, 'second': second, 'proof_check': proof, 'positives': positives,
              'qualified_negative': qualified, 'completed_local': now_local()}
    save(dest, report)
    print(now_local(), key, f"z3={first['status']} ({first.get('native_sec')}) cvc5={second['status']} ({second.get('native_sec')})",
          'ethos=' + (proof['status'] + f" ({proof['wall_sec']:.1f}s)" if proof else '-'),
          'positives', [len(p['support']) for p in positives], 'qualified_negative', qualified, flush=True)
    return report


def compact(report):
    p = report.get('proof_check') or {}
    return {'key': report['key'], 'query_sha256': report['spec_sha256'], 'ceiling': report['query']['ceiling'],
            'unseen_size': None if report['query']['unseen'] is None else len(report['query']['unseen']),
            'z3_status': report['first']['status'], 'z3_native_sec': report['first'].get('native_sec'),
            'cvc5_status': report['second']['status'], 'cvc5_native_sec': report['second'].get('native_sec'),
            'ethos_status': p.get('status'), 'ethos_wall_sec': p.get('wall_sec'), 'proof_bytes': p.get('proof_bytes'),
            'qualified_negative': report['qualified_negative'],
            'positive_supports': [p['support'] for p in report['positives']],
            'raw_file': str((OUT / 'queries' / (report['key'] + '.json.gz')).relative_to(REPO))}


def smoke(b, plan, ledger, rules):
    s = plan['smoke']
    archived = load(REPO / plan['source_phase'] / 'raw' / (s['archived_key'] + '.json.gz'))
    spec = prepare(b['data'], b['counted'], plan['epsilon'], ceiling=s['ceiling'])
    checks = {'query_sha256_reproduced': spec['sha256'] == s['expected_query_sha256'] == archived['spec']['sha256']}
    if not checks['query_sha256_reproduced']:
        save(OUT / 'smoke.json', {'passed': False, 'checks': checks, 'spec_sha256': spec['sha256']})
        raise SystemExit('SMOKE FAILED: encoding does not reproduce the archived query')
    key = 'smoke_' + s['archived_key']
    dest = OUT / 'queries' / (key + '.json.gz')
    if dest.exists():
        report = load(dest)
    else:
        first, second = run_pair(spec, b['data'], ledger, plan, key=key, solver_sec=plan['solver_sec'],
                                 hard_sec=plan['solver_sec'] + plan['process_margin_sec'])
        report = {'key': key, 'context': b['context'], 'spec_sha256': spec['sha256'], 'query': spec['query'],
                  'first': first, 'second': second, 'proof_check': None, 'positives': [],
                  'qualified_negative': False, 'completed_local': now_local(),
                  'note': 'Smoke reproduction of an archived query; Ethos is optional and run last.'}
        save(dest, report)
    checks.update({
        'z3_status_reproduced': report['first']['status'] == archived['first']['status'] == s['expected_status'],
        'cvc5_status_reproduced': report['second']['status'] == archived['second']['status'] == s['expected_status'],
        'z3_smt_text_identical': report['first'].get('smt_sha256') == archived['first']['smt_sha256'],
        'cvc5_smt_text_identical': report['second'].get('smt_sha256') == archived['second']['smt_sha256'],
        'z3_translation_audit': (report['first'].get('translation_audit') or {}).get('valid'),
        'cvc5_translation_audit': (report['second'].get('translation_audit') or {}).get('valid')})
    passed = all(checks[k] for k in ['query_sha256_reproduced', 'z3_status_reproduced', 'cvc5_status_reproduced'])
    out = {'passed': passed, 'checks': checks, 'archived_key': s['archived_key'], 'spec_sha256': spec['sha256'],
           'z3_native_sec': report['first'].get('native_sec'), 'cvc5_native_sec': report['second'].get('native_sec'),
           'archived_z3_native_sec': archived['first']['native_sec'], 'archived_cvc5_native_sec': archived['second']['native_sec']}
    save(OUT / 'smoke.json', out)
    print(now_local(), 'smoke', json.dumps(out), flush=True)
    if not passed: raise SystemExit('SMOKE FAILED: archived status not reproduced')
    return out


def smoke_proof(plan, ledger):
    key = 'smoke_' + plan['smoke']['archived_key']
    report = load(OUT / 'queries' / (key + '.json.gz'))
    if report.get('proof_check') or report['second']['status'] != 'unsat': return
    remaining = hard_stop(plan) - time.time() - 60
    if remaining < 400: return
    proof = check_proof(report['second'], ledger, folder=OUT, key=key, limit_sec=min(plan['checker_sec'], remaining))
    proof['proof_bytes'] = (OUT / report['second']['proof_file']).stat().st_size
    report['proof_check'] = proof
    report['qualified_negative'] = negative_qualified(report['first'], report['second'], proof)
    save(OUT / 'queries' / (key + '.json.gz'), report)
    print(now_local(), 'smoke Ethos', proof['status'], proof['wall_sec'], flush=True)


def minimum(b, plan, ledger, rules):
    ceiling = plan['minimum_ceiling']
    report = query(b, plan, ledger, rules, key=f'glcd_unavailable_min_C{ceiling}', ceiling=ceiling)
    archived = load(REPO / plan['source_phase'] / 'glcd_unavailable_minimum.json')
    # Archived qualified pure-ceiling refutations (C7, C11, C13) set the lower bound.
    lower = max(rule['ceiling'] + 1 for rule in rules if rule['unseen'] is None)
    upper = archived['upper']
    if report['qualified_negative']: lower = ceiling + 1
    if report['positives']: upper = min(upper, min(len(p['support']) for p in report['positives']))
    out = {'context': 'glcd_unavailable', 'query': compact(report), 'lower': lower, 'upper': upper,
           'closed': lower == upper,
           'basis': {'archived_upper': {'support_size': archived['upper'],
                                        'raw_file': 'results/census/exact_biology_reduced/raw/glcd_unavailable_fixed_seed.json.gz'},
                     'archived_lower_C13': 'results/census/exact_proof_extension/glcd_unavailable_min_C13_2.json'},
           'scope': 'Curated 163-candidate GLCDpp-unavailable family; exact rational positives, externally checked negatives'}
    save(OUT / 'glcd_unavailable_minimum.json', out)
    print(now_local(), 'minimum bracket', lower, upper, flush=True)
    return out


def union(b, plan, ledger, rules, minimum_report):
    ceiling = plan['union_ceiling']
    context = b['context']
    done = OUT / f'{context}_C{ceiling}.json'
    if done.exists(): return load(done)
    archived = load(REPO / plan['source_phase'] / f'{context}_C{ceiling}.json')
    counted = set(b['counted'])
    variables = {v['name']: v for v in b['data']['variables']}
    eps = rat(plan['epsilon'])
    possible = {j for j in counted if (variables[j]['ub'] is None or rat(variables[j]['ub']) >= eps) or
                (variables[j]['lb'] is None or rat(variables[j]['lb']) <= -eps)}
    if possible != set(archived['a_plus']):
        raise RuntimeError('Literal-bound admissible set does not reproduce the archived outer set')
    seeds = []
    for w in archived['witnesses']:
        if len(w['support']) <= ceiling:
            positive = exact_positive(b, {'point': w['point'], 'engine': 'archived:' + w.get('engine', ''),
                                          'query_sha256': w.get('query_sha256')}, plan, ceiling=ceiling)
            if positive['support'] != sorted(w['support']): raise RuntimeError('Archived witness support changed')
            incident_check(plan, positive, rules, 'archived C16 witness')
            seeds.append(positive)
    minimum_raw = load(OUT / 'queries' / f'glcd_unavailable_min_C{plan["minimum_ceiling"]}.json.gz')
    seeds += [p for p in minimum_raw['positives'] if len(p['support']) <= ceiling]
    seen = set().union(*(set(p['support']) for p in seeds))
    if not set(archived['a_minus']) <= seen: raise RuntimeError('Archived C16 inner set not reproduced')
    initial_seen = sorted(seen)
    queries, closed = [], seen == possible
    for index in range(plan['max_union_queries']):
        if closed: break
        if hard_stop(plan) - time.time() < 900: break
        report = query(b, plan, ledger, rules, key=f'{context}_C{ceiling}_unseen_{index}', ceiling=ceiling,
                       unseen=sorted(possible - seen))
        queries.append(compact(report))
        if report['qualified_negative']:
            closed = True; break
        if not report['positives']: break
        for point in report['positives']:
            seen |= set(point['support']); seeds.append(point)
        closed = seen == possible
        save(done.with_suffix('.progress.json'), {'initial_seen': initial_seen, 'a_minus': sorted(seen), 'queries': queries})
    out = {'context': context, 'absolute_ceiling': ceiling, 'a_minus': sorted(seen),
           'a_plus': sorted(seen if closed else possible), 'union_closed': closed,
           'initial_seen': initial_seen, 'new_participants': sorted(seen - set(archived['a_minus'])),
           'queries': queries, 'witness_supports': [p['support'] for p in seeds],
           'analytical_exclusions': sorted(counted - possible), 'candidate_size': len(b['pool']),
           'scope': plan['scope']}
    save(done, out)
    save(OUT / f'{context}_C{ceiling}_witnesses.json.gz', seeds)
    print(now_local(), f'C{ceiling} union inner/outer', len(out['a_minus']), len(out['a_plus']), 'closed', closed, flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', required=True, choices=['freeze', 'smoke', 'minimum', 'union', 'all'])
    args = parser.parse_args()
    plan = load(CONFIG)
    freeze(plan)
    if args.stage == 'freeze': print('frozen'); return
    note_pid(os.getpid(), 'driver', args.stage)
    b = load(REPO / plan['frozen_family'])
    rules = exclusions(plan)
    ledger = CensusLedger.open(OUT / 'native_calls.jsonl', phase_id=plan['phase_id'],
                              call_cap=plan['call_cap'], wall_cap_sec=plan['wall_cap_sec'])
    try:
        stages = ['smoke', 'minimum', 'union'] if args.stage == 'all' else [args.stage]
        minimum_report = None
        for stage in stages:
            if stage == 'smoke': smoke(b, plan, ledger, rules)
            elif stage == 'minimum': minimum_report = minimum(b, plan, ledger, rules)
            else:
                if minimum_report is None: minimum_report = load(OUT / 'glcd_unavailable_minimum.json')
                union(b, plan, ledger, rules, minimum_report)
        if args.stage == 'all':
            smoke_proof(plan, ledger)
        save(OUT / 'summary.json', {
            'smoke': load(OUT / 'smoke.json') if (OUT / 'smoke.json').exists() else None,
            'minimum': load(OUT / 'glcd_unavailable_minimum.json') if (OUT / 'glcd_unavailable_minimum.json').exists() else None,
            'union_C16': {k: v for k, v in load(OUT / 'glcd_unavailable_C16.json').items() if k != 'analytical_exclusions'}
                         if (OUT / 'glcd_unavailable_C16.json').exists() else None,
            'ledger_calls': ledger.used, 'completed_local': now_local()})
    finally:
        ledger.close()


if __name__ == '__main__': main()
