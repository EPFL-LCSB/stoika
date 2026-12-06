"""Shared machinery for the 2026-10-08 ceiling-series and membership-baseline phases.

Nothing here is a new exact method. ``query`` and ``union`` are copies of
``run_maintenance_application.query`` / ``run_maintenance_application.union`` with the output
folder and the solver/checker limits passed explicitly (the originals hard-code
the frozen ``maintenance_application`` folder). The exact gate is unchanged:
an exclusion is qualified only by matching Z3/cvc5 UNSAT plus a complete
external Ethos check of the cvc5 CPC refutation (``negative_qualified``).

Added bookkeeping only:
* every child process (bounded worker, Ethos check) is recorded in
  ``<phase>/pids.txt`` and killed by its own Popen handle on SIGTERM;
* each query's wall time and the CPU time of its child processes
  (``RUSAGE_CHILDREN`` delta, sequential within one OS process) are written to
  ``<phase>/costs/<key>.json``;
* a solver-free soundness scan that compares exact-audited points against
  qualified refutations of the same family and floor.
"""
from __future__ import annotations

import datetime as dt
from fractions import Fraction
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

sys.path.insert(0, str(Path(__file__).resolve().parent))

from census_boolean_cardinality import prepare  # noqa: E402
from census_ledger import BudgetExhausted, CensusLedger  # noqa: E402
from census_maintenance_application import checked_point, possible  # noqa: E402
from census_process_queries import load, save, solve  # noqa: E402
from census_rational_smt import check_proof, negative_qualified  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
SOURCE = REPO / 'results/census/maintenance_application'
QUALIFICATION = REPO / 'results/census/boolean_validation_qualification'
REUSED_MODULES = ['census_maintenance_application.py', 'run_maintenance_application.py',
                  'census_boolean_cardinality.py', 'census_mixed_exact.py',
                  'census_process_queries.py', 'census_validation_worker.py',
                  'census_smt_audit_fast.py', 'census_lpx_union.py',
                  'census_rational_smt.py', 'census_rational_smt_reduced.py',
                  'census_zero_elimination.py', 'census_ledger.py',
                  'census_publication_models.py', 'census_union_thermo.py',
                  'census_reference.py']
OWN_SCRIPTS = ['census_series.py', 'run_ceiling_series.py',
               'run_membership_baseline.py', 'census_series_monitor.py']

# ---------------------------------------------------------------- bookkeeping

_PHASE: Path | None = None
_LABEL = ''
_LIVE: set = set()
_ORIGINAL_POPEN = subprocess.Popen


def utc() -> str:
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record_pid(phase: Path, pid: int, role: str, label: str) -> None:
    with (phase / 'pids.txt').open('a') as stream:
        stream.write(f'{pid}\t{role}\t{label}\t{utc()}\n')
        stream.flush()
        os.fsync(stream.fileno())


class _TrackedPopen(_ORIGINAL_POPEN):
    """Popen that records its PID and stays killable by its own handle."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        _LIVE.add(self)
        if _PHASE is not None:
            command = args[0] if args else kwargs.get('args')
            role = 'ethos' if 'ethos' in str(command) else 'bounded_worker'
            record_pid(_PHASE, self.pid, 'child:' + role, _LABEL)


def _stop_children(signum, frame):
    for child in list(_LIVE):
        try:
            if child.poll() is None:
                try:
                    if os.getpgid(child.pid) == child.pid:
                        os.killpg(child.pid, signal.SIGKILL)
                    else:
                        child.kill()
                except ProcessLookupError:
                    pass
        except Exception:  # noqa: BLE001 - best effort during shutdown
            pass
    raise SystemExit(128 + signum)


def install(phase: Path, label: str) -> None:
    """Track children of this OS process and stop them on SIGTERM/SIGINT."""
    global _PHASE, _LABEL
    _PHASE, _LABEL = phase, label
    phase.mkdir(parents=True, exist_ok=True)
    subprocess.Popen = _TrackedPopen
    signal.signal(signal.SIGTERM, _stop_children)
    signal.signal(signal.SIGINT, _stop_children)
    record_pid(phase, os.getpid(), 'driver', label)


def deadline_seconds(plan: dict) -> float:
    """Seconds from now until the configured reservation deadline."""
    deadline = dt.datetime.fromisoformat(plan['reservation_deadline_local'])
    return max(0.0, deadline.timestamp() - time.time())


def open_ledger(phase: Path, plan: dict, label: str) -> CensusLedger:
    return CensusLedger.open(phase / 'ledgers' / (label + '.jsonl'),
                             phase_id=plan['phase_id_prefix'] + '_' + label,
                             call_cap=plan['call_cap_per_process'],
                             wall_cap_sec=deadline_seconds(plan))


def disk_free_gb(path: Path) -> float:
    usage = shutil.disk_usage(path)
    return usage.free / 1e9


# ---------------------------------------------------------------- freezing

def freeze(phase: Path, config: Path, plan: dict, *, amend: bool = False) -> dict:
    if not load(QUALIFICATION / 'verification.json')['qualification_passed']:
        raise RuntimeError('Exact Boolean backend has not qualified')
    phase.mkdir(parents=True, exist_ok=True)
    tools = phase / 'proof_tools'
    if not tools.exists():
        shutil.copytree(QUALIFICATION / 'proof_tools', tools)
    for p in (QUALIFICATION / 'proof_tools').rglob('*'):
        if p.is_file() and sha(p) != sha(tools / p.relative_to(QUALIFICATION / 'proof_tools')):
            raise RuntimeError('Proof tool copy differs: ' + str(p))
    inputs = {config, QUALIFICATION / 'protocol.json', QUALIFICATION / 'verification.json',
              SOURCE / 'protocol.json', SOURCE / 'summary.json'}
    inputs |= {REPO / p for p in plan['pinned_inputs']}
    inputs |= {REPO / 'scripts/census' / p for p in REUSED_MODULES + OWN_SCRIPTS
               if (REPO / 'scripts/census' / p).exists()}
    inputs |= {p for p in tools.rglob('*') if p.is_file()}
    from census_toolchain import exact_deps  # docs/census/TOOLCHAIN.md
    deps = exact_deps()
    toolchain = {'exact_deps_path': str(deps),
                 'distributions': sorted(p.name for p in deps.glob('*.dist-info')),
                 'python': sys.version}
    protocol = {'plan': plan, 'toolchain': toolchain,
                'source_sha256': {str(p.relative_to(REPO)): sha(p) for p in sorted(inputs)}}
    path = phase / 'protocol.json'
    if path.exists():
        old = load(path)
        if old != protocol:
            if not amend:
                raise RuntimeError('Frozen protocol changed; rerun freeze with --amend to record it')
            changed = sorted(k for k in set(old['source_sha256']) | set(protocol['source_sha256'])
                             if old['source_sha256'].get(k) != protocol['source_sha256'].get(k))
            save(phase / 'protocol_amendments' / (utc().replace(':', '') + '.json'),
                 {'utc': utc(), 'changed_inputs': changed, 'plan_changed': old['plan'] != plan,
                  'protocol': protocol})
    else:
        save(path, protocol)
    return protocol


# ---------------------------------------------------------------- queries

def query(bundle, plan, ledger, *, folder, key, solver_sec, checker_sec, ceiling=None,
          unseen=None, fixed_support=None):
    """``run_maintenance_application.query`` with an explicit folder and limits."""
    folder = Path(folder)
    dest = folder / 'queries' / (key + '.json.gz')
    if dest.exists():
        return load(dest)
    data = bundle['data']
    counted = bundle['counted']
    spec = prepare(data, counted, plan['epsilon'], ceiling=ceiling,
                   unseen=unseen, fixed_support=fixed_support)
    first = solve(spec, data, ledger, engine='z3', limit_sec=solver_sec, key=key, folder=folder)
    second = check = None
    if first['status'] != 'sat' or not first['audit']['valid']:
        second = solve(spec, data, ledger, engine='cvc5', limit_sec=solver_sec, key=key, folder=folder)
        if first['status'] == second['status'] == 'unsat' and second.get('proof_file'):
            check = check_proof(second, ledger, folder=folder, key=key, limit_sec=checker_sec)
    qualified = bool(second and check and negative_qualified(first, second, check))
    positives = []
    for result in [first] + ([second] if second else []):
        if result.get('point') and result['audit']['valid']:
            positive = checked_point(bundle, result['point'], plan['epsilon'], ceiling,
                                     unseen=unseen, fixed_support=fixed_support)
            positives.append(positive)
    report = {'key': key, 'context': bundle['context'], 'data_sha256': data.get('sha256'),
              'spec': spec, 'first': first, 'second': second, 'proof_check': check,
              'qualified_negative': qualified, 'positives': positives,
              'solver_sec': solver_sec, 'checker_sec': checker_sec,
              'epsilon': plan['epsilon'], 'ceiling': ceiling, 'unseen': unseen,
              'family_file': plan['family_file'],
              'negative_scope': 'declared queried family'}
    save(dest, report)
    print(utc(), key, first['status'], second['status'] if second else '-',
          'exact_points', len(positives), 'qualified_negative', qualified, flush=True)
    return report


def costed_query(bundle, plan, ledger, *, folder, key, **kwargs):
    """Run ``query`` and record its wall and child-process CPU seconds."""
    folder = Path(folder)
    cost_path = folder / 'costs' / (key + '.json')
    if (folder / 'queries' / (key + '.json.gz')).exists():
        return query(bundle, plan, ledger, folder=folder, key=key, **kwargs)
    children0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    self0 = resource.getrusage(resource.RUSAGE_SELF)
    t0, started = time.perf_counter(), utc()
    try:
        report = query(bundle, plan, ledger, folder=folder, key=key, **kwargs)
    finally:
        children1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        self1 = resource.getrusage(resource.RUSAGE_SELF)
        save(cost_path, {
            'key': key, 'started_utc': started, 'ended_utc': utc(),
            'wall_sec': time.perf_counter() - t0,
            'child_cpu_sec': (children1.ru_utime + children1.ru_stime) - (children0.ru_utime + children0.ru_stime),
            'driver_cpu_sec': (self1.ru_utime + self1.ru_stime) - (self0.ru_utime + self0.ru_stime),
            'completed': (folder / 'queries' / (key + '.json.gz')).exists()})
    return report


def outcome(report) -> str:
    if report['positives']:
        return 'witnessed'
    if report['qualified_negative']:
        return 'qualified_refutation'
    return 'unresolved'


def statuses(report) -> dict:
    return {'z3': report['first']['status'],
            'cvc5': report['second']['status'] if report['second'] else None,
            'ethos': report['proof_check'].get('status') if report['proof_check'] else None}


def union(bundle, plan, ledger, *, folder, ceiling, seeds):
    """``run_maintenance_application.union`` with an explicit folder, limits and stop reasons."""
    folder = Path(folder)
    key = bundle['context'] + '_C' + str(ceiling)
    dest = folder / 'unions' / (key + '.json.gz')
    if dest.exists():
        return load(dest)
    started, t0 = utc(), time.perf_counter()
    witnesses, known = [], set()
    for point in seeds:
        try:
            w = checked_point(bundle, point, plan['epsilon'], ceiling)
        except ValueError:
            continue
        if not set(w['support']) <= known:
            witnesses.append(w); known.update(w['support'])
    seeded = sorted(known)
    queries, decisive, stop_reason, error = [], None, None, None
    trace = []
    try:
        for iteration in range(plan['max_union_queries']):
            unseen = sorted(possible(bundle) - known)
            if not unseen:
                stop_reason = 'every possible candidate witnessed'
                break
            r = costed_query(bundle, plan, ledger, folder=folder, key=key + '_unseen_' + str(iteration),
                             ceiling=ceiling, unseen=unseen,
                             solver_sec=plan['solver_sec'], checker_sec=plan['checker_sec'])
            queries.append(r['key'])
            added = set()
            for w in r['positives']:
                if not set(w['support']) - known:
                    raise RuntimeError('Residual positive does not extend the union')
                witnesses.append(w); added |= set(w['support']) - known; known.update(w['support'])
            trace.append({'key': r['key'], 'outcome': outcome(r), 'statuses': statuses(r),
                          'residual_size': len(unseen), 'added': sorted(added),
                          'known_after': len(known)})
            save(folder / 'progress' / (key + '.json'),
                 {'key': key, 'utc': utc(), 'seeded_a_minus': seeded, 'a_minus': sorted(known),
                  'trace': trace})
            if r['qualified_negative']:
                decisive = r['key']; stop_reason = 'qualified residual refutation'
                break
            if not r['positives']:
                stop_reason = 'residual query unresolved'
                break
        else:
            stop_reason = 'max_union_queries reached'
    except BudgetExhausted as exc:
        stop_reason = 'budget exhausted: ' + str(exc)
    except (ValueError, RuntimeError) as exc:
        stop_reason, error = 'error', type(exc).__name__ + ': ' + str(exc)
    closed = decisive is not None or known == possible(bundle)
    r = {'key': key, 'context': bundle['context'], 'absolute_ceiling': ceiling,
         'epsilon': plan['epsilon'], 'seeded_a_minus': seeded, 'a_minus': sorted(known),
         'a_plus': sorted(known if closed else possible(bundle)),
         'possible_size': len(possible(bundle)),
         'union_closed': closed, 'witnesses': witnesses, 'queries': queries, 'trace': trace,
         'decisive_negative_query': decisive, 'stop_reason': stop_reason, 'error': error,
         'started_utc': started, 'ended_utc': utc(), 'driver_wall_sec': time.perf_counter() - t0,
         'solver_sec': plan['solver_sec'], 'checker_sec': plan['checker_sec'],
         'max_union_queries': plan['max_union_queries']}
    save(dest, r)
    print(utc(), key, 'union', len(r['a_minus']), len(r['a_plus']), closed, stop_reason, flush=True)
    return r


# ---------------------------------------------------------------- soundness scan

ARCHIVED = (SOURCE, REPO / 'results/census/maintenance_refinement')


_CACHE: dict = {}


def _extract(r):
    keep = {'context': r.get('context'), 'qualified_negative': r.get('qualified_negative'),
            'excluded_reactions': r.get('excluded_reactions'),
            'spec': {'base_sha256': r['spec'].get('base_sha256'), 'query': {
                k: r['spec']['query'].get(k) for k in ('epsilon', 'ceiling', 'unseen', 'fixed_support')}},
            'positives': [{'support': w['support']} for w in r.get('positives', [])]}
    return keep


def _records(folder: Path, context: str):
    """Query records (only the fields the scan needs), cached by path and mtime."""
    qdir = folder / 'queries'
    if not qdir.exists():
        return
    for path in sorted(qdir.glob(context + '_*.json.gz')):
        try:
            stamp = path.stat().st_mtime_ns
            if _CACHE.get(path, (None,))[0] != stamp:
                _CACHE[path] = (stamp, _extract(load(path)))
            r = _CACHE[path][1]
        except (OSError, EOFError, ValueError, KeyError):
            continue  # a record being written; picked up on the next scan
        if r.get('context') == context:
            yield path, r


def soundness_scan(folders, family_sha256, context='maintenance_fba', archived=ARCHIVED):
    """Every exact-audited point versus every qualified refutation of the same family.

    A qualified residual refutation at ceiling c, floor e and residual set U
    states that no point of the family with at most c counted active reactions
    (each at least e in magnitude) activates any member of U. A point audited at
    floor f >= e with support S, |S| <= c and S & U nonempty is a contradiction:
    it is a member of the refuted family. Only records whose query base digest
    equals the frozen family's digest take part; scoped refutations
    (fixed-support or reaction-absent subfamilies) are not used as exclusions.
    """
    exclusions, points = [], []
    for folder in [Path(f) for f in folders] + [Path(a) for a in archived]:
        for path, r in _records(folder, context):
            spec = r['spec']
            if spec.get('base_sha256') != family_sha256:
                continue
            q = spec['query']
            floor = Fraction(q['epsilon'])
            scoped = q.get('fixed_support') is not None or bool(r.get('excluded_reactions'))
            if r.get('qualified_negative') and not scoped and q.get('ceiling') is not None:
                # unseen None: the whole family at this ceiling is refuted (minimum lower bounds)
                exclusions.append({'source': str(path.relative_to(REPO)), 'ceiling': q['ceiling'],
                                   'floor': floor, 'excluded': None if q.get('unseen') is None else set(q['unseen'])})
            for w in r.get('positives', []):
                points.append({'source': str(path.relative_to(REPO)), 'floor': floor,
                               'support': set(w['support'])})
        udir = folder / 'unions'
        if udir.exists() and folder not in [Path(a) for a in archived]:
            for path in sorted(udir.glob(context + '_C*.json.gz')):
                r = load(path)
                for w in r.get('witnesses', []):
                    points.append({'source': str(path.relative_to(REPO)) + ':witness',
                                   'floor': Fraction(r['epsilon']), 'support': set(w['support'])})
    contradictions = []
    for e in exclusions:
        for p in points:
            hit = p['support'] if e['excluded'] is None else p['support'] & e['excluded']
            if p['floor'] >= e['floor'] and len(p['support']) <= e['ceiling'] and hit:
                contradictions.append({'exclusion': e['source'], 'ceiling': e['ceiling'],
                                       'exclusion_floor': str(e['floor']), 'point_floor': str(p['floor']),
                                       'point': p['source'], 'support_size': len(p['support']),
                                       'reactions': sorted(hit)})
    return {'utc': utc(), 'n_exclusions': len(exclusions), 'n_points': len(points),
            'contradictions': contradictions}


def write_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True, default=str) + '\n')
    tmp.replace(path)
