#!/usr/bin/env python
"""Per-reaction membership baseline under the exact CENSUS evidence rules.

One query per possible candidate j and ceiling C: does a point of the frozen
P. putida maintenance FBA family with at most C counted active reactions
activate j? A witness is an exact-audited point; an exclusion needs matching
Z3/cvc5 UNSAT and a complete Ethos check of the cvc5 refutation. Unresolved
primary queries (30 s / 180 s) are rerun once at the refinement limits
(90 s / 360 s); both records are kept.

Stages
  freeze            pin inputs, copy the qualified proof tools, write the task list
  worker --worker N claim tasks from the shared list with O_EXCL claim files;
                    one OS process, its own ledger file and phase_id
"""
import argparse
import os
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))

from census_ledger import BudgetExhausted  # noqa: E402
from census_series import (REPO, costed_query, disk_free_gb, freeze, install,  # noqa: E402
                                       load, open_ledger, outcome, possible, save, statuses, utc)

PHASE = REPO / 'results/census/membership_baseline'
CONFIG = REPO / 'configs/census/membership_baseline.json'


def tasks(plan, bundle):
    return [(c, j) for c in plan['ceilings'] for j in sorted(possible(bundle))]


def task_key(bundle, c, j):
    return bundle['context'] + '_C' + str(c) + '_member_' + j


def claim(key):
    path = PHASE / 'claims' / key
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    os.write(fd, (str(os.getpid()) + '\t' + utc() + '\n').encode())
    os.close(fd)
    return True


def run_task(bundle, plan, ledger, c, j):
    key = task_key(bundle, c, j)
    dest = PHASE / 'members' / (key + '.json')
    if dest.exists():
        return load(dest)
    rows = []
    primary = costed_query(bundle, plan, ledger, folder=PHASE, key=key, ceiling=c, unseen=[j],
                           solver_sec=plan['solver_sec'], checker_sec=plan['checker_sec'])
    rows.append({'tier': 'primary', 'key': key, 'outcome': outcome(primary), 'statuses': statuses(primary),
                 'solver_sec': plan['solver_sec'], 'checker_sec': plan['checker_sec']})
    final = primary
    if outcome(primary) == 'unresolved':
        refine = costed_query(bundle, plan, ledger, folder=PHASE, key=key + '_refine', ceiling=c, unseen=[j],
                              solver_sec=plan['refinement_solver_sec'],
                              checker_sec=plan['refinement_checker_sec'])
        rows.append({'tier': 'refinement', 'key': key + '_refine', 'outcome': outcome(refine),
                     'statuses': statuses(refine), 'solver_sec': plan['refinement_solver_sec'],
                     'checker_sec': plan['refinement_checker_sec']})
        final = refine
    support = final['positives'][0]['support'] if final['positives'] else None
    record = {'key': key, 'context': bundle['context'], 'ceiling': c, 'reaction': j,
              'epsilon': plan['epsilon'], 'outcome': outcome(final), 'resolved_at': rows[-1]['tier'],
              'attempts': rows, 'witness_support': support, 'utc': utc()}
    save(dest, record)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['freeze', 'worker'], required=True)
    parser.add_argument('--worker', type=int)
    parser.add_argument('--amend', action='store_true')
    args = parser.parse_args()
    plan = load(CONFIG)
    bundle = load(REPO / plan['family_file'])
    if args.stage == 'freeze':
        freeze(PHASE, CONFIG, plan, amend=args.amend)
        save(PHASE / 'tasks.json', [{'ceiling': c, 'reaction': j, 'key': task_key(bundle, c, j)}
                                    for c, j in tasks(plan, bundle)])
        print('frozen', len(tasks(plan, bundle)), 'tasks', flush=True)
        return
    if not (PHASE / 'protocol.json').exists():
        raise SystemExit('freeze first')
    label = 'w%02d' % args.worker
    install(PHASE, label)
    ledger = open_ledger(PHASE, plan, label)
    note = 'task list exhausted'
    try:
        for c, j in tasks(plan, bundle):
            key = task_key(bundle, c, j)
            if (PHASE / 'members' / (key + '.json')).exists() or (PHASE / 'claims' / key).exists():
                continue
            if disk_free_gb(PHASE) < 50:
                note = 'free disk below 50 GB'
                break
            if not claim(key):
                continue
            try:
                record = run_task(bundle, plan, ledger, c, j)
                print(utc(), label, key, record['outcome'], record['resolved_at'], flush=True)
            except BudgetExhausted as exc:
                (PHASE / 'claims' / key).unlink(missing_ok=True)
                note = 'budget exhausted: ' + str(exc)
                break
            except (ValueError, RuntimeError) as exc:
                save(PHASE / 'members' / (key + '.json'),
                     {'key': key, 'context': bundle['context'], 'ceiling': c, 'reaction': j,
                      'epsilon': plan['epsilon'], 'outcome': 'error',
                      'error': type(exc).__name__ + ': ' + str(exc), 'utc': utc()})
                print(utc(), label, key, 'error', exc, flush=True)
            time.sleep(0)
    finally:
        ledger.close(note=note)


if __name__ == '__main__':
    main()
