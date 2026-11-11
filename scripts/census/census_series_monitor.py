#!/usr/bin/env python
"""Solver-free supervisor for the 2026-10-08 overnight phases.

Every interval it
* scans every exact-audited point against every qualified refutation of the
  same frozen family (``soundness_scan``); on any contradiction it writes
  INCIDENT.md into each phase and stops every driver it launched or that is
  listed as a driver in the phases' pids.txt (verified by command line);
* stops every remaining driver at the configured hard stop;
* optionally keeps the number of live drivers at ``--budget`` by launching
  further membership-baseline workers while unclaimed tasks remain, before the
  launch cutoff, and while at least 50 GB of disk is free.

Each driver runs at most one solver/checker child at a time, so the number of
live drivers bounds the number of concurrently running solver processes.
"""
import argparse
import datetime as dt
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))

from census_series import REPO, disk_free_gb, load, record_pid, soundness_scan, utc, write_json  # noqa: E402
from census_rational_smt import digest  # noqa: E402

SERIES = REPO / 'results/census/ceiling_series'
MEMBERS = REPO / 'results/census/membership_baseline'
FOLDERS = [SERIES, SERIES / 'floor_1e-3', MEMBERS]
DRIVER_SCRIPTS = ('run_ceiling_series.py', 'run_membership_baseline.py')


def cmdline(pid):
    try:
        return Path(f'/proc/{pid}/cmdline').read_bytes().replace(b'\0', b' ').decode()
    except OSError:
        return ''


def drivers():
    """Live driver PIDs from every phase pids.txt, verified by command line."""
    live = {}
    for folder in FOLDERS:
        path = folder / 'pids.txt'
        if not path.exists():
            continue
        for line in path.read_text().splitlines():
            parts = line.split('\t')
            if len(parts) < 3 or parts[1] != 'driver':
                continue
            pid = int(parts[0])
            text = cmdline(pid)
            if any(s in text for s in DRIVER_SCRIPTS):
                live[pid] = (str(folder.relative_to(REPO)), parts[2], text)
    return live


def stop_all(reason):
    stopped = []
    for pid, (folder, label, text) in drivers().items():
        try:
            os.kill(pid, signal.SIGTERM)
            stopped.append({'pid': pid, 'folder': folder, 'label': label})
        except ProcessLookupError:
            pass
    print(utc(), 'stopped', len(stopped), 'drivers:', reason, flush=True)
    return stopped


def unclaimed_tasks():
    path = MEMBERS / 'tasks.json'
    if not path.exists():
        return 0
    n = 0
    for t in load(path):
        if not (MEMBERS / 'claims' / t['key']).exists() and not (MEMBERS / 'members' / (t['key'] + '.json')).exists():
            n += 1
    return n


def next_worker_index():
    used = [-1]
    path = MEMBERS / 'pids.txt'
    if path.exists():
        for line in path.read_text().splitlines():
            parts = line.split('\t')
            if len(parts) >= 3 and parts[1] == 'driver' and parts[2].startswith('w'):
                used.append(int(parts[2][1:]))
    launched = MEMBERS / 'monitor_launched.txt'
    if launched.exists():
        for line in launched.read_text().splitlines():
            used.append(int(line.split('\t')[1]))
    return max(used) + 1


def launch_worker(index):
    logs = MEMBERS / 'driver_logs'
    logs.mkdir(parents=True, exist_ok=True)
    with (logs / ('w%02d.log' % index)).open('a') as stream:
        child = subprocess.Popen([sys.executable, str(REPO / 'scripts/census/run_membership_baseline.py'),
                                  '--stage', 'worker', '--worker', str(index)],
                                 cwd=REPO, stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
    with (MEMBERS / 'monitor_launched.txt').open('a') as stream:
        stream.write(f'{child.pid}\t{index}\t{utc()}\n')
    record_pid(MEMBERS, child.pid, 'launcher', 'w%02d' % index)
    return child


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--interval', type=float, default=30)
    parser.add_argument('--budget', type=int, default=28)
    parser.add_argument('--fill', action='store_true')
    parser.add_argument('--fill-cutoff-local', default='2026-10-08T04:45:00+02:00')
    args = parser.parse_args()
    plan = load(REPO / 'configs/census/ceiling_series.json')
    hard_stop = dt.datetime.fromisoformat(plan['hard_stop_local']).timestamp() - 300
    cutoff = dt.datetime.fromisoformat(args.fill_cutoff_local).timestamp()
    family = digest(load(REPO / plan['family_file'])['data'])
    record_pid(SERIES, os.getpid(), 'monitor', 'monitor')
    children = []
    idle_rounds = 0
    while True:
        scan = soundness_scan(FOLDERS, family)
        live = drivers()
        status = {'utc': utc(), 'live_drivers': len(live), 'scan': {k: v for k, v in scan.items() if k != 'contradictions'},
                  'contradictions': len(scan['contradictions']), 'disk_free_gb': disk_free_gb(SERIES),
                  'unclaimed_membership_tasks': unclaimed_tasks()}
        write_json(SERIES / 'monitor_status.json', status)
        if scan['contradictions']:
            stopped = stop_all('soundness contradiction')
            text = ['# INCIDENT: exact point contradicts a qualified refutation', '',
                    f'Detected {utc()} by scripts/census/census_series_monitor.py.', '',
                    'Every driver listed in the phases\' pids.txt was sent SIGTERM; each driver kills its own',
                    'solver/checker child by its Popen handle.', '', '```json',
                    json.dumps({'contradictions': scan['contradictions'], 'stopped': stopped}, indent=2), '```', '']
            for folder in [SERIES, MEMBERS]:
                (folder / 'INCIDENT.md').write_text('\n'.join(text))
            return 2
        if time.time() >= hard_stop:
            if live:
                stop_all('hard stop')
            write_json(SERIES / 'monitor_status.json', {**status, 'note': 'hard stop reached'})
            return 0
        if args.fill and time.time() < cutoff and disk_free_gb(MEMBERS) >= 50:
            free = args.budget - len(live)
            pending = status['unclaimed_membership_tasks']
            while free > 0 and pending > 0:
                index = next_worker_index()
                children.append(launch_worker(index))
                print(utc(), 'launched membership worker', index, flush=True)
                free -= 1
                pending -= 1
                time.sleep(2)
        for c in children:
            c.poll()
        if not live:
            idle_rounds += 1
            if idle_rounds >= 3 and (not args.fill or status['unclaimed_membership_tasks'] == 0 or time.time() >= cutoff):
                print(utc(), 'no live drivers; monitor exits', flush=True)
                return 0
        else:
            idle_rounds = 0
        time.sleep(args.interval)


if __name__ == '__main__':
    raise SystemExit(main())
