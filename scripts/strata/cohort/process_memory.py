"""Execution-local Linux memory metric and a solver-free parent-memory test."""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import resource
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'results/strata/cohort/confirmation'


def snapshot():
    assert sys.platform == 'linux', 'Registered /proc metric requires Linux'
    fields = {}
    for line in Path('/proc/self/status').read_text().splitlines():
        if line.startswith(('VmRSS:', 'VmHWM:')):
            key, value, unit = line.split()
            assert unit == 'kB'
            fields[key[:-1] + '_bytes'] = int(value) * 1024
    assert fields['VmHWM_bytes'] >= fields['VmRSS_bytes'] > 0
    fields['getrusage_maxrss_bytes_diagnostic_only'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    fields['metric'] = 'Linux /proc/self/status VmHWM, execution-local after exec'
    return fields


def regression():
    destination = OUT / 'memory_preflight.json'
    assert not destination.exists(), 'Preserve preflight record'
    records = []
    allocation = None
    for label in ['small_parent', 'parent_holding_64_mib']:
        if label == 'parent_holding_64_mib':
            allocation = bytearray(64 * 2**20)
            for index in range(0, len(allocation), 4096):
                allocation[index] = 1
        parent = snapshot()
        result = subprocess.run([sys.executable, str(Path(__file__)), 'child'], cwd=ROOT, capture_output=True, text=True, check=True)
        records.append({'label': label, 'parent': parent, 'child': json.loads(result.stdout)})
    a, b = records
    delta = abs(b['child']['VmHWM_bytes'] - a['child']['VmHWM_bytes'])
    # The host-specific source of C3's floor must be visible, while the new
    # metric remains small after exec and independent of the retained64MiB.
    assert delta < 16 * 2**20
    assert b['child']['VmHWM_bytes'] < b['parent']['VmRSS_bytes'] - 32 * 2**20
    assert b['child']['getrusage_maxrss_bytes_diagnostic_only'] > b['child']['VmHWM_bytes'] + 32 * 2**20
    output = {'state': 'passed', 'created_utc': datetime.now(timezone.utc).isoformat(), 'platform': platform.platform(),
              'python': sys.version, 'records': records, 'child_hwm_delta_bytes': delta,
              'producer_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'solver_calls': 0, 'native_models': 0,
              'scope': 'Small accounting regression, not a model benchmark. Primary metric is execution-local VmHWM; inherited ru_maxrss is diagnostic only.'}
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps(output, indent=2))
    del allocation


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['child', 'regression'])
    args = parser.parse_args()
    if args.action == 'child':
        print(json.dumps(snapshot()))
    else:
        regression()
