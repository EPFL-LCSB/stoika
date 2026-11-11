#!/usr/bin/env python
"""Exact participation union versus the absolute reaction ceiling (P. putida maintenance FBA).

Stages
  freeze                     pin inputs and copy the qualified proof tools
  union --ceiling C          one cold-start union at ceiling C (one OS process,
                             its own ledger file and phase_id)
  union --ceiling C --variant floor_1e-3
                             the same union at the variant floor, in
                             <phase>/floor_1e-3/
"""
import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from census_series import (REPO, disk_free_gb, freeze, install, load,  # noqa: E402
                                       open_ledger, union)

PHASE = REPO / 'results/census/ceiling_series'
CONFIG = REPO / 'configs/census/ceiling_series.json'


def variant_plan(plan, variant):
    if variant is None:
        return plan, PHASE
    v = plan['floor_variants'][variant]
    out = {**plan, 'epsilon': v['epsilon'], 'ceilings': v['ceilings'],
           'phase_id_prefix': plan['phase_id_prefix'] + '_' + variant.replace('-', 'm'),
           'variant': variant}
    return out, PHASE / variant


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['freeze', 'union'], required=True)
    parser.add_argument('--ceiling', type=int)
    parser.add_argument('--variant', choices=['floor_1e-3'])
    parser.add_argument('--amend', action='store_true')
    args = parser.parse_args()
    base = load(CONFIG)
    plan, folder = variant_plan(base, args.variant)
    if args.stage == 'freeze':
        freeze(folder, CONFIG, plan, amend=args.amend)
        print('frozen', folder, flush=True)
        return
    if args.ceiling not in plan['ceilings']:
        raise SystemExit('ceiling not declared for this variant')
    if not (folder / 'protocol.json').exists():
        raise SystemExit('freeze first')
    if disk_free_gb(folder) < 50:
        raise SystemExit('free disk below 50 GB; not launching')
    label = 'C' + str(args.ceiling)
    install(folder, label)
    bundle = load(REPO / plan['family_file'])
    minima = load(REPO / plan['seed_minima'])
    seeds = [w['point'] for w in minima['witnesses']]
    ledger = open_ledger(folder, plan, label)
    note = ''
    try:
        r = union(bundle, plan, ledger, folder=folder, ceiling=args.ceiling, seeds=seeds)
        note = r['stop_reason'] or ''
    finally:
        ledger.close(note=note)


if __name__ == '__main__':
    main()
