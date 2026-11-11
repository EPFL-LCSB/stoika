#!/usr/bin/env python3
"""Offline scaling qualification and descriptive paired-block comparisons."""
from __future__ import annotations

import argparse
from collections import defaultdict
import importlib.util
import json
from pathlib import Path
import statistics as stats
import sys

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('scaling_driver_for_analysis', HERE / 'scaling.py')
S = importlib.util.module_from_spec(spec)
spec.loader.exec_module(S)
R = S.R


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


def describe(values):
    return {'median': stats.median(values), 'min': min(values), 'max': max(values), 'n': len(values)}


def analyze(phase, report=False):
    master = S.verify_master()
    aggregate_path = S.OUT / phase / 'manifest.json'
    manifest = json.loads(aggregate_path.read_text())
    assert manifest['state'] == 'completed', 'No partial-campaign scientific results'
    master_hash = S.sha(S.CFG / 'pilot_policy.json')
    assert manifest['master_policy_sha256'] == master_hash
    cohorts = ['baseline25'] if phase == 'smoke' else S.COHORTS
    expected = {(c, a['framework'], a['strategy'], b) for c in cohorts for b in range(1 if phase == 'smoke' else 3) for a in R.ARMS}
    observed = [(r['cohort'], r['framework'], r['strategy'], r['block']) for r in manifest['trials']]
    assert len(observed) == len(set(observed)) and set(observed) == expected
    summaries = {}
    inputs = {S.relative(aggregate_path): S.sha(aggregate_path), S.relative(S.CFG / 'pilot_policy.json'): master_hash,
              S.relative(Path(__file__)): S.sha(Path(__file__))}
    metric_rows = []
    answer_groups = defaultdict(list)
    for cohort in cohorts:
        S.configure(cohort)
        # Frozen C2 analyzer performs all full-vector numerical, source, grid,
        # execution/memoization, status and scalar gates. No legacy plots/docs.
        S.AN.analyze(phase, report=False)
        path = R.OUT / phase / 'analysis' / 'summary.json'
        summaries[cohort] = json.loads(path.read_text())
        child_manifest_path = path.parent / 'analysis_manifest.json'
        child_manifest = json.loads(child_manifest_path.read_text())
        inputs.update(child_manifest['inputs'])
        inputs[S.relative(path)] = S.sha(path)
        inputs[S.relative(child_manifest_path)] = S.sha(child_manifest_path)
        import csv
        with (path.parent / 'trial_metrics.csv').open() as stream:
            for row in csv.DictReader(stream):
                metric_rows.append(dict(cohort=cohort, framework=row['framework'], strategy=row['strategy'], block=int(row['block']),
                                        **{k: float(v) for k, v in row.items() if k not in ['framework', 'strategy', 'block']}))
        with (path.parent / 'model_outcomes.csv').open() as stream:
            for row in csv.DictReader(stream):
                key = (row['model_id'], row['condition'], row['query'])
                answer_groups[key].append((cohort, row['state'], row['status'], None if row['objective'] == '' else float(row['objective'])))
    errors = []
    max_cross_cohort_gap = 0.0
    for key, rows in answer_groups.items():
        if len({r[0] for r in rows}) == 1:
            continue
        signatures = {(r[1], r[2]) for r in rows}
        if len(signatures) != 1:
            errors.append({'type': 'cross_cohort_status', 'group': key, 'states': list(signatures)})
        values = [r[3] for r in rows if r[3] is not None]
        gap = max(values) - min(values) if values else 0
        max_cross_cohort_gap = max(max_cross_cohort_gap, gap)
        if gap > 1e-6:
            errors.append({'type': 'cross_cohort_scalar', 'group': key, 'spread': gap})
    out = S.OUT / phase
    parity = {'state': 'failed' if errors else 'passed', 'master_policy_sha256': master_hash, 'phase': phase,
              'trials': len(observed), 'cohort_gates': {k: v['parity'] for k, v in summaries.items()},
              'maximum_cross_cohort_scalar_spread': max_cross_cohort_gap, 'absolute_tolerance': 1e-6, 'errors': errors}
    S.write_json(out / 'parity.json', parity)
    if errors:
        raise RuntimeError('Cross-cohort parity failure: no scientific report or plots')
    matched = []
    for cohort in cohorts:
        for strategy in ['reconstruct', 'cache', 'union']:
            for metric in ['total_seconds', 'resident_later_two_conditions_seconds', 'process_peak_rss_mib']:
                values = {fw: {r['block']: r[metric] for r in metric_rows if r['cohort'] == cohort and r['framework'] == fw and r['strategy'] == strategy} for fw in ['cobra', 'strata']}
                ratios = [values['cobra'][b] / values['strata'][b] for b in sorted(values['cobra'])]
                matched.append({'cohort': cohort, 'strategy': strategy, 'metric': metric,
                                'ratio_of_arm_medians': stats.median(values['cobra'].values()) / stats.median(values['strata'].values()),
                                'paired_ratios': ratios, 'paired_ratio_summary': describe(ratios)})
    scaling = []
    metrics = ['total_seconds', 'first_use_derived_seconds', 'checkpoint_1_seconds', 'resident_later_two_conditions_seconds',
               'process_peak_rss_mib', 'first_use_sequential_peak_rss_mib', 'construction_or_reload_seconds', 'solve_seconds', 'extraction_audit_seconds']
    if phase == 'screen':
        for arm in R.ARMS:
            for metric in metrics:
                by_cohort = {c: {r['block']: r[metric] for r in metric_rows if r['cohort'] == c and (r['framework'], r['strategy']) == (arm['framework'], arm['strategy'])} for c in S.COHORTS}
                ratios = [by_cohort['full100'][b] / by_cohort['baseline25'][b] for b in sorted(by_cohort['baseline25'])]
                scaling.append(dict(arm, metric=metric, ratio_of_arm_medians=stats.median(by_cohort['full100'].values()) / stats.median(by_cohort['baseline25'].values()),
                                    paired_size_ratios=ratios, paired_ratio_summary=describe(ratios)))
    summary = {'campaign': 'cohort_scaling_v2', 'phase': phase, 'parity': parity, 'cohorts': summaries,
               'size_scaling': scaling, 'matched_framework_comparisons': matched, 'scope': 'Three technical screening blocks; no confidence intervals or biological population inference. Cohort size and added model composition vary together.'}
    S.write_json(out / 'summary.json', summary)
    S.AN.csv_write(out / 'trial_metrics.csv', metric_rows)
    S.AN.csv_write(out / 'scaling.csv', [dict(framework=r['framework'], strategy=r['strategy'], metric=r['metric'],
                                            ratio_of_arm_medians=r['ratio_of_arm_medians'], **r['paired_ratio_summary']) for r in scaling])
    if report:
        render(summary)
        write_report(summary, master)
    outputs = [out / 'parity.json', out / 'summary.json', out / 'trial_metrics.csv']
    if phase == 'screen':
        outputs.append(out / 'scaling.csv')
    if report:
        outputs += list((S.ROOT / 'figures/strata/cohort/scaling' / phase).glob('*'))
        outputs.append(S.DOC / f'{phase.upper()}_REPORT.md')
    S.write_json(out / 'analysis_manifest.json', {'inputs': inputs, 'outputs': {S.relative(p): S.sha(p) for p in outputs}, 'solver_calls': 0})
    print(json.dumps({'state': parity['state'], 'trials': len(observed), 'cross_cohort_maximum_scalar_gap': max_cross_cohort_gap,
                      'comparisons': {c: v['comparisons'] for c, v in summaries.items()}}, indent=2))


def render(summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    dest = S.ROOT / 'figures/strata/cohort/scaling' / summary['phase']
    dest.mkdir(parents=True, exist_ok=True)
    order = [('cobra', 'reconstruct'), ('strata', 'reconstruct'), ('cobra', 'cache'), ('strata', 'cache'),
             ('cobra', 'union'), ('strata', 'union'), ('native', 'artifact_members'), ('native', 'artifact_union')]
    labels = ['COBRA reconstruct', 'STRATA reconstruct', 'COBRA cache', 'STRATA cache', 'COBRA union', 'STRATA union', 'Native member artifact', 'Native union artifact']
    colors = ['#d79571', '#237c87']
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), layout='constrained')
    panels = [('total_seconds', 'Artifact-ready / framework fresh job', 'Seconds'),
              ('first_use_derived_seconds', 'First use: preparation + reload where applicable', 'Seconds (sum of separate timers for native)'),
              ('resident_later_two_conditions_seconds', 'Later two conditions in resident job', 'Seconds'),
              ('first_use_sequential_peak_rss_mib', 'Sequential first-use whole-process peak RSS', 'MiB (max of prep and reload peaks for native)')]
    cohorts = list(summary['cohorts'])
    width = .34 if len(cohorts) == 2 else .62
    for ax, (metric, title, xlabel) in zip(axes.flat, panels):
        largest = 0
        for j, cohort in enumerate(cohorts):
            rows = {(r['framework'], r['strategy']): r['metrics'] for r in summary['cohorts'][cohort]['arm_summaries']}
            vals = [rows[a][metric]['median'] for a in order]
            lower = [v - rows[a][metric]['min'] for a, v in zip(order, vals)]
            upper = [rows[a][metric]['max'] - v for a, v in zip(order, vals)]
            y = np.arange(8) + (j - (len(cohorts) - 1) / 2) * width
            ax.barh(y, vals, height=width, xerr=[lower, upper], capsize=2, color=colors[j], label=f"{summary['cohorts'][cohort]['parity']['models']} models")
            largest = max(largest, max(v + e for v, e in zip(vals, upper)))
        ax.set_yticks(np.arange(8), labels)
        ax.invert_yaxis()
        ax.set_title(title, fontsize=11)
        ax.set_xlabel(xlabel)
        ax.set_xlim(0, largest * 1.08)
        ax.legend(frameon=False, fontsize=9)
    n = next(iter(summary['cohorts'].values()))['arm_summaries'][0]['metrics']['total_seconds']['n']
    fig.suptitle(f'Original AGORA2 cohort scaling · three documented conditions\n{n} technical blocks; bars medians, whiskers observed min–max', fontsize=13)
    fig.savefig(dest / 'scaling.png', dpi=190)
    fig.savefig(dest / 'scaling.pdf', metadata={'CreationDate': None, 'ModDate': None})
    plt.close(fig)


def write_report(summary, master):
    lines = [f"# Cohort scaling v2: {summary['phase']}", '',
             f"Completed {summary['parity']['trials']} trials. All source hashes, complete arm/block/member/condition grids, cross-arm status/scalar gates and independently reconstructed full-flux feasibility audits passed. Cross-cohort maximum scalar spread for shared members: {summary['parity']['maximum_cross_cohort_scalar_spread']:.6g}; absolute threshold 1e-6.", '',
             'This is a bounded screening study, not an independent five-block confirmation. The 25-model baseline is nested in the prespecified 100-model archive-name selection. Size and model composition change together; two sizes cannot establish an asymptotic scaling law. No model is selected by growth or speed, and no missing acquisition is replaced.', '',
             'The same pinned Western-anoxic, high-fiber-anoxic and Western-oxic (EX_o2(e) >= -10 where mapped) conditions are used. Maximal growth and available acetate/butyrate capacities at >=90% of each condition-specific growth optimum are returned with full source-order flux witnesses. Product capacities are not predicted secretion. Original auxiliary-source allowances remain; the earlier joint-closure sensitivity changed growth for 14/25 baseline models, so these are conditional model capacities, not validated nutritional phenotypes. Nongrowth, infeasibility, unavailable exchange and skipped product queries remain explicit.', '',
             'All arms use compact split LPs, the same native solver policy and common full return/audit contract. Each framework has reconstruct/cache/exact-union strategies; framework-neutral native member/union artifacts provide strong reuse controls available to either framework. Matrix columns are not required to have identical internal ordering. Exact previously answered bound-vector/query tuples are memoized in every arm.', '',
             'The fresh-job timer starts after imports and frozen-source verification; it includes canonical reads, all-condition preparation, native construction or reload, switching, solving, full-vector extraction/audits, memoization and cleanup. Final output-file writing is excluded consistently. Native first-use totals are paired sums of separately measured preparation and fresh-job times, not an enclosing process timer. Preparation writes a mathematical MPS/coordinate package without a solved basis. Every reload audits its full matrix/bounds/objective and profile. Preparation and reload use separate processes; their sequential memory peak is the maximum, not the sum. Later resident conditions are different problems, not identical warm repeats.', '',
             'Condition positions are balanced by three Latin rotations. Arm order is seeded, and shared member order is paired within blocks. Cohort execution order is only partially balanced (25 first twice, 100 first once). Comparisons report both ratios of arm medians and paired block ratios, without confidence intervals or significance claims.', '']
    preflight = json.loads((S._in_archive(ROOT, master['preflight_path'])).read_text())
    for label, result in summary['cohorts'].items():
        p = result['parity']
        structure = preflight['structures'][label]
        lines += [f"## {label}: {p['models']} measured models", '',
                  f"Maximum objective spread {p['maximum_objective_spread']:.6g}; maximum independent witness violation {p['maximum_independent_witness_violation']:.6g}. Counts: `{json.dumps(p['counts'], sort_keys=True)}`. Requested/distinct member-conditions per trial: {result['requested_member_conditions_per_trial']}/{result['novel_member_conditions_per_trial']}.", '',
                  f"Whole registered cohort structure ({structure['member_count']} members): union {structure['union_columns']} / summed {structure['summed_member_columns']} net-flux columns, {structure['union_rows']} rows and {structure['union_nonzeros']} nonzeros. Pairwise exact-column Jaccard median {structure['pairwise_exact_column_jaccard']['median']:.4f}; objective-column variants {structure['objective_column_count']}. Smoke uses only its first four members, so these whole-cohort counts are not smoke matrix sizes.", '',
                  f"Growth outcomes: `{json.dumps(result['phenotypes'], sort_keys=True)}`.", '',
                  '| Arm | Fresh job median [min–max], s | Derived first use, s | Later resident conditions, s | Fresh-job peak, MiB | Sequential first-use peak, MiB |',
                  '|---|---:|---:|---:|---:|---:|']
        for arm in result['arm_summaries']:
            m = arm['metrics']; t = m['total_seconds']
            lines.append(f"| {arm['framework']}/{arm['strategy']} | {t['median']:.3f} [{t['min']:.3f}–{t['max']:.3f}] | {m['first_use_derived_seconds']['median']:.3f} | {m['resident_later_two_conditions_seconds']['median']:.3f} | {m['process_peak_rss_mib']['median']:.1f} | {m['first_use_sequential_peak_rss_mib']['median']:.1f} |")
        lines += ['', 'Comparators are selected by lowest median at each boundary. A ratio above one favors the chosen STRATA arm; native controls are not credited to STRATA.', '']
        for comparison in result['comparisons']:
            paired = comparison['paired_ratio_summary']
            lines.append(f"- {comparison['metric']}, {comparison['comparator_scope']}: {'/'.join(comparison['comparator'])} / {'/'.join(comparison['strata'])}; ratio of medians {comparison['ratio_of_arm_medians']:.4f}, paired ratios {paired['min']:.4f}–{paired['max']:.4f}.")
    lines += ['', '## Matched framework strategies', '', '| Cohort / strategy | Boundary | COBRA/STRATA ratio of medians | Paired range |', '|---|---|---:|---:|']
    for row in summary['matched_framework_comparisons']:
        p = row['paired_ratio_summary']
        lines.append(f"| {row['cohort']} / {row['strategy']} | {row['metric']} | {row['ratio_of_arm_medians']:.3f} | {p['min']:.3f}–{p['max']:.3f} |")
    if summary['size_scaling']:
        lines += ['', '## Measured 100/25 size ratios', '', '| Arm | Boundary | Ratio of medians | Paired range |', '|---|---|---:|---:|']
        for row in summary['size_scaling']:
            if row['metric'] not in ['total_seconds', 'first_use_derived_seconds', 'first_use_sequential_peak_rss_mib']:
                continue
            p = row['paired_ratio_summary']
            lines.append(f"| {row['framework']}/{row['strategy']} | {row['metric']} | {row['ratio_of_arm_medians']:.3f} | {p['min']:.3f}–{p['max']:.3f} |")
    lines += ['', '## Reproduction', '', f"`python scripts/strata/cohort/scaling_analysis.py --phase {summary['phase']} --report`", '',
              f"Frozen policy SHA256: `{summary['parity']['master_policy_sha256']}`. Per-cohort analyses retain full outcome tables and source manifests. This analysis uses no solvers. Figures show medians and observed ranges of technical blocks; native first-use bars are sums of separate timers. All earlier campaign files are preserved.", '']
    (S.DOC / f"{summary['phase'].upper()}_REPORT.md").write_text('\n'.join(lines))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--phase', choices=['smoke', 'screen'], required=True)
    parser.add_argument('--report', action='store_true')
    args = parser.parse_args()
    analyze(args.phase, args.report)
