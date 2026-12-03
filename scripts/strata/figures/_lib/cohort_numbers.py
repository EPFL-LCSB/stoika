#!/usr/bin/env python3
"""Extract manuscript numbers only from a complete checked v10 campaign.

This is a reporting consumer, not a numerical worker or a replacement audit.
It never constructs a native problem or calls a solver.
"""
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import statistics

import frozen_policy  # a record may be the archive's published copy (path_scrub_map.json)

ROOT = Path(__file__).resolve().parents[4]


def _recorded_names():
    """(folder here, folder as recorded) from recorded_paths.json, longest first."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), "recorded_paths.json")
    with open(spec, encoding="utf-8") as handle:
        prefixes = json.load(handle)["prefixes"]
    pairs = [(new.rstrip("/"), old.rstrip("/")) for old, new in prefixes.items()
             if old.startswith(("results/", "configs/", "data/"))]
    return sorted(pairs, key=lambda pair: -len(pair[0]))


_RECORDED_NAMES = _recorded_names()


def recorded_name(rel):
    """Name a path of this layout as the measurement records name it (the
    working layout they were measured in); other paths are returned unchanged."""
    for new, old in _RECORDED_NAMES:
        if rel == new or rel.startswith(new + "/"):
            return old + rel[len(new):]
    return rel

RES = ROOT / 'results/strata/cohort'
ARMS = ['strata__cache', 'strata__union', 'cobra__cache', 'cobra__union']


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def describe(values):
    assert len(values) == 3
    return {'median': statistics.median(values), 'minimum': min(values),
            'maximum': max(values), 'values': values}


def main():
    summary_path = RES / 'cohort/confirm/summary.json'
    summary = json.loads(summary_path.read_text())
    assert summary['state'] == 'passed'
    assert summary['historical_rows_pooled'] is False
    rows = summary['rows']
    assert len(rows) == 48
    parity = summary['parity']
    assert parity['state'] == 'passed'
    assert parity['all_four_arms_compared_including_strata_union']
    by = {(r['budget'], r['block'], r['arm']): r for r in rows}
    assert len(by) == 48
    blocks = [0, 1, 2]
    budget_payload = {}
    q3_payload = {}
    for budget in [1, 3, 10, 30]:
        arms = {}
        for arm in ARMS:
            selected = [by[budget, b, arm] for b in blocks]
            arms[arm] = {
                key: describe([r[key] for r in selected])
                for key in ['first_use_s', 'construction_s',
                            'construction_fraction_of_firstuse',
                            'later_two_conditions_s', 'peak_rss_mib']}
            if budget == 3:
                entry = dict(arms[arm])
                for boundary, total_key, component_key in [
                    ('first_use', 'first_use_s', 'first_use_components_s'),
                    ('later', 'later_two_conditions_s', 'later_two_components_s')]:
                    actual = sorted(selected, key=lambda r: r[total_key])[1]
                    components = actual[component_key]
                    assert abs(sum(components.values()) - actual[total_key]) < 1e-7
                    entry[boundary + '_actual_median_trial'] = {
                        'block': actual['block'], 'total_s': actual[total_key],
                        'components_s': components,
                        'raw_result': actual['output'],
                        'raw_result_sha256': actual['output_sha256']}
                q3_payload[arm] = entry
        cobra = min(['cobra__cache', 'cobra__union'],
                    key=lambda a: arms[a]['first_use_s']['median'])
        strata = min(['strata__cache', 'strata__union'],
                     key=lambda a: arms[a]['first_use_s']['median'])
        cmed = arms[cobra]['first_use_s']['median']
        smed = arms[strata]['first_use_s']['median']
        paired = [
            {'block': b,
             'cobra_first_use_s': by[budget, b, cobra]['first_use_s'],
             'strata_first_use_s': by[budget, b, strata]['first_use_s'],
             'cobra_over_strata': by[budget, b, cobra]['first_use_s'] /
                                 by[budget, b, strata]['first_use_s'],
             'seconds_saved': by[budget, b, cobra]['first_use_s'] -
                              by[budget, b, strata]['first_use_s'],
             'percent_reduction': 100 * (1 -
                 by[budget, b, strata]['first_use_s'] /
                 by[budget, b, cobra]['first_use_s'])}
            for b in blocks]
        budget_payload[str(budget)] = {
            'arms': arms, 'selected_cobra_arm': cobra,
            'selected_strata_arm': strata, 'best_cobra_median_s': cmed,
            'best_strata_median_s': smed,
            'seconds_saved_difference_of_medians': cmed - smed,
            'percent_reduction_from_cell_medians': 100 * (1 - smed / cmed),
            'ratio_of_cell_medians': cmed / smed,
            'paired': paired,
            'paired_ratio': describe([r['cobra_over_strata'] for r in paired]),
            'paired_seconds_saved': describe([r['seconds_saved'] for r in paired]),
            'paired_percent_reduction': describe([r['percent_reduction'] for r in paired])}

    q3_best = budget_payload['3']
    ca, sa = q3_best['selected_cobra_arm'], q3_best['selected_strata_arm']
    differences = {}
    for boundary in ['first_use', 'later']:
        c = q3_payload[ca][boundary + '_actual_median_trial']
        s = q3_payload[sa][boundary + '_actual_median_trial']
        delta = {k: c['components_s'][k] - s['components_s'][k]
                 for k in c['components_s']}
        assert abs(sum(delta.values()) - (c['total_s'] - s['total_s'])) < 1e-7
        differences[boundary] = {
            'cobra_arm': ca, 'strata_arm': sa,
            'cobra_median_trial_block': c['block'],
            'strata_median_trial_block': s['block'],
            'total_seconds_difference': c['total_s'] - s['total_s'],
            'component_seconds_difference_cobra_minus_strata': delta,
            'interpretation': 'Descriptive component differences between the actual median-total trials; component medians are not independently stacked. Negative differences are retained.'}
    same_strategy = {}
    for strategy in ['cache', 'union']:
        c, s = q3_payload['cobra__' + strategy], q3_payload['strata__' + strategy]
        same_strategy[strategy] = {
            'first_use_median_seconds_saved': c['first_use_s']['median'] - s['first_use_s']['median'],
            'construction_median_seconds_saved': c['construction_s']['median'] - s['construction_s']['median'],
            'later_median_seconds_saved': c['later_two_conditions_s']['median'] - s['later_two_conditions_s']['median']}

    states = Counter()
    native_statuses = Counter()
    executed_native_statuses = Counter()
    witness_count = witness_bytes = 0
    saved_flux_values = 0
    profile = None
    sources = {recorded_name(str(summary_path.relative_to(ROOT))): sha(summary_path)}
    count_keys = ['requested_answers', 'accepted_answers', 'executed_solves',
                  'unavailable_answers', 'nonpositive_growth_skips',
                  'memoized_answers', 'zero_optima', 'box_capped_optima']
    for row in rows:
        path = ROOT / row['output']
        assert frozen_policy.verified_sha256(path, row['output_sha256']) == row['output_sha256']
        sources[row['output']] = row['output_sha256']
        raw = json.loads(path.read_text())
        if profile is None:
            profile = raw['solver_profile']
        assert raw['solver_profile'] == profile and profile['Threads'] == 1
        for record in raw['records']:
            for answer in record['answers']:
                states[answer['state']] += 1
                if 'status' in answer:
                    native_statuses[str(answer['status'])] += 1
                if answer.get('executed'):
                    executed_native_statuses[str(answer['status'])] += 1
                    saved_flux_values += answer.get('returned_flux_count', 0)
        witness = raw['witness_archive']
        assert witness['unique_flux_vectors'] == row['executed_solves']
        witness_count += witness['unique_flux_vectors']
        witness_bytes += witness['bytes']
    totals = {key: sum(row[key] for row in rows) for key in count_keys}
    assert witness_count == totals['executed_solves'] == parity['audited_unique_full_flux_vectors']
    assert sum(states.values()) == totals['requested_answers']
    manifest_path = RES / 'cohort/confirm/manifest.json'
    manifest = json.loads(manifest_path.read_text())
    assert manifest['state'] == 'completed' and len(manifest['trials']) == 48
    sources[recorded_name(str(manifest_path.relative_to(ROOT)))] = sha(manifest_path)
    smoke_path = RES / 'cohort/smoke/summary.json'
    smoke = json.loads(smoke_path.read_text())
    assert smoke['state'] == 'passed' and len(smoke['rows']) == 16
    sources[recorded_name(str(smoke_path.relative_to(ROOT)))] = sha(smoke_path)
    payload = {
        'schema_version': 1,
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'campaign': summary['campaign'], 'state': 'passed',
        'producer': recorded_name(str(Path(__file__).relative_to(ROOT))),
        'producer_sha256': sha(Path(__file__)), 'new_solver_calls': 0,
        'historical_rows_pooled': False, 'policy_sha256': summary['policy_sha256'],
        'native_profile_read_back_in_every_job': profile,
        'statistic_definitions': {
            'first_use': 'One enclosing fresh-worker subprocess launch-to-exit timer for every arm.',
            'best_arm': 'One fixed strategy per framework and budget selected by the three-block median; not chosen separately in each block.',
            'seconds_saved': 'Difference between the selected three-block cell medians.',
            'percent_reduction': '100 times (1 - selected STRATA median / selected COBRApy median).',
            'paired_ratio': 'Within-block selected COBRApy time / selected STRATA time; median and min/max of the three ratios.',
            'technical_scope': 'Three paired technical blocks on one host; not biological replicates or a significance test.'},
        'budgets': budget_payload, 'q3': q3_payload,
        'q3_best_strategy_component_differences': differences,
        'q3_same_strategy_contrasts': same_strategy,
        'interpretation_limits': [
            'The faster COBRApy and STRATA strategies may construct different numbers and sizes of solver models. Their total-time difference need not be a reduction in the construction component alone.',
            'Lower per-model construction cost can make retention of individual solver models practical, avoiding the input assembly and update costs of a larger combined model.',
            summary['component_scope'],
            'Peak memory is one execution-local VmHWM value before final metadata serialization; no additive operation-level memory decomposition is available.',
            'Inherited historical confirmation_scope and native memory_combination fields do not specify the new execution; see cohort_metadata_interpretation.json.'],
        'counts': {'per_trial_by_budget': parity['counts_per_budget'],
                   'all_48_jobs': totals,
                   'returned_answer_states': dict(states),
                   'returned_native_status_codes': dict(native_statuses),
                   'executed_native_status_codes': dict(executed_native_statuses),
                   'unique_full_flux_vectors_saved_and_audited': witness_count,
                   'saved_scalar_flux_values': saved_flux_values,
                   'compressed_witness_bytes': witness_bytes,
                   'completed_jobs': len(manifest['trials']),
                   'recorded_attempts': len(manifest['attempts']),
                   'failed_or_incomplete_attempts': sum(a.get('state') != 'completed' for a in manifest['attempts'])},
        'separate_smoke_qualification_not_timing_pooled': {
            'jobs': len(smoke['rows']),
            'models': smoke['parity']['models'],
            'unique_full_flux_vectors_saved_and_audited': smoke['parity']['audited_unique_full_flux_vectors'],
            'counts_per_trial_by_budget': smoke['parity']['counts_per_budget']},
        'parity': parity,
        'component_sum_maximum_absolute_error_s': max(
            abs(sum(r[c].values()) - r[t]) for r in rows
            for c, t in [('first_use_components_s', 'first_use_s'),
                         ('later_two_components_s', 'later_two_conditions_s')]),
        'source_sha256': sources}
    out = RES / 'numeric_payload.json'
    out.write_text(json.dumps(payload, indent=2) + '\n')
    print(json.dumps({'state': 'passed', 'output': recorded_name(str(out.relative_to(ROOT))),
                      'sha256': sha(out), 'witnesses': witness_count,
                      'by_budget': {q: {k: v for k, v in cell.items()
                          if k in ['selected_cobra_arm', 'selected_strata_arm',
                                   'best_cobra_median_s', 'best_strata_median_s',
                                   'seconds_saved_difference_of_medians',
                                   'percent_reduction_from_cell_medians']}
                          for q, cell in budget_payload.items()}}, indent=2))


if __name__ == '__main__':
    main()
