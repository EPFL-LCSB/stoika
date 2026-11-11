#!/usr/bin/env python3
"""Independently check saved respiratory experiment records; never import a solver."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import math

ROOT = Path(__file__).resolve().parents[3]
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


BASE = ROOT / 'results/strata/cohort'
OUT = BASE / 'respiratory'
TOL = 1e-7
GRID = [0., 1., 2., 4., 6., 8., 10., 10.5]
ARMS = {'original_oxygen_bound': None, 'respiratory_capacity_15': 15.}
OBJECTIVES = {'acetate_secretion': {'EX_ac_e': 1.},
              'oxygen_import': {'EX_o2_e': -1.},
              'net_transhydrogenase_NADPH': {'THD2': 1., 'NADTRHD': -1.}}
PROFILE = {'Threads': 1, 'Method': 0, 'Presolve': 0, 'Seed': 0,
           'FeasibilityTol': 1e-8, 'OptimalityTol': 1e-8}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def dot(coefficients, fluxes):
    return sum(c * fluxes[n] for n, c in coefficients.items())


def run():
    report_path = OUT / 'respiratory_report.json'
    report = read(report_path)
    protocol_path = BASE / 'respiratory_protocol.json'
    protocol = read(protocol_path)
    assert report['status'] == 'passed_checked_complete_sensitivity'
    assert sha(protocol_path) == report['protocol_sha256']
    assert sha(ROOT / 'scripts/strata/cohort/run_respiratory.py') == report['driver_sha256'] == protocol['driver_sha256']
    for group in ['input_sha256', 'implementation_sha256']:
        assert report[group] == protocol[group]
        for relative, expected in report[group].items():
            assert sha(_in_archive(ROOT, relative)) == expected, relative
    assert sha(_in_archive(ROOT, protocol['snapshot_helper'])) == protocol['snapshot_helper_sha256']
    assert protocol['glucose_supply_caps'] == GRID
    assert protocol['oxygen_arms'] == ARMS
    assert protocol['solver_profile'] == PROFILE
    assert set(report['output_sha256']) == {
        str(p.relative_to(ROOT)) for p in OUT.glob('*.json') if p != report_path}
    for relative, expected in report['output_sha256'].items():
        assert sha(_in_archive(ROOT, relative)) == expected, relative

    source_path = ROOT / 'models/e_coli/e_coli_core/model.json'
    source = read(source_path)
    reactions = {r['id']: r for r in source['reactions']}
    ids = set(reactions)
    source_rows = {'stoich_' + m['id']: {
        r['id']: float(r['metabolites'][m['id']]) for r in source['reactions']
        if m['id'] in r['metabolites']} for m in source['metabolites']}
    growth_obj = {r['id']: float(r['objective_coefficient']) for r in source['reactions']
                  if r.get('objective_coefficient', 0)}
    assert len(reactions) == 95 and len(source_rows) == 72
    assert sum(len(v) for v in source_rows.values()) == 360
    summaries = {(r['glucose_supply_cap'], r['arm']): r for r in report['results']}
    assert len(summaries) == len(report['results']) == 16
    assert set(summaries) == {(g, arm) for g in GRID for arm in ARMS}
    maximum = {'source_mass_balance': 0., 'declared_bounds': 0.,
               'declared_growth_floor': 0., 'objective': 0.,
               'independent_growth_reference': 0.}
    checked_files = set()
    counts = {'native_records': 0, 'native_matrix_snapshots': 0,
              'native_profile_parameter_readbacks': 0,
              'reference_records': 0, 'feasible_full_flux_vectors': 0,
              'infeasible_records': 0, 'FVA_endpoints': 0}
    point_rows = []

    def check_record(path, glucose, capacity, floor, coefficients, direction, native):
        d = read(path)
        assert path.name not in checked_files
        checked_files.add(path.name)
        assert d['case'] == path.stem
        expected_bounds = {n: (float(r['lower_bound']), float(r['upper_bound']))
                           for n, r in reactions.items()}
        expected_bounds['EX_glc__D_e'] = (-glucose, 0.)
        if capacity is not None:
            expected_bounds['EX_o2_e'] = (-capacity, expected_bounds['EX_o2_e'][1])
        if native:
            counts['native_records'] += 1
            assert d['glucose_supply_cap'] == glucose and d['respiratory_capacity'] == capacity
            assert d['growth_floor'] == floor
            p = d['canonical_problem']
            assert p['version'] == 'P_digest_v1'
            assert not p['indicator_constraints'] and not p['sos_constraints']
            variables = {v[0]: (v[1], float(v[2]), float(v[3])) for v in p['variables']}
            assert len(variables) == len(p['variables']) == 95
            assert variables == {n: ('continuous', b[0], b[1]) for n, b in expected_bounds.items()}
            rows = {r[0]: ({n: float(c) for n, c in r[1]}, float(r[2]), float(r[3]))
                    for r in p['constraints']}
            expected_rows = {n: (v, 0., 0.) for n, v in source_rows.items()}
            if floor is not None:
                expected_rows['growth_requirement'] = (growth_obj, floor, math.inf)
            assert len(rows) == len(p['constraints']) and rows == expected_rows
            assert p['objective']['direction'] == direction
            assert {n: float(c) for n, c in p['objective']['linear']} == coefficients
            assert not p['objective']['quadratic']
            n = d['native_snapshot']
            assert set(n['variables']) == ids
            for name, v in n['variables'].items():
                assert v == {'type': 'C', 'lb': expected_bounds[name][0],
                             'ub': expected_bounds[name][1],
                             'objective': coefficients.get(name, 0.)}
            assert n['objective_direction'] == direction and n['objective_constant'] == 0.
            native_rows = {name: {'expression': expression, 'sense': '=', 'rhs': 0.}
                           for name, expression in source_rows.items()}
            if floor is not None:
                native_rows['growth_requirement'] = {'expression': growth_obj, 'sense': '>', 'rhs': floor}
            assert n['constraints'] == native_rows
            counts['native_matrix_snapshots'] += 1
            attestation = d['profile_attestation']
            assert attestation['profile_application_assertion_passed']
            assert not attestation['failed_parameters']
            settings = {x['parameter']: x for x in attestation['requested_vs_effective_diff']}
            assert set(settings) == set(PROFILE) == set(attestation['required_parameters'])
            for parameter, value in PROFILE.items():
                assert settings[parameter]['agrees']
                assert settings[parameter]['requested'] == settings[parameter]['effective'] == value
            assert attestation['requested_profile_hash'] == attestation['effective_profile_hash']
            counts['native_profile_parameter_readbacks'] += len(settings)
        else:
            counts['reference_records'] += 1
            assert d['thread_options_forwarded_not_attested'] is True
        assert d['status'] in ['optimal', 'infeasible']
        if d['status'] == 'infeasible':
            assert d['objective'] is None and d['fluxes'] is None
            counts['infeasible_records'] += 1
            return d
        fluxes = d['fluxes']
        assert set(fluxes) == ids and all(math.isfinite(v) for v in fluxes.values())
        mass = max(abs(dot(expression, fluxes)) for expression in source_rows.values())
        bound = max([0.] + [max(lb - fluxes[name], fluxes[name] - ub)
                            for name, (lb, ub) in expected_bounds.items()])
        growth = dot(growth_obj, fluxes)
        floor_error = max(0., floor - growth) if floor is not None else 0.
        objective_error = abs(dot(coefficients, fluxes) - d['objective'])
        for key, value in [('source_mass_balance', mass), ('declared_bounds', bound),
                           ('declared_growth_floor', floor_error), ('objective', objective_error)]:
            maximum[key] = max(maximum[key], value)
            assert value <= TOL, (path, key, value)
        counts['feasible_full_flux_vectors'] += 1
        return d

    for glucose in GRID:
        pair = {arm: summaries[glucose, arm] for arm in ARMS}
        feasible_pair = all(r['status'] == 'optimal' for r in pair.values())
        common_floor = .9 * min(r['maximum_growth'] for r in pair.values()) if feasible_pair else None
        for arm, capacity in ARMS.items():
            s = pair[arm]
            prefix = 'g' + str(glucose).replace('.', 'p') + '_' + arm
            g = check_record(OUT / (prefix + '_growth.json'), glucose, capacity,
                             None, growth_obj, 'max', True)
            ref = check_record(OUT / (prefix + '_independent_growth.json'), glucose,
                               capacity, None, growth_obj, 'max', False)
            assert g['status'] == ref['status'] == s['status']
            assert s['maximum_growth'] == g['objective']
            if g['status'] == 'infeasible':
                assert not s['ranges']
                point_rows.append({'glucose_supply_cap': glucose, 'arm': arm,
                                   'status': 'infeasible', 'growth': None})
                continue
            error = abs(g['objective'] - ref['objective'])
            maximum['independent_growth_reference'] = max(maximum['independent_growth_reference'], error)
            assert error <= TOL
            expected_policies = {'own_near_optimum':
                (max(0., g['objective'] - 1e-7), ['acetate_secretion', 'oxygen_import'])}
            if common_floor is not None:
                expected_policies['common_floor'] = (common_floor, list(OBJECTIVES))
                assert s['common_floor_status'] == 'both_arms_feasible'
            else:
                assert s['common_floor_status'] == 'not_compared_because_paired_arm_infeasible'
            assert set(s['ranges']) == set(expected_policies)
            for policy, (floor, outputs) in expected_policies.items():
                assert s['ranges'][policy]['growth_floor'] == floor
                assert set(s['ranges'][policy]['outputs']) == set(outputs)
                for output in outputs:
                    endpoints = []
                    for direction in ['min', 'max']:
                        path = OUT / f'{prefix}_{policy}_{output}_{direction}.json'
                        record = check_record(path, glucose, capacity, floor,
                                              OBJECTIVES[output], direction, True)
                        assert record['status'] == 'optimal'
                        endpoints.append(record['objective'])
                        counts['FVA_endpoints'] += 1
                    assert endpoints == s['ranges'][policy]['outputs'][output]
                    assert endpoints[0] <= endpoints[1] + TOL
            point_rows.append({'glucose_supply_cap': glucose, 'arm': arm,
                               'status': 'optimal', 'growth': g['objective'],
                               'own_maximum_floor': s['ranges']['own_near_optimum']['growth_floor'],
                               'paired_common_floor': common_floor})
        if feasible_pair:
            base, constrained = pair.values()
            assert constrained['maximum_growth'] <= base['maximum_growth'] + TOL
            for output in OBJECTIVES:
                a = base['ranges']['common_floor']['outputs'][output]
                b = constrained['ranges']['common_floor']['outputs'][output]
                assert b[0] >= a[0] - TOL and b[1] <= a[1] + TOL
        if glucose == 0.:
            assert all(r['status'] == 'infeasible' for r in pair.values())

    assert checked_files == {Path(p).name for p in report['output_sha256']}
    assert counts['native_records'] == report['counts']['Gurobi_optimizations'] == 156
    assert counts['reference_records'] == report['counts']['independent_HiGHS_optimizations'] == 16
    assert counts['FVA_endpoints'] == report['counts']['supported_objective_updates'] == 140
    assert report['counts']['Gurobi_constructions'] == 16 + 2 * 14 == 44
    assert counts['native_profile_parameter_readbacks'] == 936
    assert counts['feasible_full_flux_vectors'] == 168
    assert counts['infeasible_records'] == 4
    assert report['feasible_growth_points'] == 14
    assert max(maximum[k] for k in maximum if k != 'independent_growth_reference') <= report['largest_saved_solution_residual'] + 1e-12
    last_base = summaries[10.5, 'original_oxygen_bound']
    last_cap = summaries[10.5, 'respiratory_capacity_15']
    top = {'glucose_supply_cap': 10.5,
           'original_bound_growth_h_inverse': last_base['maximum_growth'],
           'respiratory_capacity_growth_h_inverse': last_cap['maximum_growth'],
           'growth_reduction_percent': 100 * (1 - last_cap['maximum_growth'] / last_base['maximum_growth']),
           'own_near_optimum_acetate_original': last_base['ranges']['own_near_optimum']['outputs']['acetate_secretion'],
           'own_near_optimum_acetate_capacity': last_cap['ranges']['own_near_optimum']['outputs']['acetate_secretion'],
           'common_floor_acetate_original': last_base['ranges']['common_floor']['outputs']['acetate_secretion'],
           'common_floor_acetate_capacity': last_cap['ranges']['common_floor']['outputs']['acetate_secretion']}
    receipt = {
        'schema_version': 1, 'created_utc': datetime.now(timezone.utc).isoformat(),
        'status': 'passed', 'scope': 'Independent replay of every saved native/reference result, full source flux vector, declared/native matrix and effective parameter readback. No new optimization or solver import.',
        'new_solver_constructions': 0, 'new_optimizations': 0,
        'bound_files_sha256': {str(p.relative_to(ROOT)): sha(p) for p in [
            report_path, protocol_path, source_path,
            BASE / 'respiratory_sources.json', BASE / 'proposed_protocol.json',
            ROOT / 'scripts/strata/cohort/run_respiratory.py', Path(__file__)]},
        'counts_independently_checked': counts,
        'maximum_recomputed_absolute_errors': maximum,
        'all_eight_grid_levels_and_both_arms_retained': True,
        'all_saved_file_hashes_verified': True,
        'every_growth_status_compared_with_local_HiGHS': True,
        'zero_glucose_infeasibility_retained_without_finite_growth_assignment': True,
        'own_and_common_FVA_policies_verified_separately': True,
        'common_floor_feasible_region_nesting_verified': True,
        'reported_grid_points': point_rows, 'upper_prespecified_grid_endpoint': top,
        'interpretation_limits': [
            'The stronger acetate difference holds near each arm own maximum, at different growth floors. At the common90% paired floor, acetate ranges at10.5 are identical. Do not imply obligatory acetate overflow at the same lower growth.',
            'At source oxygen cap15, the high-glucose model optimum has a positive acetate interval. This is a conditional core-model prediction, not a new measured overflow threshold or a quantitative recreation of W3110.',
            'The entire prespecified supply grid is retained; no source, cap, output or floor was chosen after observing this run.',
            'The oxygen capacity itself is an ordinary exchange bound available in other metabolic frameworks and direct solver APIs.',
            'The16 local SciPy/HiGHS checks are independent LP translations, not evidence of a qualified production STRATA HiGHS adapter.',
            'Original maintenance, biomass and strain calibration differ; point capacities do not supply propagated experimental confidence intervals.',
            'FVA endpoint optimality is solver-reported; saved vectors independently establish feasibility and objective reconstruction, not a fresh proof via additional optimization.']}
    destination = BASE / 'respiratory_independent_review.json'
    destination.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({'status': receipt['status'], 'receipt': str(destination.relative_to(ROOT)),
                      'sha256': sha(destination), 'counts': counts,
                      'errors': maximum, 'upper_grid_endpoint': top}, indent=2))


if __name__ == '__main__':
    import argparse as _argparse
    _p = _argparse.ArgumentParser(description=__doc__, formatter_class=_argparse.RawDescriptionHelpFormatter)
    _p.parse_args()
    run()
