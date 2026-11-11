#!/usr/bin/env python3
"""Controlled editing-route checks for STRATA; no comparative speed/usability claim.

Seven tiny Gurobi LP solves are planned. An in-memory removal/restoration of actual
PGI tests the biological, mathematical and advanced native-only routes separately.
The selected PPP coupling coefficient 0.8 is solely a software-test input, not an
experimental measurement or a physiological case study. All source fluxes and all
mathematical constraints are checked. Native execution requires root review.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import pickle

from stoika.io import load_model_auto_detect
from stoika.optim.canonical import canonical_problem_dict, problem_digest
from stoika.optim.constraints import OptimizationConstraint
from stoika.optim.problem_builder import ProblemBuilder
from stoika.optim.variables import OptimizationVariable
from stoika.solvers import GurobiInterface, SolverConfig
from stoika.solvers.attestation import ProfileAttestationError, attest_solver_profile
from stoika.utils.exceptions import SolverError

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'results/strata/edit_routes/edit_routes'
SOURCE = ROOT / 'models/e_coli/e_coli_core/model.json'
SOURCE_SHA = '97c6e9116d0f7d3be1c41fe14e5741a702e875be3ff26ed41e2a2a062d5db5da'
TOL = 1e-7
COUPLING = 0.8  # Fixed illustrative software-test input, not measured physiology.
PROFILE = {'Threads': 1, 'Method': 0, 'Presolve': 0, 'Seed': 0,
           'FeasibilityTol': 1e-8, 'OptimalityTol': 1e-8}
COUNTS = {'adapter_instances': 0, 'abstract_build_calls': 0, 'gurobi_optimizations': 0,
          'rejected_structural_sync_calls': 0, 'rejected_profile_checks': 0}
LIVE = []


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean(data):
    if isinstance(data, float) and not math.isfinite(data):
        return '+inf' if data > 0 else '-inf' if data < 0 else 'NaN'
    if isinstance(data, dict): return {str(k): clean(v) for k, v in data.items()}
    if isinstance(data, (list, tuple)): return [clean(v) for v in data]
    return data


def dump(path, data):
    path.write_text(json.dumps(clean(data), indent=2, sort_keys=True, allow_nan=False) + '\n')


def digest(data):
    return hashlib.sha256(json.dumps(clean(data), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def load(glucose_lb=-10.0, remove_PGI=False):
    model = load_model_auto_detect(SOURCE)
    model.reactions.get_by_id('EX_glc__D_e').lower_bound = glucose_lb
    original_PGI = model.reactions.get_by_id('PGI').copy()
    if remove_PGI: model.remove_reactions(['PGI'])
    return model, original_PGI


def formulate(model):
    return ProblemBuilder().build_fba_problem(model, representation='signed_net')


def make_solver(problem, name):
    COUNTS['adapter_instances'] += 1
    solver = GurobiInterface(model_name=name)
    LIVE.append(solver)
    COUNTS['abstract_build_calls'] += 1
    solver.build_problem_from_abstract(problem, config=SolverConfig(
        output_verbosity_level=0, solver_specific_params={'gurobi': PROFILE}))
    attest_solver_profile(solver, PROFILE, required=tuple(PROFILE))
    return solver


def native_snapshot(solver):
    """Independent named readback for these linear signed-net LPs only.

    Private native access is explicit here; this is an audit helper, not a public
    backend-agnostic STRATA API or an automatic synchronization guarantee.
    """
    gm = solver._solver_problem
    gm.update()
    assert gm.NumQConstrs == 0 and gm.NumQNZs == 0 and gm.NumGenConstrs == 0
    assert gm.NumSOS == 0
    variables = {v.VarName: {'lb': float(v.LB), 'ub': float(v.UB),
                             'type': v.VType, 'objective': float(v.Obj)}
                 for v in gm.getVars()}
    constraints = {}
    for c in gm.getConstrs():
        row = gm.getRow(c)
        constraints[c.ConstrName] = {'sense': c.Sense, 'rhs': float(c.RHS),
            'expression': {row.getVar(i).VarName: float(row.getCoeff(i)) for i in range(row.size())}}
    return {'variables': variables, 'constraints': constraints,
            'objective_direction': 'max' if gm.ModelSense == -1 else 'min',
            'objective_constant': float(gm.ObjCon)}


def declared_snapshot(problem):
    rows = {}
    for c in problem.constraints:
        if c.lb == c.ub: sense, rhs = '=', c.lb
        elif math.isfinite(c.lb) and not math.isfinite(c.ub): sense, rhs = '>', c.lb
        elif not math.isfinite(c.lb) and math.isfinite(c.ub): sense, rhs = '<', c.ub
        else: raise AssertionError('This local LP checker deliberately excludes ranged/free rows.')
        rows[c.name] = {'sense': sense, 'rhs': float(rhs),
                        'expression': {n: float(k) for n, k in c.expression.items() if k != 0}}
    return {'variables': {v.name: {'lb': float(v.lb), 'ub': float(v.ub),
                                  'type': {'continuous': 'C'}[v.type],
                                  'objective': float(problem.objective.expression.get(v.name, 0.0))}
                           for v in problem.variables},
            'constraints': rows, 'objective_direction': problem.objective.direction,
            'objective_constant': 0.0}


def assert_native_equals(solver, expected_problem):
    native = native_snapshot(solver)
    expected = declared_snapshot(expected_problem)
    assert native == expected, {'native_digest': digest(native), 'expected_digest': digest(expected)}
    return {'native_readback_sha256': digest(native), 'declared_readback_sha256': digest(expected),
            'exact_named_linear_math_equal': True,
            'variables': len(native['variables']), 'constraints': len(native['constraints']),
            'linear_nonzeros': sum(len(c['expression']) for c in native['constraints'].values())}


def biological_state(model):
    present = 'PGI' in {r.id for r in model.reactions}
    r = model.reactions.get_by_id('PGI') if present else None
    return {'PGI_present': present, 'reaction_count': len(model.reactions),
            'PGI_record': {'name': r.name, 'gene_reaction_rule': r.gene_reaction_rule,
                           'subsystem': r.subsystem, 'annotation': r.annotation,
                           'notes': r.notes, 'stoichiometry': {m.id: k for m, k in r.metabolites.items()}}
                          if present else None}


def full_checks(flux, objective, expected_problem, source, glucose_lb, coupling=None):
    assert set(flux) == {r['id'] for r in source['reactions']}, 'Must check every original source flux.'
    balances = {m['id']: 0.0 for m in source['metabolites']}
    source_bounds = 0.0
    source_objective = 0.0
    for r in source['reactions']:
        value = float(flux[r['id']]); assert math.isfinite(value)
        lower = glucose_lb if r['id'] == 'EX_glc__D_e' else r['lower_bound']
        source_bounds = max(source_bounds, lower-value, value-r['upper_bound'])
        source_objective += r.get('objective_coefficient', 0.0) * value
        for met, coeff in r['metabolites'].items(): balances[met] += coeff * value
    variable_violation = max(max(0.0, v.lb-flux[v.name], flux[v.name]-v.ub)
                             for v in expected_problem.variables)
    row_violation = 0.0
    for c in expected_problem.constraints:
        value = sum(k*flux[n] for n, k in c.expression.items())
        row_violation = max(row_violation, c.lb-value, value-c.ub)
    errors = {'source_mass_balance_max_abs': max(map(abs, balances.values())),
              'source_bound_violation': max(0.0, source_bounds),
              'source_objective_error': abs(source_objective-objective),
              'declared_variable_bound_violation': variable_violation,
              'declared_constraint_violation': max(0.0, row_violation),
              'selected_software_test_coupling_violation': max(0.0, coupling*flux['GLCpts']-flux['G6PDH2r'])
                                                       if coupling is not None else 0.0}
    assert max(errors.values()) <= TOL, errors
    return {'source_fluxes_checked': len(source['reactions']),
            'source_balances_checked': len(source['metabolites']),
            'declared_variables_checked': len(expected_problem.variables),
            'declared_constraints_checked': len(expected_problem.constraints), 'errors': errors}


def solve(solver, expected_problem, source, case, glucose_lb, coupling=None):
    attestation = attest_solver_profile(solver, PROFILE, required=tuple(PROFILE))
    equality = assert_native_equals(solver, expected_problem)
    COUNTS['gurobi_optimizations'] += 1
    result = solver.optimize()
    assert result.status == 'optimal' and result.primals is not None, result.status
    flux = {name: float(value) for name, value in result.primals.items()}
    checks = full_checks(flux, result.objective_value, expected_problem, source, glucose_lb, coupling)
    assert flux['GLCpts'] > TOL
    payload = {'case': case, 'backend': 'STRATA GurobiInterface', 'status': result.status,
               'objective': float(result.objective_value), 'glucose_lower_bound': glucose_lb,
               'PPP_flux': flux['G6PDH2r'], 'glucose_import_flux': flux['GLCpts'],
               'PPP_glucose_ratio': flux['G6PDH2r']/flux['GLCpts'], 'PGI_flux': flux['PGI'],
               'checks': checks, 'native_vs_expected_math': equality,
               'profile_attestation': attestation, 'fluxes': flux,
               'expected_mathematical_digest': problem_digest(expected_problem)}
    dump(OUT/(case+'.json'), payload)
    return payload


def ratio_constraint():
    return OptimizationConstraint('ppp_to_glucose_software_test',
                                  {'G6PDH2r': 1.0, 'GLCpts': -COUPLING}, lb=0.0)


def main():
    assert sha(SOURCE) == SOURCE_SHA
    OUT.mkdir(parents=True, exist_ok=True)
    source = json.loads(SOURCE.read_text())
    PGI_source = next(r for r in source['reactions'] if r['id'] == 'PGI')
    assert PGI_source['metabolites'] == {'g6p_c': -1.0, 'f6p_c': 1.0}
    assert PGI_source['lower_bound'] == -1000.0 and PGI_source['upper_bound'] == 1000.0
    expected_model, _ = load()
    expected_original = formulate(expected_model)
    assert len(expected_original.variables) == 95 and len(expected_original.constraints) == 72
    restoration = []

    # Route 1: biological PGI restoration; formulate P and construct N anew.
    theta, PGI = load(remove_PGI=True)
    old_P = formulate(theta)
    old_digest = problem_digest(old_P)
    assert len(old_P.variables) == 94
    theta.add_reactions([PGI])
    assert problem_digest(old_P) == old_digest and len(old_P.variables) == 94
    P_theta = formulate(theta)
    N_theta = make_solver(P_theta, 'PGI_biological_route')
    r = solve(N_theta, expected_original, source, 'PGI_biological_route', -10.0)
    state = biological_state(theta)
    assert state['PGI_record']['annotation'] == PGI_source['annotation']
    assert state['PGI_record']['gene_reaction_rule'] == PGI_source['gene_reaction_rule']
    restoration.append({'route': 'biological', 'result': r, 'biological_state': state,
                        'P_has_PGI': True, 'old_P_unchanged_by_theta_edit': True,
                        'P_equals_fresh_original_math': problem_digest(P_theta) == problem_digest(expected_original)})

    # Route 2: P-only restoration; a variable alone is not a reaction.
    theta_P, _ = load(remove_PGI=True)
    P_math = formulate(theta_P)
    P_math.add_variable(OptimizationVariable('PGI', lb=-1000.0, ub=1000.0))
    P_math.constraints['stoich_g6p_c'].expression['PGI'] = -1.0
    P_math.constraints['stoich_f6p_c'].expression['PGI'] = 1.0
    assert problem_digest(P_math) == problem_digest(expected_original)
    N_math = make_solver(P_math, 'PGI_mathematical_route')
    r = solve(N_math, expected_original, source, 'PGI_mathematical_route', -10.0)
    restoration.append({'route': 'mathematical', 'result': r, 'biological_state': biological_state(theta_P),
                        'P_has_PGI': True, 'P_equals_fresh_original_math': True,
                        'biological_annotations_not_created_by_P_edit': True})

    # Route 3: advanced native-only restoration. _solver_problem is private.
    theta_N, _ = load(remove_PGI=True)
    P_stale = formulate(theta_N)
    stale_digest = problem_digest(P_stale)
    N_only = make_solver(P_stale, 'PGI_native_only_route')
    native_var = N_only.add_variable('PGI', lb=-1000.0, ub=1000.0)
    gm = N_only._solver_problem
    gm.chgCoeff(gm.getConstrByName('stoich_g6p_c'), native_var, -1.0)
    gm.chgCoeff(gm.getConstrByName('stoich_f6p_c'), native_var, 1.0)
    gm.update()
    assert problem_digest(P_stale) == stale_digest and len(P_stale.variables) == 94
    r = solve(N_only, expected_original, source, 'PGI_native_only_route', -10.0)
    N_only.write_to_file(str(OUT/'PGI_native_only.mps'))
    restoration.append({'route': 'native_only_advanced', 'result': r,
                        'biological_state': biological_state(theta_N), 'P_has_PGI': False,
                        'P_unchanged': True, 'N_has_PGI': True,
                        'native_only_PGI_present_in_native_export_not_saved_P': True,
                        'private_backend_specific_access': 'N._solver_problem and gurobipy.Model.chgCoeff',
                        'outside_synchronization_contract': True})
    assert max(r['result']['objective'] for r in restoration)-min(r['result']['objective'] for r in restoration) <= TOL

    # A separate software-test input tests named two-flux constraint persistence.
    theta_ratio, _ = load(glucose_lb=-5.0)
    P_base = formulate(theta_ratio)
    N_base = make_solver(P_base, 'custom_constraint_base')
    P_augmented = P_base.copy()
    P_augmented.add_constraint(ratio_constraint())
    before = native_snapshot(N_base)
    try:
        N_base.sync_from_abstract(P_augmented)
    except SolverError as exc:
        rejection = {'exception_type': type(exc).__name__, 'message': str(exc)}
        COUNTS['rejected_structural_sync_calls'] += 1
    else: raise AssertionError('A structural P addition must require reconstruction.')
    after = native_snapshot(N_base)
    assert before == after
    rejection.update({'native_math_unchanged': True, 'before_sha256': digest(before),
                      'after_sha256': digest(after), 'optimizations_in_rejected_attempt': 0})

    # P is the sole formulation edit target; reconstruction applies it to N.
    N_augmented = make_solver(P_augmented, 'P_custom_constraint_reconstructed')
    P_added = solve(N_augmented, P_augmented, source, 'P_custom_constraint_reconstructed', -5.0, COUPLING)
    saved = OUT/'augmented_problem.pkl'
    saved.write_bytes(pickle.dumps(P_augmented))  # Trusted same-version local bytes only.
    restored = pickle.loads(saved.read_bytes())
    assert problem_digest(restored) == problem_digest(P_augmented)
    N_restored = make_solver(restored, 'P_custom_constraint_reloaded')
    P_reloaded = solve(N_restored, restored, source, 'P_custom_constraint_reloaded', -5.0, COUPLING)
    assert abs(P_added['objective']-P_reloaded['objective']) <= TOL
    dump(OUT/'augmented_problem_canonical.json', canonical_problem_dict(P_augmented))

    # Explicit execution-profile check: perturb a valid value, reject, restore.
    optimizations_before = COUNTS['gurobi_optimizations']
    N_base.set_parameter('FeasibilityTol', 1e-6)
    wrong_readback = N_base.get_parameter('FeasibilityTol')
    assert wrong_readback == 1e-6
    try:
        attest_solver_profile(N_base, PROFILE, required=tuple(PROFILE))
    except ProfileAttestationError as exc:
        profile_rejection = {'exception_type': type(exc).__name__, 'message': str(exc)}
        COUNTS['rejected_profile_checks'] += 1
    else: raise AssertionError('Explicit readback must reject mismatched requested tolerance.')
    assert COUNTS['gurobi_optimizations'] == optimizations_before
    N_base.set_parameter('FeasibilityTol', PROFILE['FeasibilityTol'])
    profile_rejection.update({'requested': PROFILE['FeasibilityTol'], 'effective_while_rejected': wrong_readback,
                              'optimizations_while_mismatched': 0,
                              'after_restore': attest_solver_profile(N_base, PROFILE, required=tuple(PROFILE))})

    # Add only to N: P and the biological model remain unchanged.
    base_digest = problem_digest(P_base)
    row = ratio_constraint()
    N_base.add_constraint(row.name, expression_map=row.expression, lb=row.lb, ub=row.ub)
    assert problem_digest(P_base) == base_digest
    N_added = solve(N_base, P_augmented, source, 'N_only_custom_constraint', -5.0, COUPLING)
    N_base.write_to_file(str(OUT/'N_only_custom_constraint.mps'))
    # Reconstruct from unchanged P: no manual replay of the N-only constraint.
    N_dropped = make_solver(P_base, 'unchanged_P_reconstruction')
    reconstructed_base = solve(N_dropped, P_base, source, 'unchanged_P_reconstruction', -5.0)
    assert row.name not in native_snapshot(N_dropped)['constraints']
    assert row.name not in {c.name for c in P_base.constraints}
    assert abs(P_added['objective']-N_added['objective']) <= TOL
    assert reconstructed_base['objective'] > N_added['objective']+TOL
    assert len(P_base.variables) == 95 and len(P_base.constraints) == 72
    assert len(P_augmented.variables) == 95 and len(P_augmented.constraints) == 73
    assert COUNTS == {'adapter_instances': 7, 'abstract_build_calls': 7, 'gurobi_optimizations': 7,
                      'rejected_structural_sync_calls': 1, 'rejected_profile_checks': 1}, COUNTS

    for solver in LIVE:
        # Dispose directly: clear_problem would construct a new native model.
        solver._solver_problem.dispose()
    production_sources = [ROOT/p for p in [
        'src/stoika/core/base_metabolic_model.py', 'src/stoika/core/reaction.py',
        'src/stoika/optim/problem_builder.py', 'src/stoika/optim/problem.py',
        'src/stoika/optim/canonical.py', 'src/stoika/solvers/gurobi_interface.py',
        'src/stoika/solvers/_sync_contract.py', 'src/stoika/solvers/config.py',
        'src/stoika/solvers/attestation.py']]
    report = {'schema_version': 1, 'created_utc': datetime.now(timezone.utc).isoformat(),
        'status': 'passed_checked_edit_routes', 'source_model': str(SOURCE.relative_to(ROOT)),
        'source_sha256': sha(SOURCE), 'tolerance': TOL, 'requested_profile': PROFILE,
        'counts': {**COUNTS, 'scipy_or_other_backend_optimizations': 0,
                   'native_gp_Model_creations_source_derived': 14,
                   'native_model_creation_basis': 'Each of seven adapter constructors creates gp.Model; each of seven abstract builds calls clear_problem, which creates another gp.Model. Final disposal does not call clear_problem.'},
        'PGI_restoration_routes': restoration,
        'structural_sync_rejection': rejection,
        'custom_constraint': {'name': row.name, 'expression': row.expression,
            'selected_ratio': COUPLING, 'meaning': 'Illustrative software-test input; not measured physiology or a 13C-data integration case study.',
            'P_edit_then_reconstruct': P_added, 'saved_P_then_reload': P_reloaded,
            'N_only_edit': N_added, 'unchanged_P_reconstruction': reconstructed_base,
            'saved_P_mathematical_identity_preserved': True,
            'N_only_edit_present_in_unchanged_P': False,
            'N_only_edit_dropped_by_unchanged_P_reconstruction': True,
            'checker_reference_note': 'P_augmented is used only as an independent expected-math checker for N-only editing, not as an update source for that native model.'},
        'profile_rejection_before_solve': profile_rejection,
        'claims_scope': {'timing_comparison': False, 'usability_comparison': False,
                        'automatically_synchronized_layers': False,
                        'TFA_reaction_addition_tested': False, 'CPLEX_executed': False,
                        'raw_native_mutations_automatically_detected': False,
                        'stable_cross_version_serialization': False},
        'limitations': ['All executed problems are small continuous FBA LPs on one bundled model; no physiological inference.',
            'Advanced native-only routes explicitly use private STRATA state and Gurobi SDK methods; they are backend-specific and outside the restricted synchronization contract.',
            'Only deliberately invoked unsupported structural synchronization and explicit profile attestation are shown to reject; no universal detection of stale or raw native edits is claimed.',
            'Named mathematical edits do not create missing biological annotations or automatically replay into a fresh formulation from the biological model.',
            'Saved pickle is trusted same-version local Python data; no general interchange standard or untrusted-file loader.'],
        'implementation_sha256': {str(p.relative_to(ROOT)): sha(p) for p in [Path(__file__), *production_sources]},
        'output_sha256': {str(p.relative_to(ROOT)): sha(p) for p in sorted(OUT.iterdir())
                          if p.is_file() and p.name != 'edit_routes_report.json'}}
    dump(OUT/'edit_routes_report.json', report)
    print(json.dumps({'status': report['status'], 'counts': report['counts'],
        'PGI_objectives': [r['result']['objective'] for r in restoration],
        'ratio_objective': P_added['objective'], 'unconstrained_objective': reconstructed_base['objective'],
        'receipt': str((OUT/'edit_routes_report.json').relative_to(ROOT))}, indent=2))


if __name__ == '__main__':
    import argparse as _argparse
    _p = _argparse.ArgumentParser(description=__doc__, formatter_class=_argparse.RawDescriptionHelpFormatter)
    _p.parse_args()
    main()
