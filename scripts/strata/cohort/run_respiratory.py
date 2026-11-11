#!/usr/bin/env python3
"""Prespecified respiratory-capacity sensitivity; no outcome-driven case selection."""
from copy import deepcopy
from datetime import datetime, timezone
import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import math
from pathlib import Path
import traceback
import warnings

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
PROTOCOL = BASE / 'respiratory_protocol.json'
SOURCES = BASE / 'respiratory_sources.json'
SOURCE = ROOT / 'models/e_coli/e_coli_core/model.json'
GLUCOSE = [0., 1., 2., 4., 6., 8., 10., 10.5]
ARMS = {'original_oxygen_bound': None, 'respiratory_capacity_15': 15.}
OUTPUTS = {'acetate_secretion': {'EX_ac_e': 1.},
           'oxygen_import': {'EX_o2_e': -1.},
           'net_transhydrogenase_NADPH': {'THD2': 1., 'NADTRHD': -1.}}
PROFILE = {'Threads': 1, 'Method': 0, 'Presolve': 0, 'Seed': 0,
           'FeasibilityTol': 1e-8, 'OptimalityTol': 1e-8}
TOL = 1e-7
NEAR_OPTIMAL_ABS_TOL = 1e-7
COUNTS = {'Gurobi_constructions': 0, 'Gurobi_optimizations': 0,
          'independent_HiGHS_optimizations': 0, 'supported_objective_updates': 0}
IMPL = [ROOT / 'src/stoika/optim/problem_builder.py',
        ROOT / 'src/stoika/optim/problem.py',
        ROOT / 'src/stoika/optim/canonical.py',
        ROOT / 'src/stoika/solvers/gurobi_interface.py',
        ROOT / 'src/stoika/solvers/attestation.py']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, data, exclusive=False):
    def clean(v):
        if isinstance(v, float) and not math.isfinite(v):
            return '+inf' if v > 0 else '-inf' if v < 0 else 'NaN'
        if isinstance(v, dict): return {str(k): clean(w) for k, w in v.items()}
        if isinstance(v, (list, tuple)): return [clean(w) for w in v]
        return v
    with path.open('x' if exclusive else 'w') as f:
        json.dump(clean(data), f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')


def versions():
    result = {}
    for name in ['stoika', 'gurobipy', 'scipy', 'numpy']:
        try: result[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError: result[name] = 'not-distribution-installed'
    return result


def prepare():
    assert SOURCES.is_file(), 'Source provenance must be reviewed before freezing.'
    BASE.mkdir(parents=True, exist_ok=True)
    protocol = {
        'created_utc_before_run': datetime.now(timezone.utc).isoformat(),
        'status': 'frozen_before_any_solve',
        'purpose': 'Transparent transfer of a measured respiratory capacity into core FBA; mechanism illustration, not phenotype validation or unique STRATA capability.',
        'glucose_supply_caps': GLUCOSE, 'oxygen_arms': ARMS,
        'units': 'mmol gDW^-1 h^-1',
        'bounds': 'EX_glc__D_e in [-supply_cap,0], explicitly forbidding glucose secretion; only capacity arm sets EX_o2_e lower bound to -15; all other original bounds unchanged.',
        'growth': 'Maximize unmodified source biomass; preserve infeasible outcomes, including zero glucose with nonzero ATP maintenance.',
        'range_policies': {
            'own_near_optimum': {'floor': 'max(0, own maximum growth - 1e-7)',
                                 'outputs': ['acetate_secretion', 'oxygen_import']},
            'common_floor': {'floor': '0.9 * minimum paired maximum at each glucose supply cap, only when BOTH arms are feasible',
                             'outputs': list(OUTPUTS)}},
        'range_interpretation': 'Min/max are separate marginal optima, not joint vectors or confidence intervals. Own-near-optimum floors differ between conditions; common-floor comparison is separately reported.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in [SOURCE, SOURCES]},
        'implementation_sha256': {str(p.relative_to(ROOT)): sha(p) for p in IMPL},
        'snapshot_helper': 'scripts/strata/cohort/run_physiology.py',
        'snapshot_helper_sha256': sha(ROOT / 'scripts/strata/cohort/run_physiology.py'),
        'driver_sha256': sha(__file__), 'versions': versions(),
        'solver_profile': PROFILE, 'absolute_check_tolerance': TOL,
        'counts_rule': '16 Gurobi growth solves +16 independent growth references; each feasible point gets4 own-near-optimum FVA solves, plus6 common-floor FVA solves only if BOTH paired arms are feasible. Infeasible points receive no finite assignment or FVA.',
        'checks': ['Exact original stoichiometry and bounds apart from declared glucose/oxygen overrides',
                   'All named P/native mathematics and effective Gurobi settings before each solve',
                   'All95 source reaction fluxes and72 mass balances, every bound/added constraint/current objective after each feasible solve',
                   'Independent SciPy/HiGHS growth LP for every point, including infeasible statuses'],
        'output_policy': 'Keep every point and endpoint, unchanged results and infeasibility. No selection of the strongest dose, output or measured cap after inspecting results.',
        'limitations': ['Historical W3110 measurements are projected onto the generic E. coli core reconstruction; no experimental phenotype recreation.',
                        'Respiratory uptake capacity is not external oxygen concentration or an imposed hypoxic culture condition.',
                        'No SD reported for the cap; dose grid is a designed sensitivity, not measured doses or confidence limits.',
                        'The original normalized PPP example remains separate; no cross-strain combination of its inputs.',
                        'An oxygen uptake bound can also be implemented in COBRApy, pyTFA or native solver code.',
                        'Local HiGHS translation is a reference, not a qualified STRATA solver adapter.']}
    dump(PROTOCOL, protocol, exclusive=True)
    print(json.dumps({'protocol': str(PROTOCOL.relative_to(ROOT)), 'sha256': sha(PROTOCOL), 'solver_calls': 0}))


def bounds(source, glucose, capacity):
    b = {r['id']: (r['lower_bound'], r['upper_bound']) for r in source['reactions']}
    b['EX_glc__D_e'] = (-glucose, 0.)
    if capacity is not None: b['EX_o2_e'] = (-capacity, b['EX_o2_e'][1])
    return b


def validate_problem(p, source, glucose, capacity, floor):
    expected = bounds(source, glucose, capacity)
    assert {v.name for v in p.variables} == set(expected)
    for v in p.variables:
        assert v.type == 'continuous' and (v.lb, v.ub) == expected[v.name]
    expected_rows = {'stoich_' + m['id']: {r['id']: float(r['metabolites'][m['id']])
                     for r in source['reactions'] if m['id'] in r['metabolites']}
                     for m in source['metabolites']}
    for n, e in expected_rows.items():
        c = p.constraints[n]
        assert c.lb == c.ub == 0 and c.expression == e
    extras = {c.name for c in p.constraints} - set(expected_rows)
    assert extras == ({'growth_requirement'} if floor is not None else set())
    if floor is not None:
        c = p.constraints['growth_requirement']
        growth = {r['id']: float(r['objective_coefficient']) for r in source['reactions'] if r.get('objective_coefficient', 0)}
        assert c.expression == growth and c.lb == floor and c.ub == math.inf
    assert not p.indicator_constraints and not p.sos_constraints and not p.objective.quadratic_expression


def check_fluxes(fluxes, objective, p, source, glucose, capacity, floor):
    expected = bounds(source, glucose, capacity)
    assert set(fluxes) == set(expected) and all(math.isfinite(v) for v in fluxes.values())
    bal = {m['id']: 0. for m in source['metabolites']}
    bv, growth = 0., 0.
    for r in source['reactions']:
        x = fluxes[r['id']]
        lb, ub = expected[r['id']]
        bv = max(bv, lb - x, x - ub)
        growth += x * r.get('objective_coefficient', 0.)
        for met, coef in r['metabolites'].items(): bal[met] += coef * x
    rv = max([0.] + [max(c.lb - sum(k * fluxes[n] for n,k in c.expression.items()),
                         sum(k * fluxes[n] for n,k in c.expression.items()) - c.ub) for c in p.constraints])
    calculated = sum(k * fluxes[n] for n,k in p.objective.expression.items())
    errors = {'source_balance_max_abs': max(map(abs, bal.values())),
              'source_bounds': max(0., bv), 'all_P_rows': rv,
              'objective': abs(calculated - objective),
              'growth_floor': max(0., floor - growth) if floor is not None else 0.}
    assert max(errors.values()) <= TOL, errors
    return {'source_fluxes_checked': len(fluxes), 'source_balances_checked': len(bal),
            'declared_constraints_checked': len(p.constraints), 'growth': growth, 'errors': errors}


def native_solve(n, p, source, glucose, capacity, floor, name, helpers):
    from stoika.optim.canonical import canonical_problem_dict
    from stoika.solvers.attestation import attest_solver_profile
    validate_problem(p, source, glucose, capacity, floor)
    actual = helpers.native_snapshot(n)
    assert actual == helpers.declared_snapshot(p)
    attestation = attest_solver_profile(n, PROFILE, required=tuple(PROFILE))
    COUNTS['Gurobi_optimizations'] += 1
    s = n.optimize()
    record = {'case': name, 'status': s.status, 'glucose_supply_cap': glucose,
              'respiratory_capacity': capacity, 'growth_floor': floor,
              'canonical_problem': canonical_problem_dict(p), 'native_snapshot': actual,
              'profile_attestation': attestation}
    if s.status == 'optimal':
        assert s.primals is not None
        record['fluxes'] = {k: float(v) for k,v in s.primals.items()}
        record['objective'] = float(s.objective_value)
        record['checks'] = check_fluxes(record['fluxes'], record['objective'], p, source, glucose, capacity, floor)
    else:
        assert s.status == 'infeasible', s.status
        record['objective'] = None
        record['fluxes'] = None
    dump(OUT / (name + '.json'), record, exclusive=True)
    return record


def reference(p, source, glucose, capacity, name):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    names = [v.name for v in p.variables]; ix = {n:i for i,n in enumerate(names)}
    eq, rhs, ub, brhs = [], [], [], []
    for row in p.constraints:
        a = np.zeros(len(names))
        for n,k in row.expression.items(): a[ix[n]] = k
        if row.lb == row.ub: eq.append(a); rhs.append(row.lb)
        else:
            if math.isfinite(row.ub): ub.append(a); brhs.append(row.ub)
            if math.isfinite(row.lb): ub.append(-a); brhs.append(-row.lb)
    c = np.array([p.objective.expression.get(n,0.) for n in names])
    COUNTS['independent_HiGHS_optimizations'] += 1
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        s = linprog(-c, A_eq=csr_matrix(eq), b_eq=np.array(rhs),
                    A_ub=csr_matrix(ub) if ub else None, b_ub=np.array(brhs) if ub else None,
                    bounds=[(v.lb,v.ub) for v in p.variables], method='highs',
                    options={'presolve':False, 'threads':1, 'primal_feasibility_tolerance':1e-8,
                             'dual_feasibility_tolerance':1e-8})
    r = {'case':name, 'backend':'Independent local SciPy/HiGHS LP translation',
         'status':'optimal' if s.success else 'infeasible' if s.status == 2 else 'unexpected',
         'native_status':int(s.status), 'message':s.message, 'objective':None, 'fluxes':None,
         'warnings':[str(w.message) for w in caught], 'thread_options_forwarded_not_attested':True}
    assert r['status'] != 'unexpected', r
    if s.success:
        r['fluxes'] = dict(zip(names,map(float,s.x))); r['objective'] = float(c @ s.x)
        r['checks'] = check_fluxes(r['fluxes'],r['objective'],p,source,glucose,capacity,None)
    dump(OUT / (name + '.json'), r, exclusive=True)
    return r


def run():
    protocol = json.loads(PROTOCOL.read_text())
    assert sha(__file__) == protocol['driver_sha256']
    for group in ['input_sha256','implementation_sha256']:
        for name,h in protocol[group].items(): assert sha(_in_archive(ROOT, name)) == h, name
    assert versions() == protocol['versions']
    helper_path = _in_archive(ROOT, protocol['snapshot_helper'])
    assert sha(helper_path) == protocol['snapshot_helper_sha256']
    spec = importlib.util.spec_from_file_location('reviewed_v9_snapshot_helpers',helper_path)
    helpers = importlib.util.module_from_spec(spec);spec.loader.exec_module(helpers)
    from stoika.io import load_model_auto_detect
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.optim.constraints import OptimizationConstraint
    from stoika.optim.objective import OptimizationObjective
    from stoika.solvers import GurobiInterface, SolverConfig
    OUT.mkdir(parents=True, exist_ok=True)
    assert not any(OUT.glob('g*_growth.json')), 'Do not overwrite a partial/completed experiment.'
    source = json.loads(SOURCE.read_text())
    biomass = {r['id']:float(r['objective_coefficient']) for r in source['reactions'] if r.get('objective_coefficient',0)}
    summary = []
    def make_solver(p, name):
        COUNTS['Gurobi_constructions'] += 1
        n = GurobiInterface(model_name=name)
        n.build_problem_from_abstract(p, config=SolverConfig(output_verbosity_level=0,solver_specific_params={'gurobi':PROFILE}))
        return n
    for glucose in GLUCOSE:
        pair = {}; problems = {}
        for arm, capacity in ARMS.items():
            prefix = 'g' + str(glucose).replace('.','p') + '_' + arm
            model = load_model_auto_detect(SOURCE)
            glc = model.reactions.get_by_id('EX_glc__D_e')
            glc.lower_bound, glc.upper_bound = -glucose, 0.
            if capacity is not None: model.reactions.get_by_id('EX_o2_e').lower_bound = -capacity
            p = ProblemBuilder().build_fba_problem(model, representation='signed_net')
            validate_problem(p, source, glucose, capacity, None)
            assert p.objective.expression == biomass and p.objective.direction == 'max'
            problems[arm] = p
            n = make_solver(p, prefix)
            try: growth = native_solve(n,p,source,glucose,capacity,None,prefix+'_growth',helpers)
            finally: n.clear_problem()
            ref = reference(p,source,glucose,capacity,prefix+'_independent_growth')
            assert ref['status'] == growth['status']
            if growth['status'] == 'optimal': assert abs(ref['objective']-growth['objective']) <= TOL
            pair[arm] = {'glucose_supply_cap':glucose,'arm':arm,'status':growth['status'],
                         'maximum_growth':growth['objective'],'ranges':{}}
        feasible = [v['maximum_growth'] for v in pair.values() if v['status'] == 'optimal']
        common_floor = .9 * min(feasible) if len(feasible) == len(ARMS) else None
        for arm, capacity in ARMS.items():
            r = pair[arm]
            if r['status'] != 'optimal':
                summary.append(r); continue
            prefix = 'g' + str(glucose).replace('.','p') + '_' + arm
            policies = {'own_near_optimum':(max(0.,r['maximum_growth']-NEAR_OPTIMAL_ABS_TOL),['acetate_secretion','oxygen_import'])}
            if common_floor is not None:
                policies['common_floor'] = (common_floor,list(OUTPUTS))
                r['common_floor_status'] = 'both_arms_feasible'
            else:
                r['common_floor_status'] = 'not_compared_because_paired_arm_infeasible'
            for policy,(floor,outputs) in policies.items():
                p = deepcopy(problems[arm]);p.add_constraint(OptimizationConstraint('growth_requirement',biomass,lb=floor))
                n = make_solver(p,prefix+'_'+policy)
                r['ranges'][policy] = {'growth_floor':floor,'outputs':{}}
                try:
                    for output in outputs:
                        values = []
                        for direction in ['min','max']:
                            p.objective = OptimizationObjective(expression=dict(OUTPUTS[output]),direction=direction)
                            n.sync_from_abstract(p);COUNTS['supported_objective_updates'] += 1
                            rec = native_solve(n,p,source,glucose,capacity,floor,
                                               prefix+'_'+policy+'_'+output+'_'+direction,helpers)
                            assert rec['status'] == 'optimal'
                            values.append(rec['objective'])
                        assert values[0] <= values[1] + TOL
                        r['ranges'][policy]['outputs'][output] = values
                finally: n.clear_problem()
            summary.append(r)
        print(json.dumps({'glucose_supply_cap':glucose,'growth':{a:v['maximum_growth'] for a,v in pair.items()},'counts':COUNTS}),flush=True)
    records = [json.loads(p.read_text()) for p in OUT.glob('*.json')]
    errors = [e for r in records if 'checks' in r for e in r['checks']['errors'].values()]
    feasible_count = sum(r['status']=='optimal' for r in summary)
    assert len(summary) == 16
    expected_fva = sum(2 * len(policy['outputs']) for r in summary for policy in r['ranges'].values())
    assert COUNTS['Gurobi_optimizations'] == 16 + expected_fva
    assert COUNTS['independent_HiGHS_optimizations'] == 16
    report = {'created_utc':datetime.now(timezone.utc).isoformat(),'status':'passed_checked_complete_sensitivity',
              'protocol':str(PROTOCOL.relative_to(ROOT)),'protocol_sha256':sha(PROTOCOL),
              'driver_sha256':sha(__file__),'counts':COUNTS,'results':summary,
              'largest_saved_solution_residual':max(errors),'feasible_growth_points':feasible_count,
              'input_sha256':protocol['input_sha256'],'implementation_sha256':protocol['implementation_sha256'],
              'output_sha256':{str(p.relative_to(ROOT)):sha(p) for p in sorted(OUT.glob('*.json'))}}
    dump(OUT / 'respiratory_report.json',report,exclusive=True)
    print(json.dumps({'status':report['status'],'counts':COUNTS,'largest_residual':max(errors)}),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--prepare',action='store_true');group.add_argument('--run',action='store_true')
    args = parser.parse_args()
    if args.prepare: prepare()
    else:
        try: run()
        except Exception:
            BASE.mkdir(parents=True,exist_ok=True)
            dump(BASE/'respiratory_failure.json',{'status':'incomplete_do_not_claim_pass','counts':COUNTS,
                 'driver_sha256':sha(__file__),'traceback':traceback.format_exc()})
            raise
