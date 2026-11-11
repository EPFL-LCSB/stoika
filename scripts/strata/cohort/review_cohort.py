#!/usr/bin/env python3
"""Independently replay the fresh v10 four-arm cohort without a solver.

This reviewer imports none of the experiment's producers or analysis helpers.
It reconstructs the source matrices and nutrient bounds, reads every full flux
witness, and checks the raw result grid before comparing published summaries.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics
import zlib

import numpy as np
from scipy.io import loadmat
from scipy.sparse import coo_matrix, csc_matrix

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


CFG = ROOT / "results/strata/cohort/cohort/config"
OUT = ROOT / "results/strata/cohort/cohort"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    def invalid(value):
        raise ValueError(f"Nonfinite JSON number: {value}")
    return json.loads(Path(path).read_text(), parse_constant=invalid)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def near(actual, expected, tolerance=1e-6):
    assert math.isfinite(float(actual)) and math.isfinite(float(expected))
    assert abs(actual - expected) <= tolerance, (actual, expected, tolerance)


def source_problem(entry, policy, registry):
    path = _in_archive(ROOT, entry["canonical_path"])
    assert sha(path) == entry["canonical_sha256"]
    data = read(path)
    reactions = data["reactions"]
    mids = {m["id"]: i for i, m in enumerate(data["metabolites"])}
    rids = [r["id"] for r in reactions]
    assert len(mids) == len(data["metabolites"]) and len(rids) == len(set(rids))
    row, column, coefficients = [], [], []
    for j, reaction in enumerate(reactions):
        for mid, coefficient in reaction["metabolites"].items():
            row.append(mids[mid]); column.append(j); coefficients.append(coefficient)
    matrix = coo_matrix((coefficients, (row, column)), shape=(len(mids), len(reactions))).tocsr()
    growth = np.asarray([r.get("objective_coefficient", 0.0) for r in reactions], dtype=float)
    lower = np.asarray([r["lower_bound"] for r in reactions], dtype=float)
    upper = np.asarray([r["upper_bound"] for r in reactions], dtype=float)
    raw_entry = registry[entry["model_id"]]
    raw_path = _in_archive(ROOT, raw_entry["original_path"])
    assert sha(raw_path) == raw_entry["sha256"]
    assert zlib.crc32(raw_path.read_bytes()) & 0xffffffff == raw_entry["archive_entry"]["crc32"]
    mat = loadmat(raw_path, simplify_cells=True)
    candidates = [v for k, v in mat.items() if not k.startswith("__") and isinstance(v, dict) and "S" in v and "rxns" in v]
    assert len(candidates) == 1
    original = candidates[0]
    assert list(np.asarray(original["rxns"]).reshape(-1).astype(str)) == rids
    assert list(np.asarray(original["mets"]).reshape(-1).astype(str)) == list(mids)
    difference = csc_matrix(original["S"]) - matrix
    difference.eliminate_zeros()
    assert difference.nnz == 0
    for field, expected in [("lb", lower), ("ub", upper), ("c", growth)]:
        assert np.array_equal(np.asarray(original[field]).reshape(-1), expected)
    assert np.all(np.asarray(original["b"]).reshape(-1) == 0)
    if "csense" in original:
        assert set("".join(np.asarray(original["csense"]).reshape(-1).astype(str))) <= {"E"}
    declared = {rid: float(value) for rid, value in zip(rids, growth) if value}
    assert declared == entry["queries"][0]["coefficients"]
    assert entry["queries"][0]["name"] == "growth"
    selected_vectors = [digest(declared)]
    for specification, query in zip(policy["endpoint_panel"], entry["queries"][1:]):
        assert specification["name"] == query["name"]
        matches = [r for r in reactions if r["id"] in specification["aliases"]]
        if len(matches) != 1:
            assert query["state"] == "unavailable" and query["reason"] == "no_unique_prespecified_exchange"
        elif len(matches[0]["metabolites"]) != 1 or next(iter(matches[0]["metabolites"].values())) != -1:
            assert query["state"] == "unavailable" and query["reason"] == "unsupported_prespecified_singleton_exchange_orientation"
        else:
            assert query["state"] == "selected" and query["coefficients"] == {matches[0]["id"]: 1.0}
            selected_vectors.append(digest(query["coefficients"]))
    assert len(entry["queries"]) == 30 and len(selected_vectors) == len(set(selected_vectors))
    conditions = {}
    for condition in policy["conditions"]:
        diet = {}
        for line in (ROOT / "data/media/diets" / condition["source_filename"]).read_text().splitlines():
            if not line.strip():
                continue
            rid, value = line.split()
            assert rid.startswith("EX_") and float(value) <= 0
            if rid in diet:
                assert diet[rid] == float(value)
            diet[rid] = float(value)
        lo = lower.copy()
        for j, reaction in enumerate(reactions):
            if reaction["id"].startswith("EX_"):
                assert len(reaction["metabolites"]) == 1 and next(iter(reaction["metabolites"].values())) == -1
                lo[j] = diet.get(reaction["id"], 0.0)
        if condition["oxygen_lower_bound"] is not None and "EX_o2(e)" in rids:
            lo[rids.index("EX_o2(e)")] = condition["oxygen_lower_bound"]
        assert np.all(lo <= upper)
        bound_digest = digest(np.column_stack([lo, upper]).tolist())
        assert bound_digest == policy["condition_mapping"][entry["model_id"]][condition["id"]]["final_bound_sha256"]
        conditions[condition["id"]] = (lo, upper, bound_digest)
    query_vectors = {q["name"]: np.asarray([q["coefficients"].get(rid, 0.0) for rid in rids])
                     for q in entry["queries"] if q["state"] == "selected"}
    return dict(data=data, matrix=matrix, growth=growth, conditions=conditions, query_vectors=query_vectors)


def components(data, total, later=False):
    records = [r for r in data['records'] if not later or r['pass_id'] in (1, 2)]
    answers = [a for r in records for a in r['answers']]
    parts = {
        'source_and_condition_setup_s': 0. if later else data['common_input_and_audit_setup_seconds'] + data.get('union_coordinates_and_serialization_seconds', 0.),
        'framework_load_formulate_construct_s': (0. if later else data.get('union_construction_seconds', 0.)) + sum(r['construction_seconds'] for r in records),
        'input_checks_and_updates_s': sum(r['input_gate_seconds'] + r['switch_seconds'] for r in records) + sum(a.get('checked_answer_seconds', 0.) - a.get('solve_wall_seconds', 0.) - a.get('extraction_and_audit_seconds', 0.) for a in answers),
        'optimization_wall_s': sum(a.get('solve_wall_seconds', 0.) for a in answers),
        'flux_retrieval_and_source_checks_s': sum(a.get('extraction_and_audit_seconds', 0.) for a in answers),
        'full_witness_writing_s': sum(r.get('witness_write_seconds', 0.) for r in records if not r['memoized'])}
    parts['other_overhead_residual_s'] = total - sum(parts.values())
    assert min(parts.values()) >= -1e-6
    near(sum(parts.values()), total, 1e-7)
    return parts


def review():
    policy_path = CFG / 'pilot_policy.json'
    policy = read(policy_path)
    policy_hash = sha(policy_path)
    assert policy['campaign'] == 'pi_revision_v10_four_framework_cohort'
    assert {(a['framework'], a['strategy']) for a in policy['arms']} == {
        ('strata', 'cache'), ('strata', 'union'), ('cobra', 'cache'), ('cobra', 'union')}
    assert policy['budgets'] == [1, 3, 10, 30] and policy['technical_blocks'] == 3
    for name, expected in policy['script_sha256'].items():
        assert sha(_in_archive(ROOT, name)) == expected, name
    for item in policy['source_files']:
        assert sha(_in_archive(ROOT, item['path'])) == item['sha256'], item['path']
    gate = read(CFG / 'review_gate.json')
    assert gate['state'] == 'passed' and gate['policy_sha256'] == policy_hash
    registry = {e['model_id']: e for e in read(_in_archive(ROOT, policy['source_registry']))['models']}
    assert sha(_in_archive(ROOT, policy['source_registry'])) == policy['source_registry_sha256']
    preflight_path = OUT / 'preflight.json'
    assert sha(preflight_path) == policy['preflight_sha256']
    note_path = ROOT / 'results/strata/cohort/cohort_metadata_interpretation.json'
    note = read(note_path)
    assert note['policy_sha256'] == policy_hash
    assert note['authoritative_new_campaign']['technical_blocks'] == 3
    assert note['authoritative_new_campaign']['full_scheduled_jobs'] == 48
    entries = {e['model_id']: e for e in policy['models']}
    assert len(entries) == len(policy['models']) == 100
    problems = {n: source_problem(e, policy, registry) for n, e in entries.items()}
    manifest_path = OUT / 'confirm/manifest.json'
    manifest = read(manifest_path)
    assert manifest['state'] == 'completed' and manifest['policy_sha256'] == policy_hash
    schedules = policy['execution_blocks']['confirm']
    expected_sequence = [(s['block'], b, a['framework'], a['strategy'])
                         for s in schedules for b in s['budgets']
                         for a in s['arms_by_budget'][str(b)]]
    assert len(expected_sequence) == len(set(expected_sequence)) == 48
    assert [(e['block'], e['budget'], e['framework'], e['strategy'])
            for e in manifest['trials']] == expected_sequence
    assert not manifest['artifact_preparations']
    summary_path, parity_path = OUT / 'confirm/summary.json', OUT / 'confirm/parity.json'
    published, parity = read(summary_path), read(parity_path)
    assert published['state'] == parity['state'] == 'passed'
    assert published['policy_sha256'] == parity['policy_sha256'] == policy_hash
    assert published['parity'] == parity
    assert parity['manifest_sha256'] == sha(manifest_path)
    assert parity['trials'] == 48 and parity['all_four_arms_compared_including_strata_union']
    global_outcomes, maxima = {}, Counter()
    raw_hashes, rows, counts_by_budget = [], [], {}
    profiles_checked = 0
    for number, event in enumerate(manifest['trials'], 1):
        assert event['exit_code'] == 0 and event['preparation_subprocess_seconds'] == 0.
        assert event['preparation_inclusive_derived_seconds'] == event['worker_subprocess_seconds']
        path = _in_archive(ROOT, event['output'])
        assert sha(path) == event['output_sha256']
        data = read(path)
        assert data['state'] == 'completed' and data['policy_sha256'] == policy_hash
        assert (data['block'], data['requested_queries_per_member_condition'], data['framework'], data['strategy']) == (event['block'], event['budget'], event['framework'], event['strategy'])
        assert data['solver_profile'] == policy['solver_profile'] and data['solver_profile']['Threads'] == 1
        schedule = next(s for s in schedules if s['block'] == event['block'])
        assert data['condition_order'] == schedule['condition_order']
        assert data['model_order'] == schedule['model_order']
        expected_records = [(i, c, n) for i, c in enumerate(schedule['condition_order']) for n in schedule['model_order']]
        assert [(r['pass_id'], r['condition'], r['model_id']) for r in data['records']] == expected_records
        assert len(data['records']) == 300
        assert math.isfinite(event['worker_subprocess_seconds']) and event['worker_subprocess_seconds'] >= data['cohort_total_seconds'] > 0
        references, counts, prior_bounds = defaultdict(list), Counter(), set()
        for k in ['requested_answers', 'accepted_answers', 'executed_solves', 'unavailable_answers',
                  'nonpositive_growth_skips', 'memoized_answers', 'zero_optima', 'box_capped_optima']:
            counts[k] = 0
        for record in data['records']:
            name, condition = record['model_id'], record['condition']
            problem, entry = problems[name], entries[name]
            lower, upper, bound_hash = problem['conditions'][condition]
            state = (name, bound_hash)
            assert record['memoized'] == (state in prior_bounds)
            prior_bounds.add(state)
            if not record['memoized']:
                assert record['switch_gate'] == 'passed_exact_all_columns_and_floor'
                assert record['input_gate']['solver_profile_readback'] == policy['solver_profile']
                profiles_checked += 1
            answers = record['answers']
            assert len(answers) == event['budget']
            assert [a['query'] for a in answers] == [q['name'] for q in entry['queries'][:event['budget']]]
            growth = answers[0]
            assert growth['state'] == 'accepted_optimal'
            for query, answer in zip(entry['queries'], answers):
                assert bool(answer.get('memoized')) == record['memoized']
                counts['requested_answers'] += 1
                key = (name, condition, query['name'])
                fields = (answer['state'], answer.get('status'), answer.get('reason'))
                if key not in global_outcomes:
                    global_outcomes[key] = {'identity': fields, 'minimum': answer.get('objective'), 'maximum': answer.get('objective')}
                else:
                    old = global_outcomes[key]
                    assert old['identity'] == fields
                    if answer.get('objective') is not None:
                        old['minimum'] = min(old['minimum'], answer['objective'])
                        old['maximum'] = max(old['maximum'], answer['objective'])
                        span = old['maximum'] - old['minimum']
                        assert span <= policy['comparison_absolute_tolerance'], (key, span)
                        maxima['global_scalar_range'] = max(maxima['global_scalar_range'], span)
                if query['state'] == 'unavailable':
                    assert answer['state'] == 'unavailable' and answer['reason'] == query['reason'] and not answer.get('executed')
                    counts['unavailable_answers'] += 1
                elif query['name'] != 'growth' and growth['objective'] <= policy['positive_growth_threshold']:
                    assert answer['state'] == 'not_run' and answer['reason'] == 'qualified_nonpositive_growth' and not answer.get('executed')
                    counts['nonpositive_growth_skips'] += 1
                else:
                    assert answer['state'] == 'accepted_optimal' and answer['status'] == 2
                    assert math.isfinite(answer['objective'])
                    assert answer['returned_flux_count'] == len(problem['data']['reactions'])
                    assert bool(answer['executed']) == (not record['memoized'])
                    assert max(answer['audit'].values()) <= policy['audit_absolute_tolerance']
                    floor = None if query['name'] == 'growth' else max(0., policy['growth_fraction'] * growth['objective'] - policy['growth_floor_allowance'])
                    assert answer['floor'] == floor
                    references[answer['witness_index']].append((record, query, answer, floor))
                    counts['accepted_answers'] += 1
                    counts['zero_optima'] += abs(answer['objective']) <= policy['comparison_absolute_tolerance']
                    counts['box_capped_optima'] += bool(answer['objective_at_box_ceiling'])
                counts['executed_solves'] += bool(answer.get('executed'))
                counts['memoized_answers'] += record['memoized']
        archive = data['witness_archive']
        witness_path = _in_archive(ROOT, archive['path'])
        assert sha(witness_path) == archive['sha256'] and witness_path.stat().st_size == archive['bytes']
        seen = set()
        with gzip.open(witness_path, 'rt') as stream:
            for line in stream:
                witness = json.loads(line)
                index = witness['index']
                assert index not in seen and index in references
                seen.add(index)
                flux = np.asarray(witness['net_flux_source_reaction_order'], dtype=float)
                assert np.isfinite(flux).all()
                for record, query, answer, floor in references[index]:
                    name, condition = record['model_id'], record['condition']
                    problem = problems[name]
                    assert witness['model_id'] == name and witness['query'] == query['name']
                    lower, upper, bounds_hash = problem['conditions'][condition]
                    assert problem['conditions'][witness['condition']][2] == bounds_hash
                    assert flux.shape == (len(problem['data']['reactions']),)
                    objective = problem['query_vectors'][query['name']]
                    errors = {'row_residual': float(np.max(np.abs(problem['matrix'] @ flux), initial=0.)),
                              'bound_violation': float(max(0., np.max(lower-flux, initial=0.), np.max(flux-upper, initial=0.))),
                              'objective_error': abs(float(objective @ flux)-answer['objective']),
                              'growth_floor_violation': 0. if floor is None else max(0., floor-float(problem['growth'] @ flux))}
                    assert max(errors.values()) <= policy['audit_absolute_tolerance'], (path, name, condition, query['name'], errors)
                    near(float(problem['growth'] @ flux), answer['biomass_value'], policy['audit_absolute_tolerance'])
                    box = float(np.where(objective >= 0, objective*upper, objective*lower).sum())
                    near(box, answer['objective_box_ceiling'], policy['audit_absolute_tolerance'])
                    assert bool(answer['objective_at_box_ceiling']) == (abs(box-answer['objective']) <= policy['cap_absolute_tolerance'])
                    for field, value in errors.items():
                        maxima[field] = max(maxima[field], value)
        assert seen == set(references) == set(range(archive['unique_flux_vectors']))
        assert len(seen) == counts['executed_solves']
        assert counts['requested_answers'] == 300*event['budget']
        assert counts['accepted_answers']+counts['unavailable_answers']+counts['nonpositive_growth_skips'] == counts['requested_answers']
        if event['budget'] in counts_by_budget:
            assert counts == counts_by_budget[event['budget']]
        else:
            counts_by_budget[event['budget']] = counts
        raw_hashes.append({'path':str(path.relative_to(ROOT)), 'sha256':sha(path),
                           'witness_path':archive['path'], 'witness_sha256':archive['sha256']})
        construction = data.get('union_construction_seconds', 0.)+sum(r['construction_seconds'] for r in data['records'])
        later = sum(data['pass_seconds'][1:])
        memory = data['execution_local_memory_before_final_write']
        assert memory['VmHWM_bytes'] >= memory['VmRSS_bytes'] > 0
        row = dict(block=event['block'], budget=event['budget'], arm=data['framework']+'__'+data['strategy'],
                   first_use_s=event['worker_subprocess_seconds'], worker_s=event['worker_subprocess_seconds'],
                   internal_job_s=data['cohort_total_seconds'], construction_s=construction,
                   construction_fraction_of_firstuse=construction/event['worker_subprocess_seconds'],
                   later_two_conditions_s=later, peak_rss_mib=memory['VmHWM_bytes']/2**20,
                   first_use_components_s=components(data,event['worker_subprocess_seconds']),
                   later_two_components_s=components(data,later,True), **counts)
        rows.append(row)
        print(json.dumps({'reviewed_trials':number,'of':48,'reviewed_full_vectors':sum(r['executed_solves'] for r in rows)}),flush=True)
    assert parity['raw_results'] == raw_hashes
    assert parity['audited_unique_full_flux_vectors'] == sum(r['executed_solves'] for r in rows)
    assert parity['counts_per_budget'] == {str(k):dict(v) for k,v in counts_by_budget.items()}
    assert len(published['rows']) == 48
    for row in rows:
        matches = [r for r in published['rows'] if (r['block'],r['budget'],r['arm']) == (row['block'],row['budget'],row['arm'])]
        assert len(matches) == 1
        for key,value in row.items():
            assert matches[0][key] == value, (row['arm'],row['budget'],key)
    arms = [a['framework']+'__'+a['strategy'] for a in policy['arms']]
    metrics = ['first_use_s','internal_job_s','construction_s','construction_fraction_of_firstuse','later_two_conditions_s','peak_rss_mib']
    ratios = []
    for budget in policy['budgets']:
        cells = {}
        for arm in arms:
            group = [r for r in rows if r['budget'] == budget and r['arm'] == arm]
            assert len(group) == 3
            cells[arm] = {key:statistics.median(r[key] for r in group) for key in metrics}
            for metric in metrics:
                vals = [r[metric] for r in group]
                expected = {'median':statistics.median(vals),'minimum':min(vals),'maximum':max(vals)}
                assert published['by_budget_arm'][str(budget)][arm][metric] == expected
        cobra = min(['cobra__cache','cobra__union'],key=lambda a:cells[a]['first_use_s'])
        strata = min(['strata__cache','strata__union'],key=lambda a:cells[a]['first_use_s'])
        for block in range(3):
            c = next(r for r in rows if r['budget']==budget and r['block']==block and r['arm']==cobra)
            t = next(r for r in rows if r['budget']==budget and r['block']==block and r['arm']==strata)
            expected = {'budget':budget,'block':block,'best_cobra_arm_by_cell_median':cobra,
                        'best_strata_arm_by_cell_median':strata,'best_cobra_over_best_strata':c['first_use_s']/t['first_use_s'],
                        'absolute_seconds_saved':c['first_use_s']-t['first_use_s']}
            assert expected in published['paired_best_framework_ratios']
        c,t = cells[cobra]['first_use_s'],cells[strata]['first_use_s']
        ratios.append({'budget':budget,'faster_COBRApy_strategy_by_median':cobra,'faster_STRATA_strategy_by_median':strata,
                       'COBRApy_over_STRATA_ratio_of_medians':c/t,'STRATA_reduction_percent':100*(1-t/c),
                       'seconds_saved_by_medians':c-t,'median_first_use_seconds_all_four':{a:cells[a]['first_use_s'] for a in arms}})
    receipt = {'schema_version':1,'created_utc':datetime.now(timezone.utc).isoformat(),'status':'passed',
        'scope':'Independent original-MAT/CRC and literal-diet reconstruction; replay every saved full flux; compare complete scalar/status grids across all four arms, budgets and blocks; independently reconstruct timing/count/summary statistics. No experiment producer or analyzer imports, no solver.',
        'new_solver_calls':0,'source_models':100,'requested_member_conditions':300,
        'distinct_source_member_conditions':sum(len({v[2] for v in p['conditions'].values()}) for p in problems.values()),
        'full_trials':48,'all_four_arms_including_STRATA_union_checked':True,
        'replayed_unique_full_flux_vectors':sum(r['executed_solves'] for r in rows),
        'all_requested_answers':sum(r['requested_answers'] for r in rows),
        'maximum_errors':dict(maxima),'counts_per_budget':{str(k):dict(v) for k,v in counts_by_budget.items()},
        'nonmemoized_record_profile_readbacks_checked':profiles_checked,
        'global_source_model_condition_query_identities':len(global_outcomes),
        'recomputed_framework_comparisons':ratios,'raw_results':raw_hashes,
        'bound_files_sha256':{
            **policy['script_sha256'],
            **{e['path']:e['sha256'] for e in policy['source_files']},
            **{e['canonical_path']:e['canonical_sha256'] for e in entries.values()},
            **{registry[n]['original_path']:registry[n]['sha256'] for n in entries},
            **{str(p.relative_to(ROOT)):sha(p) for p in [policy_path,CFG/'review_gate.json',
                preflight_path,note_path,_in_archive(ROOT, policy['source_registry']),manifest_path,summary_path,
                parity_path,Path(__file__),ROOT/'scripts/strata/cohort/query_budget_review.py']}},
        'summary':{'path':str(summary_path.relative_to(ROOT)),'sha256':sha(summary_path)},
        'limits':['Three technical blocks on one host are not biological replicates or universal performance guarantees.',
                  'Four-arm median strategy selection is descriptive; all raw cells are retained. No native-file arm was rerun.',
                  'Recorded construction is joint framework loading/formulation/native construction, not a fabricated elementary-operation split.',
                  'Inherited historical confirmation_scope/memory/checkpoint prose is clarified by the bound interpretation note; actual execution is derived from the fresh three-block48-job schedule.',
                  'Input/native gate status and profile readbacks are saved receipts; full source feasibility is independently replayed. No fresh FVA/optimization proof is generated.',
                  'Global outcomes include unavailable endpoints, nonpositive-growth skips, exact-state memoization, zero and bound-capped optima.']}
    destination = ROOT/'results/strata/cohort/cohort_independent_review.json'
    assert not destination.exists(),'Do not overwrite a completed independent review'
    destination.write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':'passed','receipt':str(destination.relative_to(ROOT)),'sha256':sha(destination),
                      'vectors':receipt['replayed_unique_full_flux_vectors'],'maximum_errors':dict(maxima),
                      'framework_comparisons':ratios},indent=2),flush=True)


if __name__ == '__main__':
    import argparse as _argparse
    _p = _argparse.ArgumentParser(description=__doc__, formatter_class=_argparse.RawDescriptionHelpFormatter)
    _p.parse_args()
    review()
