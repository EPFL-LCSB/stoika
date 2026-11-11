#!/usr/bin/env python
"""Reanalyse exact participation evidence with the Python standard library only."""
from collections import Counter
from copy import deepcopy
from fractions import Fraction
import csv
import gzip
import hashlib
import json
from pathlib import Path

import census_rational_smt as plain
import census_rational_smt_reduced as reduced
from census_smt_translation_audit import audit as audit_translation
from census_zero_elimination import replay
from census_participation_bounds import lost_participants

REPO = Path(__file__).resolve().parents[2]


def census_folder(name):
    """The folder under results/census/ of a phase named as the records name it
    (recorded_names.json); any other name is returned unchanged."""
    import json
    import os
    spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'recorded_names.json')
    with open(spec, encoding="utf-8") as handle:
        return json.load(handle)["folders"].get(name, name)

OUT = REPO / 'results/census/exact_summary'
SETUP = ['rational_qualification_20261004b', 'rational_proof_diagnostic_20261004b',
         'rational_qualification_v2_20261004b', 'rational_reference_20261004b',
         'rational_reference_v2_20261004b', 'rational_qualification_v3_20261004b',
         'rational_qualification_reduced_20261004b']
BIO = ['exact_biology_20261004b', 'exact_biology_reduced_20261004b']
EXTENSION = 'exact_proof_extension_20261004b'
PHASES = SETUP + BIO + [EXTENSION]


def load(path):
    if path.suffix == '.gz':
        with gzip.open(path, 'rt') as stream: return json.load(stream)
    return json.loads(path.read_text())


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ledger(folder):
    records = [json.loads(line) for line in (folder / 'native_calls.jsonl').read_text().splitlines()]
    counts = Counter(r['event'] for r in records)
    reserved = {r['call_id'] for r in records if r['event'] == 'reserved'}
    started = {r['call_id'] for r in records if r['event'] == 'started'}
    completed = {r['call_id'] for r in records if r['event'] == 'completed'}
    headers = [r for r in records if r['event'] == 'phase_open']
    kinds = Counter(r['kind'] for r in records if r['event'] == 'reserved')
    status = Counter(r['status'] for r in records if r['event'] == 'completed')
    return {'phase': folder.name, 'calls': len(reserved), 'call_cap': headers[0]['call_cap'],
            'complete': reserved == started == completed and counts['phase_open'] == counts['phase_close'],
            'kinds': dict(kinds), 'statuses': dict(status),
            'runtime_sec_by_stage': {stage: sum(r.get('runtime_sec', 0) for r in records
                                               if r['event'] == 'completed' and r['stage'] == stage)
                                     for stage in sorted({r['stage'] for r in records if r['event'] == 'completed'})}}


def proof_record(folder, result, checked):
    if not checked or not checked['qualified']: return False
    proof = folder / result['proof_file']
    text = proof.read_text()
    reference = '(reference "' + Path(result['smt_file']).name + '" census_ref_normalize)'
    if sha(proof) != checked['proof_sha256'] or reference not in text:
        raise ValueError('Changed proof or query reference')
    output = (folder / checked['log_file']).read_text()
    if not output.strip().endswith('correct') or 'incomplete' in output or checked['returncode'] != 0:
        raise ValueError('Proof check is not complete')
    return True


def check_query(folder, report, data, b=None):
    spec = report['spec']
    backend = reduced if 'equivalent_constant_folding' in spec else plain
    q = spec['query']
    rebuilt = backend.prepare(data, q['counted'], Fraction(q['epsilon']), ceiling=q['ceiling'],
                              unseen=q['unseen'], fixed_support=q['fixed_support'])
    if rebuilt != spec: raise ValueError('Neutral query no longer matches frozen model')
    translations, positives = 0, 0
    for result in [report['first'], report['second']]:
        if not result: continue
        path = folder / result['smt_file']
        if sha(path) != result['smt_sha256'] or result['query_sha256'] != spec['sha256']:
            raise ValueError('Changed exported query')
        audit_translation(spec, path.read_text()); translations += 1
        if result['point'] is not None:
            kwargs = {'ceiling': q['ceiling'], 'unseen': q['unseen'], 'fixed_support': q['fixed_support']}
            audit = plain.audit_point(data, result['point'], q['counted'], Fraction(q['epsilon']), **kwargs)
            if audit != result['audit'] or not audit['valid']: raise ValueError('Invalid exact solver point')
            if b:
                for label in ['original_data', 'untightened_data']:
                    if label in b and not plain.audit_point(b[label], result['point'], q['counted'], Fraction(q['epsilon']), **kwargs)['valid']:
                        raise ValueError('Exact point does not lift to ' + label)
            positives += 1
    negative = False
    if report.get('qualified_negative'):
        if not plain.negative_qualified(report['first'], report['second'], report['proof_check']):
            raise ValueError('Unqualified exclusion was promoted')
        negative = proof_record(folder, report['second'], report['proof_check'])
    return translations, positives, int(negative)


def main():
    errors, changes, ledgers = [], [], []
    translations = positives = negatives = controls = 0
    for phase in PHASES:
        folder = REPO / 'results/census' / census_folder(phase)
        protocol = load(folder / 'protocol.json')
        for name, expected in protocol['source_sha256'].items():
            if not (REPO / name).is_file() or sha(REPO / name) != expected: changes.append(name)
        record = ledger(folder); ledgers.append(record)
        if not record['complete']: errors.append('Incomplete ledger: ' + phase)
        if record['calls'] > record['call_cap']: errors.append('Exceeded call cap: ' + phase)
        for path in sorted(folder.glob('*_query.json')):
            fixture = load(path)
            report_path = folder / (path.name.removesuffix('_query.json') + '.json')
            if not report_path.exists(): continue
            report = load(report_path)
            report['spec'] = fixture['spec']
            if phase in {'rational_qualification_v3_20261004b', 'rational_qualification_reduced_20261004b'}:
                report['qualified_negative'] = fixture['expected'] == 'unsat'
                if not report['qualification_passed']: errors.append('Failed qualified control: ' + str(path))
                controls += 1
            t, p, n = check_query(folder, report, fixture['data'])
            translations += t; positives += p; negatives += n
        if phase.startswith('rational_qualification') and phase in {'rational_qualification_v3_20261004b', 'rational_qualification_reduced_20261004b'}:
            verification = load(folder / 'verification.json')
            if not verification['qualification_passed'] or not verification['weakened_reference_rejected']:
                errors.append('Failed tamper control: ' + phase)
        if phase not in BIO: continue
        plan = protocol['plan']
        for context in plan['contexts']:
            b = load(folder / 'frozen' / (context + '.json.gz'))
            if 'zero_certificate' in b and replay(b['untightened_data'], b['zero_certificate']) != b['data']:
                errors.append('Zero elimination does not replay: ' + context)
            for path in sorted((folder / 'raw').glob(context + '_*.json.gz')):
                report = load(path)
                data = deepcopy(b['data'])
                if report['key'].endswith('_substrate_free'):
                    for v in data['variables']:
                        if v['name'].startswith('EX_') and v['name'] not in {'EX_h_e', 'EX_h2o_e'}:
                            v['lb'] = max(0., v['lb'] or 0.)
                    data['sha256'] = plain.digest({k: v for k, v in data.items() if k != 'sha256'})
                t, p, n = check_query(folder, report, data, b)
                translations += t; positives += p; negatives += n
            mpath = folder / (context + '_minimum.json')
            if mpath.exists():
                m = load(mpath); low, high = 0, None
                for query in m['queries']:
                    r = load(REPO / query['raw_file'])
                    c = r['spec']['query']['ceiling']
                    if r['qualified_negative']: low = max(low, c + 1)
                    if r['positives']:
                        h = min(len(p['support']) for p in r['positives'])
                        high = h if high is None else min(high, h)
                if (low, high, low == high) != (m['lower'], m['upper'], m['closed']):
                    errors.append('Minimum bracket does not replay: ' + str(mpath))

    extension_folder = REPO / 'results/census' / census_folder(EXTENSION)
    extensions = {}
    for path in sorted(extension_folder.glob('*.json')):
        e = load(path)
        if 'original_raw_file' not in e: continue
        original = load(REPO / e['original_raw_file'])
        if e['query_sha256'] != original['spec']['sha256']: raise ValueError('Extension query changed')
        if e['qualified_negative']:
            if not plain.negative_qualified(original['first'], original['second'], e['proof_check']):
                raise ValueError('Extension lacks dual exact decisions')
            proof_record(extension_folder, original['second'], e['proof_check'])
            if sha(extension_folder / original['second']['smt_file']) != original['second']['smt_sha256']:
                raise ValueError('Copied reference query changed')
            negatives += 1
        extensions[e['key']] = e
    folder = REPO / 'results/census/exact_biology_reduced'
    plan = load(folder / 'protocol.json')['plan']
    minima, targets, energy, query_table = [], [], [], []
    for context in plan['contexts']:
        b = load(folder / 'frozen' / (context + '.json.gz'))
        m = load(folder / (context + '_minimum.json'))
        interpreted_lower, interpreted_upper = m['lower'], m['upper']
        for e in extensions.values():
            original = load(REPO / e['original_raw_file'])
            if original['context'] == context and '_min_C' in e['key'] and e['qualified_negative']:
                interpreted_lower = max(interpreted_lower, original['spec']['query']['ceiling'] + 1)
        for path in (folder / 'raw').glob(context + '_*.json.gz'):
            original = load(path)
            if original['spec']['query']['counted'] == sorted(b['counted']):
                for positive in original['positives']: interpreted_upper = min(interpreted_upper, len(positive['support']))
        if interpreted_lower > interpreted_upper: raise ValueError('Interpreted minimum is contradicted')
        minima.append({'context': context, 'lower': interpreted_lower, 'upper': interpreted_upper,
                       'closed': interpreted_lower == interpreted_upper, 'original_phase_bracket': [m['lower'], m['upper']],
                       'candidate_size': len(b['pool']), 'counted_size': len(b['counted']),
                       'native_rows': len(b['data']['constraints']), 'native_variables': len(b['data']['variables']),
                       'zero_deductions': len(b['zero_certificate']['steps'])})
        for c in plan['absolute_ceilings']:
            path = folder / f'{context}_C{c}.json'
            if not path.exists(): raise ValueError('Declared union target not attempted: ' + str(path))
            r = load(path)
            seen = set(r['initial_seen'])
            for p in r['witnesses']:
                a = plain.audit_point(b['untightened_data'], p['point'], b['counted'], plan['epsilon'], ceiling=c)
                if not a['valid'] or a['support'] != p['support']: raise ValueError('Invalid union witness')
            initial_union = set().union(*(set(p['support']) for p in r['witnesses']
                                         if set(p['support']) <= seen)) if seen else set()
            if initial_union != seen: raise ValueError('Initial union lacks complete witnesses')
            variables = {v['name']: v for v in b['data']['variables']}
            possible = {j for j in b['counted'] if
                (variables[j]['ub'] is None or plain.rat(variables[j]['ub']) >= plain.rat(plan['epsilon'])) or
                (variables[j]['lb'] is None or plain.rat(variables[j]['lb']) <= -plain.rat(plan['epsilon']))}
            last = None
            for query in r['queries']:
                last = load(REPO / query['raw_file'])
                # Every query is tied to the unchanged target ceiling and the
                # analytically admissible original outer pool at that step.
                variables = {v['name']: v for v in b['data']['variables']}
                possible = {j for j in b['counted'] if
                    (variables[j]['ub'] is None or plain.rat(variables[j]['ub']) >= plain.rat(plan['epsilon'])) or
                    (variables[j]['lb'] is None or plain.rat(variables[j]['lb']) <= -plain.rat(plan['epsilon']))}
                if last['spec']['query']['ceiling'] != c or last['spec']['query']['unseen'] != sorted(possible - seen):
                    raise ValueError('Unseen query changed the target')
                for p in last['positives']: seen |= set(p['support'])
            if sorted(seen) != r['a_minus']: raise ValueError('Inner union does not replay')
            if r.get('empty_family'):
                if c >= m['lower'] or r['a_minus'] or r['a_plus']: raise ValueError('Unsupported empty family')
            elif r['union_closed'] and not (last and last['qualified_negative']):
                if seen != possible: raise ValueError('Unsupported union closure')
            elif not r['union_closed'] and set(r['a_plus']) != possible:
                raise ValueError('Open outer union discarded candidates')
            if r['union_closed'] and r['a_minus'] != r['a_plus']: raise ValueError('Closed bounds differ')
            promoted = bool(last and last['key'] in extensions and extensions[last['key']]['qualified_negative'])
            closed = r['union_closed'] or promoted
            outer = set(r['a_minus']) if closed else set(r['a_plus'])
            targets.append({'context': context, 'absolute_ceiling': c, 'inner_size': len(r['a_minus']),
                            'outer_size': len(outer), 'closed': closed, 'original_union_closed': r['union_closed'],
                            'closure_basis': 'Extended check of unchanged saved refutation' if promoted else 'Original exact phase evidence',
                            'empty_family': r.get('empty_family', False), 'queries': len(r['queries']),
                            'participants': r['a_minus'], 'unresolved': sorted(outer - set(r['a_minus']))})
        e = load(folder / 'raw' / (context + '_substrate_free.json.gz'))
        energy.append({'context': context, 'exact_infeasible': e['qualified_negative'],
                       'exact_feasible': bool(e['positives']), 'key': e['key']})
    for phase in BIO:
        p = REPO / 'results/census' / census_folder(phase)
        for path in sorted((p / 'raw').glob('*.json.gz')):
            r = load(path)
            query_table.append({'phase': phase, 'key': r['key'], 'ceiling': r['spec']['query']['ceiling'],
                'first_status': r['first']['status'], 'second_status': r['second']['status'] if r['second'] else '',
                'positive_points': len(r['positives']), 'qualified_negative': r['qualified_negative'],
                'solver_sec': sum(s['native_sec'] for s in [r['first'], r['second']] if s),
                'preserved_solver_sec': 0.,
                'native_limit_overruns': sum(s['native_sec'] > 30.5 for s in [r['first'], r['second']] if s),
                'solver_and_export_wall_sec': sum(s['wall_sec'] for s in [r['first'], r['second']] if s),
                'total_recorded_query_wall_sec': sum(s['wall_sec'] for s in [r['first'], r['second']] if s) +
                    (r['proof_check']['wall_sec'] if r['proof_check'] else 0.),
                'checker_sec': r['proof_check']['wall_sec'] if r['proof_check'] else 0.,
                'proof_bytes': (p / r['second']['proof_file']).stat().st_size if r['second'] and r['second']['proof_file'] else 0})
    for e in extensions.values():
        original = load(REPO / e['original_raw_file'])
        query_table.append({'phase': EXTENSION, 'key': e['key'], 'ceiling': original['spec']['query']['ceiling'],
            'first_status': 'preserved UNSAT', 'second_status': 'preserved UNSAT', 'positive_points': 0,
            'qualified_negative': e['qualified_negative'], 'solver_sec': 0.,
            'preserved_solver_sec': sum(r['native_sec'] for r in [original['first'], original['second']]), 'native_limit_overruns': 0, 'solver_and_export_wall_sec': 0.,
            'total_recorded_query_wall_sec': e['proof_check']['wall_sec'], 'checker_sec': e['proof_check']['wall_sec'],
            'proof_bytes': (extension_folder / original['second']['proof_file']).stat().st_size})
    pairs, difference_bounds = [], []
    native_base, blocked_base = [load(folder / 'frozen' / (context + '.json.gz'))['untightened_data']
                                 for context in plan['contexts']]
    if native_base['constraints'] != blocked_base['constraints']: raise ValueError('Contexts change native rows')
    nv, bv = [{v['name']: v for v in d['variables']} for d in [native_base, blocked_base]]
    differences = [j for j in nv if nv[j] != bv[j]]
    if differences != ['GLCDpp'] or bv['GLCDpp']['lb'] != 0 or bv['GLCDpp']['ub'] != 0:
        raise ValueError('Availability comparison changed more than GLCDpp')
    for c in plan['absolute_ceilings']:
        n, g = [next(t for t in targets if t['context'] == context and t['absolute_ceiling'] == c)
                for context in plan['contexts']]
        lost = lost_participants(n['participants'], set(n['participants']) | set(n['unresolved']),
                                 g['participants'], set(g['participants']) | set(g['unresolved']))
        certain_lost, possible_lost = lost['inner'], lost['outer']
        if not set(certain_lost) <= set(possible_lost): raise ValueError('Invalid availability difference bounds')
        difference_bounds.append({'absolute_ceiling': c, 'lost_inner_size': len(certain_lost),
            'lost_outer_size': len(possible_lost), 'certain_lost': certain_lost, 'possible_lost': possible_lost,
            'exact': certain_lost == possible_lost})
        if n['closed'] and g['closed']:
            if not set(g['participants']) <= set(n['participants']): raise ValueError('Nested-family unions contradict')
            pairs.append({'absolute_ceiling': c, 'native_only': sorted(set(n['participants']) - set(g['participants'])),
                          'shared': g['participants'], 'both_closed': True})
    thresholds = []
    for context in plan['contexts']:
        for lo, hi in [(10, 11), (15, 16)]:
            lower, upper = [next(t for t in targets if t['context'] == context and t['absolute_ceiling'] == c)
                            for c in [lo, hi]]
            newly_admissible = set(upper['participants']) - (set(lower['participants']) | set(lower['unresolved']))
            upper_report = load(folder / f'{context}_C{hi}.json')
            for j in sorted(newly_admissible):
                witness = next(w for w in upper_report['witnesses'] if j in w['support'])
                if len(witness['support']) != hi: raise ValueError('Threshold witness contradicts lower exclusion')
                thresholds.append({'context': context, 'reaction': j, 'minimum_participation_ceiling': hi,
                    'excluded_through_ceiling': lo, 'witness_query_sha256': witness['query_sha256'],
                    'witness_point_sha256': plain.digest(witness['point'])})
    parent = REPO / 'results/census/participation_followup/summary.json'
    failed_setup = [phase for phase in SETUP if phase in {'rational_qualification_20261004b',
        'rational_proof_diagnostic_20261004b', 'rational_qualification_v2_20261004b', 'rational_reference_20261004b'}]
    summary = {'qualification_passed': not errors and not changes, 'errors': errors, 'source_changes': sorted(set(changes)),
        'parent_summary_sha256': sha(parent), 'ledgers': ledgers, 'native_calls': sum(r['calls'] for r in ledgers),
        'setup_calls': sum(r['calls'] for r in ledgers if r['phase'] in SETUP),
        'biological_calls': sum(r['calls'] for r in ledgers if r['phase'] in BIO + [EXTENSION]),
        'qualified_controls': controls, 'known_failed_setup_phases': failed_setup,
        'exported_smt_queries_independently_checked': translations, 'exact_solver_points_checked': positives,
        'checked_negative_queries': negatives, 'minima': minima, 'targets': targets, 'energy_controls': energy,
        'minimum_participation_ceiling_certificates': thresholds, 'closed_context_differences': pairs, 'context_difference_bounds': difference_bounds, 'query_costs': query_table, 'requested_solver_limit_sec': 30,
        'native_limit_overruns': sum(q['native_limit_overruns'] for q in query_table),
        'extended_proof_checks': list(extensions.values()),
        'scope': 'Exact binary-rational curated ATP family only; externally checked refutations relative to pinned CPC rules. No exhaustive support enumeration, no unrestricted genome or physiological claim.',
        'solver_library_required_for_reanalysis': False}
    save(OUT / 'summary.json', summary)
    with (OUT / 'queries.tsv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(query_table[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(query_table)
    print(json.dumps({k: summary[k] for k in ['qualification_passed', 'errors', 'source_changes', 'native_calls',
        'exported_smt_queries_independently_checked', 'minima', 'energy_controls']}, indent=2))
    if not summary['qualification_passed']: raise RuntimeError('Exact study qualification failed')


if __name__ == '__main__': main()
