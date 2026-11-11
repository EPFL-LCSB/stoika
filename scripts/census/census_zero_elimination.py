"""Replayable exact deductions of zero flux from homogeneous balance rows.

This pass does not remove reactions by reachability. A closed circulation with
two undetermined fluxes is deliberately left intact. Every tightened bound is
entailed by a recorded native equality and previously established zeros.
"""
from copy import deepcopy
from census_rational_smt import digest, rat


def derive(data):
    zeros = {v['name'] for v in data['variables'] if v['lb'] == v['ub'] == 0}
    initial = sorted(zeros)
    steps = []
    while True:
        changed = False
        for row in data['constraints']:
            if row['lb'] != 0 or row['ub'] != 0:
                continue
            remaining = [j for j, c in row['expression'].items() if c and j not in zeros]
            if len(remaining) == 1:
                j = remaining[0]
                steps.append({'row': row['name'], 'variable': j})
                zeros.add(j)
                changed = True
        if not changed:
            break
    certificate = {'base_sha256': digest(data), 'initial_zeros': initial, 'steps': steps}
    reduced = replay(data, certificate)
    return reduced, certificate


def replay(data, certificate):
    if certificate['base_sha256'] != digest(data):
        raise ValueError('Changed zero-elimination base')
    variables = {v['name']: v for v in data['variables']}
    rows = {r['name']: r for r in data['constraints']}
    if len(variables) != len(data['variables']) or len(rows) != len(data['constraints']):
        raise ValueError('Non-unique native identities')
    zeros = {j for j, v in variables.items() if v['lb'] == v['ub'] == 0}
    if sorted(zeros) != certificate['initial_zeros']:
        raise ValueError('Incorrect literal zeros')
    for step in certificate['steps']:
        row, j = rows[step['row']], step['variable']
        if j in zeros or row['lb'] is None or row['ub'] is None:
            raise ValueError('Invalid zero deduction')
        if rat(row['lb']) != 0 or rat(row['ub']) != 0 or rat(row['expression'].get(j, 0)) == 0:
            raise ValueError('Deduction is not a homogeneous nonzero equation')
        for other, coefficient in row['expression'].items():
            if other != j and rat(coefficient) and other not in zeros:
                raise ValueError('Undetermined contributor: ' + other)
        v = variables[j]
        if (v['lb'] is not None and rat(v['lb']) > 0) or (v['ub'] is not None and rat(v['ub']) < 0):
            raise ValueError('Forced zero conflicts with a native bound')
        zeros.add(j)
    reduced = deepcopy(data)
    for v in reduced['variables']:
        if v['name'] in zeros:
            v['lb'] = v['ub'] = 0.
    reduced['sha256'] = digest({k: v for k, v in reduced.items() if k != 'sha256'})
    return reduced
