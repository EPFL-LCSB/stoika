"""Exact participation queries for frozen continuous/binary linear models.

Binary variables are represented by reals constrained to {0,1}; indicators
are implications. This extends the archived FBA formulation without changing
its files. Coefficients retain their exact IEEE binary-rational values.
"""
from copy import deepcopy
from fractions import Fraction

from census_rational_smt import digest, num, rat
from census_rational_smt_reduced import fold, prepare as continuous_prepare


def prepare(data, counted, epsilon, **query):
    if any(v['type'] not in {'continuous', 'binary'} for v in data['variables']):
        raise ValueError('Only continuous and binary base variables are supported')
    continuous = deepcopy(data)
    continuous['indicators'] = []
    for v in continuous['variables']:
        v['type'] = 'continuous'
    spec = continuous_prepare(continuous, counted, epsilon, **query)
    spec.pop('sha256')
    fixed = {j: Fraction(x) for j, x in spec['fixed'].items()}
    def variable(j):
        return num(fixed[j]) if j in fixed else ['var', j]
    def linear(expression):
        terms = [['mul', num(c), variable(j)] for j, c in sorted(expression.items()) if c]
        return ['add', *terms] if terms else num(0)
    additions = []
    binary_names = {v['name'] for v in data['variables'] if v['type'] == 'binary'}
    for j in sorted(binary_names):
        additions.append(['or', ['eq', variable(j), num(0)], ['eq', variable(j), num(1)]])
    for indicator in data.get('indicators', []):
        j = indicator['binary_variable']
        if j not in binary_names or indicator['active_value'] not in {0, 1}:
            raise ValueError('Invalid indicator trigger')
        relation = {'<=': 'le', '>=': 'ge', '==': 'eq', '=': 'eq'}[indicator['sense']]
        additions.append(['or', ['not', ['eq', variable(j), num(indicator['active_value'])]],
                          [relation, linear(indicator['expression']), num(indicator['rhs'])]])
    spec['assertions'] += [t for t in map(fold, additions) if t != ['truth', True]]
    spec['base_sha256'] = digest(data)
    spec['base_binary_names'] = sorted(binary_names)
    spec['base_indicator_count'] = len(data.get('indicators', []))
    spec['encoding'] = 'exact binary-valued reals and guarded linear rows'
    spec['sha256'] = digest(spec)
    return spec


def audit_point(data, point, counted, epsilon, *, ceiling=None, unseen=None, fixed_support=None):
    names = {v['name'] for v in data['variables']}
    if set(point) != names:
        return {'valid': False, 'failures': ['incomplete or extra point coordinates']}
    x = {j: Fraction(value) for j, value in point.items()}
    failures = []
    for v in data['variables']:
        value = x[v['name']]
        if v['type'] not in {'continuous', 'binary'}:
            raise ValueError('Unsupported variable type')
        if v['type'] == 'binary' and value not in {0, 1}:
            failures.append('nonbinary: ' + v['name'])
        for sense, bound in [('lower', v['lb']), ('upper', v['ub'])]:
            if bound is not None and ((sense == 'lower' and value < rat(bound)) or
                                      (sense == 'upper' and value > rat(bound))):
                failures.append(sense + ' bound: ' + v['name'])
    def value(expression):
        return sum((rat(c) * x[j] for j, c in expression.items()), Fraction(0))
    for row in data['constraints']:
        lhs = value(row['expression'])
        if row['lb'] is not None and lhs < rat(row['lb']): failures.append('row lower: ' + row['name'])
        if row['ub'] is not None and lhs > rat(row['ub']): failures.append('row upper: ' + row['name'])
    triggered = 0
    for row in data.get('indicators', []):
        if x[row['binary_variable']] != row['active_value']: continue
        triggered += 1
        lhs, rhs = value(row['expression']), rat(row['rhs'])
        valid = {'<=': lhs <= rhs, '>=': lhs >= rhs, '=': lhs == rhs, '==': lhs == rhs}[row['sense']]
        if not valid: failures.append('indicator: ' + row['name'])
    support = sorted(j for j in counted if x[j])
    if any(abs(x[j]) < rat(epsilon) for j in support): failures.append('active flux below floor')
    if ceiling is not None and len(support) > ceiling: failures.append('cardinality ceiling')
    if unseen is not None and not set(support).intersection(unseen): failures.append('no unseen participant')
    if fixed_support is not None and not set(support) <= set(fixed_support): failures.append('fixed support violation')
    return {'valid': not failures, 'failures': failures, 'support': support,
            'rows_checked': len(data['constraints']), 'variables_checked': len(names),
            'indicators_checked': len(data.get('indicators', [])), 'indicators_triggered': triggered,
            'tolerance': 0, 'coefficient_scope': 'exact binary-rational frozen base'}
