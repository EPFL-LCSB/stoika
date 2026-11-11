"""Brave-reasoning adaptation of the CENSUS active-net-flux family.

Guarded equalities use their two equivalent non-strict inequalities.
This is a clingo-lpx encoding of the declared target, not Meneco/Fluto software.
The callback records actual rational flux assignments as well as cumulative
brave atoms. Every claimed participant needs an independently audited point.
"""
from fractions import Fraction
from census_rational_smt import rat


def program(data, counted, epsilon, ceiling):
    names = sorted(v['name'] for v in data['variables'])
    index = {j: i for i, j in enumerate(names)}
    fixed = {v['name']: rat(v['lb']) for v in data['variables']
             if v['lb'] is not None and v['lb'] == v['ub']}
    active_names = list(sorted(counted))
    def number(value):
        q = rat(value)
        return f'("{q.numerator}"/"{q.denominator}")'
    lines = []
    def constraint(expression, relation, rhs, guard=None):
        if relation == '=' and guard is not None:
            constraint(expression, '>=', rhs, guard)
            constraint(expression, '<=', rhs, guard)
            return
        constant = sum((rat(c) * fixed[j] for j, c in expression.items() if j in fixed), Fraction(0))
        terms = [number(c) + '*v(' + str(index[j]) + ')' for j, c in sorted(expression.items()) if c and j not in fixed]
        bound = rat(rhs) - constant
        if not terms:
            valid = {'=': bound == 0, '<=': 0 <= bound, '>=': 0 >= bound}[relation]
            if not valid: lines.append(':-' + ((' ' + guard) if guard else '') + '.')
            return
        lines.append('&sum { ' + '; '.join(terms) + ' } ' + relation + ' ' + number(bound) +
                     ((' :- ' + guard) if guard else '') + '.')
    for v in data['variables']:
        j = v['name']
        for relation, bound in [('>=', v['lb']), ('<=', v['ub'])]:
            if bound is not None: constraint({j: 1}, relation, bound)
        if v['type'] == 'binary':
            if j in fixed:
                if fixed[j] not in {0, 1}: lines.append(':-.')
            else:
                b = f'bit({index[j]})'
                lines.append('{ ' + b + ' }.')
                constraint({j: 1}, '=', 1, b)
                constraint({j: 1}, '=', 0, 'not ' + b)
        elif v['type'] != 'continuous': raise ValueError('Unsupported base variable type')
    for row in data['constraints']:
        if row['lb'] is not None and row['lb'] == row['ub']:
            constraint(row['expression'], '=', row['lb'])
        else:
            if row['lb'] is not None: constraint(row['expression'], '>=', row['lb'])
            if row['ub'] is not None: constraint(row['expression'], '<=', row['ub'])
    for row in data.get('indicators', []):
        j, target = row['binary_variable'], row['active_value']
        if j in fixed:
            if fixed[j] != target: continue
            guard = None
        else:
            guard = ('' if target else 'not ') + f'bit({index[j]})'
        constraint(row['expression'], '=' if row['sense'] == '==' else row['sense'], row['rhs'], guard)
    for i, j in enumerate(active_names):
        if j in fixed:
            if fixed[j]:
                lines.append(f'active({i}).')
                if abs(fixed[j]) < rat(epsilon): lines.append(':-.')
            continue
        lines += [f'{{ pos({i}); neg({i}) }}.', f':- pos({i}), neg({i}).',
                  f'active({i}) :- pos({i}).', f'active({i}) :- neg({i}).']
        constraint({j: 1}, '>=', epsilon, f'pos({i})')
        constraint({j: 1}, '<=', -rat(epsilon), f'neg({i})')
        constraint({j: 1}, '=', 0, f'not active({i})')
    lines += [f':- #count {{ I : active(I) }} > {ceiling}.', '#show active/1.']
    return '\n'.join(lines) + '\n', {'real_names': names, 'active_names': active_names,
                                     'fixed': {j: str(x) for j, x in fixed.items()}}
