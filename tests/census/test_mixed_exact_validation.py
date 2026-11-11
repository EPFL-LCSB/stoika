"""Scientific boundary checks without loading or calling an optimisation engine."""
import sys
from pathlib import Path
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/census'))
from census_mixed_exact import audit_point, prepare
from census_lpx_union import program
from census_rational_smt_reduced import fold
from census_rational_smt import rat


def data():
    return {'name': 'indicator', 'variables': [
        {'name': 'R', 'lb': -10., 'ub': 10., 'type': 'continuous'},
        {'name': 'b', 'lb': 0., 'ub': 1., 'type': 'binary'}], 'constraints': [],
        'indicators': [{'name': 'reverse_only', 'binary_variable': 'b', 'active_value': 1,
                        'expression': {'R': 1.}, 'sense': '<=', 'rhs': -1.}]}


def evaluate(t, point, active):
    op = t[0]
    if op == 'num': return Fraction(t[1], t[2])
    if op == 'truth': return t[1]
    if op == 'var': return point[t[1]]
    if op == 'boolvar': return active[t[1]]
    a = [evaluate(x, point, active) for x in t[1:]]
    if op == 'add': return sum(a)
    if op == 'mul': return a[0] * a[1]
    if op in {'eq', 'iff'}: return a[0] == a[1]
    if op == 'le': return a[0] <= a[1]
    if op == 'ge': return a[0] >= a[1]
    if op == 'or': return any(a)
    if op == 'not': return not a[0]
    if op == 'ite': return a[1] if a[0] else a[2]
    raise ValueError(op)


def test_truth_and_original_audit_agree_at_activity_and_indicator_boundaries():
    d, eps = data(), 1e-7
    spec = prepare(d, ['R'], eps, ceiling=1)
    for b in [Fraction(0), Fraction(1, 2), Fraction(1)]:
        for r in [Fraction(-11), Fraction(-1), -rat(eps), -rat(eps)/2,
                  Fraction(0), rat(eps)/2, rat(eps), Fraction(1), Fraction(11)]:
            x = {'R': r, 'b': b}
            permitted = all(evaluate(t, x, {'R': bool(r)}) for t in spec['assertions'])
            checked = audit_point(d, {j: str(v) for j, v in x.items()}, ['R'], eps, ceiling=1)
            assert permitted == checked['valid']


def test_inactive_indicator_and_incomplete_point_are_distinguished():
    d = data()
    assert audit_point(d, {'R': '1', 'b': '0'}, ['R'], 1e-7)['valid']
    assert not audit_point(d, {'R': '1', 'b': '1'}, ['R'], 1e-7)['valid']
    assert not audit_point(d, {'R': '1'}, ['R'], 1e-7)['valid']


def test_lpx_keeps_large_dyadic_constants_as_quoted_rationals():
    text, mapping = program(data(), ['R'], 1e-7, 1)
    eps = rat(1e-7)
    assert f'("{eps.numerator}"/"{eps.denominator}")' in text
    assert mapping['active_names'] == ['R']
    assert ':- not bit(1).' in text
    assert '&sum' in text


def test_guarded_zero_uses_both_bounds_in_the_qualified_asp_encoding():
    text, mapping = program(data(), ['R'], 1e-7, 1)
    assert '&sum { ("1"/"1")*v(0) } >= ("0"/"1") :- not active(0).' in text
    assert '&sum { ("1"/"1")*v(0) } <= ("0"/"1") :- not active(0).' in text
