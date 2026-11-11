"""Semantic checks for exact equivalence, including retained closed cycles."""
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
import sys
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/census'))
from census_rational_smt_reduced import fold, prepare
from census_zero_elimination import derive, replay


def model():
    return {'variables': [{'name': j, 'type': 'continuous', 'lb': 0., 'ub': 0. if j == 'Z' else 10.}
                          for j in ['Z', 'A', 'B', 'C', 'D']], 'indicators': [],
            'constraints': [{'name': 'chain1', 'expression': {'Z': 3., 'A': -2.}, 'lb': 0., 'ub': 0.},
                            {'name': 'chain2', 'expression': {'A': 1., 'B': -1.}, 'lb': 0., 'ub': 0.},
                            {'name': 'cycle', 'expression': {'C': 1., 'D': -1.}, 'lb': 0., 'ub': 0.}]}


def test_chain_deductions_preserve_circulations():
    reduced, cert = derive(model())
    bounds = {v['name']: v['ub'] for v in reduced['variables']}
    assert bounds == {'Z': 0., 'A': 0., 'B': 0., 'C': 10., 'D': 10.}
    assert replay(model(), cert) == reduced


def test_unproved_zero_and_changed_base_are_rejected():
    _, cert = derive(model())
    altered = deepcopy(cert)
    altered['steps'].append({'row': 'cycle', 'variable': 'C'})
    with pytest.raises(ValueError, match='Undetermined'): replay(model(), altered)
    data = model(); data['constraints'][0]['ub'] = 1.
    with pytest.raises(ValueError, match='Changed'): replay(data, cert)


def test_constant_folding_is_exact_and_retains_false_constraints():
    assert fold(['add', ['num', 1, 3], ['num', 1, 6]]) == ['num', 1, 2]
    assert fold(['le', ['num', 1, 3], ['num', 333333, 1000000]]) == ['truth', False]
    reduced, _ = derive(model())
    spec = prepare(reduced, ['A', 'B', 'C', 'D'], Fraction(1, 10), ceiling=1, unseen=['A', 'B'])
    assert ['truth', False] in spec['assertions']
    assert spec['active_names'] == ['C', 'D']
