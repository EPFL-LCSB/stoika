"""Scope guards for transferring exact metabolic participation evidence."""
from copy import deepcopy
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/census'))
from analyze_maintenance_application import projects


def family():
    return {'counted': ['a', 'b'], 'untightened_data': {
        'variables': [{'name': 'a', 'lb': -10., 'ub': 10., 'type': 'continuous'},
                      {'name': 'b', 'lb': 0., 'ub': 10., 'type': 'continuous'}],
        'constraints': [{'name': 'balance', 'expression': {'a': 1., 'b': -1.}, 'lb': 0., 'ub': 0.}],
        'indicators': []}}


def test_exclusions_transfer_to_smaller_pool_but_not_expanded_pool():
    full = family(); restricted = deepcopy(full)
    restricted['untightened_data']['variables'][1].update(lb=0., ub=0.)
    assert projects(full, restricted)
    assert not projects(restricted, full)


def test_loopless_auxiliaries_can_restrict_the_physical_parent():
    fba = family(); child = deepcopy(fba)
    child['untightened_data']['variables'].append({'name': 'mu', 'lb': None, 'ub': None, 'type': 'continuous'})
    child['untightened_data']['constraints'].append({'name': 'energy', 'expression': {'mu': 1.}, 'lb': None, 'ub': -1.})
    assert projects(fba, child)
    assert not projects(child, fba)


@pytest.mark.parametrize('mutation', ['counted', 'row', 'bound', 'type', 'missing_variable'])
def test_projection_rejects_changed_scientific_target(mutation):
    parent = family(); child = deepcopy(parent)
    if mutation == 'counted':
        child['counted'].remove('b')
    elif mutation == 'row':
        child['untightened_data']['constraints'][0]['expression']['a'] = 2.
    elif mutation == 'bound':
        child['untightened_data']['variables'][0]['lb'] = -11.
    elif mutation == 'type':
        child['untightened_data']['variables'][0]['type'] = 'binary'
    else:
        child['untightened_data']['variables'].pop()
    assert not projects(parent, child)


def test_indicator_cannot_disappear_from_child():
    parent = family()
    parent['untightened_data']['variables'].append({'name': 'on', 'lb': 0., 'ub': 1., 'type': 'binary'})
    parent['untightened_data']['indicators'].append({'name': 'sign', 'binary_variable': 'on',
        'active_value': 1, 'expression': {'a': 1.}, 'sense': '>=', 'rhs': 1.})
    child = deepcopy(parent); child['untightened_data']['indicators'].clear()
    assert not projects(parent, child)


def test_task_tightening_direction_is_explicit():
    maintenance = family(); export = deepcopy(maintenance)
    export['untightened_data']['variables'][1]['lb'] = .1
    assert projects(maintenance, export)
    assert not projects(export, maintenance)
