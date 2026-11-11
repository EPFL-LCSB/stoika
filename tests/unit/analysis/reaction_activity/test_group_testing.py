# File: tests/unit/analysis/reaction_activity/test_group_testing.py
"""Unit tests for the pure-python helpers in the Dorfman group-testing module.

The full ``dorfman_group_scan`` path requires Gurobi and a serialized MILP
model file, so it's exercised in integration tests. These unit tests cover
the deterministic parts that don't need a solver.
"""
from __future__ import annotations

import pytest

from stoika.analysis.parsimony.reaction_activity.group_testing import (
    _build_group_flip_constraint_map,
    _classify_all_fixed,
    _partition_into_groups,
)


def test_build_group_flip_constraint_all_witness_zero():
    # Witness all zero → Σ_{r: nu*=0} NU_r ≥ 1 (plain "at least one must flip to 1")
    group = ["R1", "R2", "R3"]
    witness = {"R1": 0, "R2": 0, "R3": 0}
    expr, rhs = _build_group_flip_constraint_map(group, witness)
    assert expr == {"NU_R1": 1.0, "NU_R2": 1.0, "NU_R3": 1.0}
    assert rhs == 1.0  # 1 - N1 = 1 - 0


def test_build_group_flip_constraint_all_witness_one():
    # Witness all one → Σ (1 - NU_r) ≥ 1 ⇔ -Σ NU_r ≥ 1 - N1 = 1 - 3 = -2
    group = ["R1", "R2", "R3"]
    witness = {"R1": 1, "R2": 1, "R3": 1}
    expr, rhs = _build_group_flip_constraint_map(group, witness)
    assert expr == {"NU_R1": -1.0, "NU_R2": -1.0, "NU_R3": -1.0}
    assert rhs == -2.0


def test_build_group_flip_constraint_mixed_witness():
    # Mixed: R1=0, R2=1 → NU_R1 - NU_R2 ≥ 1 - 1 = 0
    # (at least one of: R1 becomes 1, or R2 becomes 0)
    group = ["R1", "R2"]
    witness = {"R1": 0, "R2": 1}
    expr, rhs = _build_group_flip_constraint_map(group, witness)
    assert expr == {"NU_R1": 1.0, "NU_R2": -1.0}
    assert rhs == 0.0


def test_classify_all_fixed_maps_witness_to_classification():
    # witness=1 means reaction is inactive (NU=1), so classification is always_absent.
    # witness=0 means reaction is active (NU=0), so classification is always_present.
    group = ["R_on", "R_off"]
    witness = {"R_on": 0, "R_off": 1}
    result = _classify_all_fixed(group, witness)
    assert dict(result) == {
        "R_on": "always_present",
        "R_off": "always_absent",
    }


def test_partition_into_groups_even():
    out = _partition_into_groups(["a", "b", "c", "d"], group_size=2)
    assert out == [["a", "b"], ["c", "d"]]


def test_partition_into_groups_uneven_last_is_shorter():
    out = _partition_into_groups(["a", "b", "c", "d", "e"], group_size=2)
    assert out == [["a", "b"], ["c", "d"], ["e"]]


def test_partition_into_groups_size_one_yields_singletons():
    out = _partition_into_groups(["a", "b", "c"], group_size=1)
    assert out == [["a"], ["b"], ["c"]]


def test_partition_into_groups_invalid_size():
    with pytest.raises(ValueError):
        _partition_into_groups(["a"], group_size=0)


def test_partition_into_groups_empty_input():
    assert _partition_into_groups([], group_size=4) == []
