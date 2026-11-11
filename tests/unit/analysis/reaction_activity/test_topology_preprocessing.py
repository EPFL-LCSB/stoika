# File: tests/unit/analysis/reaction_activity/test_topology_preprocessing.py
"""Unit tests for null-space-based topology preprocessing.

Covers:
- Structurally blocked reactions (dead-end metabolites).
- Enzyme subsets (linear pathways: R1 → R2 → sink).
- Sign canonicalization so that proportional rows with opposite signs
  still fall into the same subset.
- Expansion of representative classifications to all subset members.
"""
from __future__ import annotations

import numpy as np
import pytest

from stoika.analysis.topology import (
    TopologyPreprocessResult,
    _canonicalize_row,
    _group_proportional_rows,
    expand_subset_classifications,
    preprocess_topology,
)
from stoika.core import StoikaMetabolite, StoikaReaction, ThermoModel


# ============================================================================
# Pure-numpy helper tests (no model required)
# ============================================================================


def test_canonicalize_row_zero():
    unit, norm = _canonicalize_row(np.zeros(5))
    assert unit is None
    assert norm == 0.0


def test_canonicalize_row_sign_flip():
    # first significant entry negative → flipped to positive
    row = np.array([-2.0, 0.0, 0.0])
    unit, norm = _canonicalize_row(row)
    assert unit is not None
    assert unit[0] > 0
    assert np.isclose(norm, 2.0)


def test_canonicalize_row_same_direction_two_rows_equal():
    row_a = np.array([1.0, 2.0, 0.0])
    row_b = np.array([-2.0, -4.0, 0.0])  # proportional with c=-2
    ua, _ = _canonicalize_row(row_a)
    ub, _ = _canonicalize_row(row_b)
    # After canonicalization both should be unit vectors pointing the same way
    assert np.allclose(ua, ub, atol=1e-10)


def test_group_proportional_rows_blocked_and_subsets():
    # Four reactions:
    #   row 0 and row 2 are proportional → subset
    #   row 1 is zero → blocked
    #   row 3 is a distinct direction → singleton
    N = np.array(
        [
            [1.0, 2.0],
            [0.0, 0.0],
            [2.0, 4.0],
            [1.0, -1.0],
        ]
    )
    blocked, groups = _group_proportional_rows(N)
    assert blocked == [1]
    # Exactly one multi-member group
    assert len(groups) == 1
    (rep, members), = groups.items()
    assert sorted(members) == [0, 2]
    assert rep in members


def test_group_proportional_rows_sign_opposite_groups_together():
    # Row 0 and row 1 are opposite-sign proportional → still one group
    N = np.array([[1.0, 0.0], [-1.0, 0.0]])
    blocked, groups = _group_proportional_rows(N)
    assert blocked == []
    assert len(groups) == 1
    (_, members), = groups.items()
    assert sorted(members) == [0, 1]


# ============================================================================
# Model-level tests
# ============================================================================


def _make_linear_with_deadend() -> ThermoModel:
    """Small hand-built model.

    Topology::

                      R_dead
                       ↓
            EX_A → A → R1 → B → R2 → C → DM_C
                       ↓
                       D   (no sink — R_dead blocked)

    Stoichiometry (metabolite × reaction):
        EX_A  R1  R2  DM_C  R_dead
      A  +1   -1   0   0    -1
      B   0   +1  -1   0     0
      C   0   0   +1  -1     0
      D   0   0   0   0     +1

    Steady-state kernel: v_R_dead = 0 (blocked), v_EX_A = -v_R1 = -v_R2 = -v_DM_C.
    Hence {EX_A, R1, R2, DM_C} form one enzyme subset; R_dead is blocked.
    """
    model = ThermoModel("topology_test")
    A = StoikaMetabolite("A_c", compartment="c")
    B = StoikaMetabolite("B_c", compartment="c")
    C = StoikaMetabolite("C_c", compartment="c")
    D = StoikaMetabolite("D_c", compartment="c")
    model.add_metabolites([A, B, C, D])

    EX_A = StoikaReaction("EX_A", lower_bound=-10, upper_bound=0)
    EX_A.add_metabolites({A: 1})
    EX_A.thermo = {"is_thermo_calculated": False}

    R1 = StoikaReaction("R1", lower_bound=0, upper_bound=10)
    R1.add_metabolites({A: -1, B: 1})
    R1.thermo = {"is_thermo_calculated": False}

    R2 = StoikaReaction("R2", lower_bound=0, upper_bound=10)
    R2.add_metabolites({B: -1, C: 1})
    R2.thermo = {"is_thermo_calculated": False}

    DM_C = StoikaReaction("DM_C", lower_bound=0, upper_bound=1000)
    DM_C.add_metabolites({C: -1})
    DM_C.thermo = {"is_thermo_calculated": False}

    R_dead = StoikaReaction("R_dead", lower_bound=0, upper_bound=10)
    R_dead.add_metabolites({A: -1, D: 1})
    R_dead.thermo = {"is_thermo_calculated": False}

    model.add_reactions([EX_A, R1, R2, DM_C, R_dead])
    return model


def test_preprocess_topology_identifies_blocked_and_subset():
    model = _make_linear_with_deadend()
    all_ids = ["EX_A", "R1", "R2", "DM_C", "R_dead"]
    result = preprocess_topology(model, all_ids)

    assert isinstance(result, TopologyPreprocessResult)
    assert result.original_count == 5

    # R_dead is the only structurally blocked reaction
    assert result.blocked_reactions == ["R_dead"]

    # The four non-blocked reactions collapse into one enzyme subset
    assert len(result.subsets) == 1
    subset = set(result.subsets[0])
    assert subset == {"EX_A", "R1", "R2", "DM_C"}

    # Scan pool: one representative of the subset (blocked excluded)
    assert len(result.scan_pool_ids) == 1
    rep = result.scan_pool_ids[0]
    assert rep in subset
    assert result.representative_of[rep] == rep

    # Every subset member points to the same representative
    for rid in subset:
        assert result.representative_of[rid] == rep

    # Reduction identity: original = blocked + scan_pool + (subset members − reps)
    folded_extra = sum(len(s) - 1 for s in result.subsets)
    assert (
        len(result.blocked_reactions)
        + len(result.scan_pool_ids)
        + folded_extra
        == result.original_count
    )

    # Reduction ratio: 5 → 1 scan pool = 80% reduction
    assert pytest.approx(result.reduction_ratio, abs=1e-6) == 4 / 5


def test_preprocess_topology_empty_input():
    model = _make_linear_with_deadend()
    result = preprocess_topology(model, [])
    assert result.original_count == 0
    assert result.blocked_reactions == []
    assert result.subsets == []
    assert result.scan_pool_ids == []


def test_preprocess_topology_skips_unknown_ids():
    model = _make_linear_with_deadend()
    result = preprocess_topology(model, ["R1", "NOT_IN_MODEL"])
    # Only R1 is recognized; R1 alone is proportional to the subset but without
    # its partners in the slice it ends up either as a singleton in scan pool
    # or blocked depending on numerics. Either way: not crashed, and no spurious
    # classification for NOT_IN_MODEL.
    all_classified = (
        set(result.blocked_reactions)
        | set(result.scan_pool_ids)
        | {rid for s in result.subsets for rid in s}
    )
    assert "NOT_IN_MODEL" not in all_classified
    # The recorded original_count reflects the input length (not how many
    # matched the model) — that's the documented contract.
    assert result.original_count == 2


def test_expand_subset_classifications_propagates_and_adds_blocked():
    result = TopologyPreprocessResult(
        blocked_reactions=["R_blocked"],
        subsets=[["R_rep", "R_mem1", "R_mem2"]],
        representative_of={
            "R_rep": "R_rep",
            "R_mem1": "R_rep",
            "R_mem2": "R_rep",
        },
        members_of={"R_rep": ["R_rep", "R_mem1", "R_mem2"]},
        scan_pool_ids=["R_rep", "R_singleton"],
        original_count=5,
    )
    rep_class = {
        "R_rep": "optional",
        "R_singleton": "always_present",
    }
    expanded = expand_subset_classifications(rep_class, result)
    assert expanded["R_rep"] == "optional"
    assert expanded["R_mem1"] == "optional"
    assert expanded["R_mem2"] == "optional"
    assert expanded["R_singleton"] == "always_present"
    assert expanded["R_blocked"] == "always_absent"
