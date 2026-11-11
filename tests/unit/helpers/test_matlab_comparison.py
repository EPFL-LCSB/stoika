"""Unit tests for the MATLAB-comparison helpers."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.helpers.matlab_comparison import (
    MatlabComparisonResult,
    compare_lumped_reactions,
    compare_metabolite_sets,
    compare_model_outputs,
    compare_reaction_sets,
    load_matlab_reference,
)


# --- compare_reaction_sets ----------------------------------------------------


def test_reaction_sets_identical_jaccard_one():
    result = compare_reaction_sets({"A", "B", "C"}, {"A", "B", "C"})
    assert result.jaccard_reactions == pytest.approx(1.0)
    assert result.only_in_python == {"reactions": set()}
    assert result.only_in_matlab == {"reactions": set()}
    assert result.in_both == {"reactions": {"A", "B", "C"}}
    assert result.python_count == {"reactions": 3}
    assert result.matlab_count == {"reactions": 3}


def test_reaction_sets_disjoint_jaccard_zero():
    result = compare_reaction_sets({"A", "B"}, {"C", "D"})
    assert result.jaccard_reactions == pytest.approx(0.0)
    assert result.only_in_python["reactions"] == {"A", "B"}
    assert result.only_in_matlab["reactions"] == {"C", "D"}


def test_reaction_sets_partial_overlap():
    # |intersection| = 2 ({B, C}), |union| = 4 ({A, B, C, D})
    result = compare_reaction_sets({"A", "B", "C"}, {"B", "C", "D"})
    assert result.jaccard_reactions == pytest.approx(0.5)
    assert result.in_both["reactions"] == {"B", "C"}


def test_reaction_sets_both_empty_yields_none():
    result = compare_reaction_sets(set(), set())
    assert result.jaccard_reactions is None
    assert result.python_count == {"reactions": 0}
    assert result.matlab_count == {"reactions": 0}


def test_reaction_sets_accepts_iterables_not_just_sets():
    # Lists with duplicates collapse to sets internally.
    result = compare_reaction_sets(["A", "A", "B"], ("B", "C"))
    assert result.python_count == {"reactions": 2}
    assert result.matlab_count == {"reactions": 2}
    assert result.jaccard_reactions == pytest.approx(1 / 3)


# --- compare_metabolite_sets --------------------------------------------------


def test_metabolite_sets_basic():
    result = compare_metabolite_sets({"glc_c", "g6p_c"}, {"g6p_c", "f6p_c"})
    assert result.jaccard_metabolites == pytest.approx(1 / 3)
    assert result.only_in_python["metabolites"] == {"glc_c"}
    assert result.only_in_matlab["metabolites"] == {"f6p_c"}


# --- compare_model_outputs ----------------------------------------------------


def test_model_outputs_combined():
    result = compare_model_outputs(
        python_reactions={"A", "B"},
        matlab_reactions={"A"},
        python_metabolites={"x", "y"},
        matlab_metabolites={"x", "y", "z"},
    )
    assert result.jaccard_reactions == pytest.approx(0.5)
    assert result.jaccard_metabolites == pytest.approx(2 / 3)
    assert result.in_both["reactions"] == {"A"}
    assert result.only_in_python["reactions"] == {"B"}
    assert result.only_in_matlab["metabolites"] == {"z"}


# --- compare_lumped_reactions -------------------------------------------------


def test_lumped_reactions_match_on_overall_stoichiometry():
    """Two lumps with the same net stoichiometry but different IDs and
    different constituent reactions must match."""
    python = [
        {
            "id": "py_lump_1",
            "stoichiometry": {"r5p_c": -1, "his__L_c": 1, "atp_c": -8, "adp_c": 8},
            "subnetwork_reactions": ["PRPPS", "ATPPRT", "PRAIS"],
        }
    ]
    matlab = [
        {
            "id": "mat_lump_HIS_alt_3",
            "stoichiometry": {"r5p_c": -1, "his__L_c": 1, "atp_c": -8, "adp_c": 8},
            "subnetwork_reactions": ["ALTERNATIVE_REACTIONS_DIFFER"],
        }
    ]
    result = compare_lumped_reactions(python, matlab)
    assert result.in_both["lumped_reactions"] == {"py_lump_1"}
    assert result.only_in_python["lumped_reactions"] == set()
    assert result.only_in_matlab["lumped_reactions"] == set()
    # Note recorded with Jaccard.
    assert any("Jaccard" in n for n in result.notes)


def test_lumped_reactions_distinct_stoichiometry_diverges():
    python = [{"id": "p1", "stoichiometry": {"a": -1, "b": 1}}]
    matlab = [{"id": "m1", "stoichiometry": {"a": -1, "c": 1}}]
    result = compare_lumped_reactions(python, matlab)
    assert result.in_both["lumped_reactions"] == set()
    assert result.only_in_python["lumped_reactions"] == {"p1"}
    assert result.only_in_matlab["lumped_reactions"] == {"m1"}


def test_lumped_reactions_zero_coefficients_stripped():
    """A zero coefficient on one side and an absent entry on the other must
    canonicalise to the same key."""
    python = [{"id": "p1", "stoichiometry": {"a": -1, "b": 1, "noise": 0.0}}]
    matlab = [{"id": "m1", "stoichiometry": {"a": -1, "b": 1}}]
    result = compare_lumped_reactions(python, matlab)
    assert result.in_both["lumped_reactions"] == {"p1"}


def test_lumped_reactions_floating_point_tolerance():
    """Stoichiometry coefficients within 1e-7 of each other should match."""
    python = [{"id": "p1", "stoichiometry": {"a": -1.0000001, "b": 1.0}}]
    matlab = [{"id": "m1", "stoichiometry": {"a": -1.0, "b": 1.0}}]
    result = compare_lumped_reactions(python, matlab)
    assert result.in_both["lumped_reactions"] == {"p1"}


def test_lumped_reactions_dict_order_irrelevant():
    python = [{"id": "p1", "stoichiometry": {"a": -1, "b": 1, "c": 2}}]
    matlab = [{"id": "m1", "stoichiometry": {"c": 2, "a": -1, "b": 1}}]
    result = compare_lumped_reactions(python, matlab)
    assert result.in_both["lumped_reactions"] == {"p1"}


def test_lumped_reactions_partial_overlap():
    python = [
        {"id": "p_shared", "stoichiometry": {"a": -1, "b": 1}},
        {"id": "p_only", "stoichiometry": {"x": -1, "y": 1}},
    ]
    matlab = [
        {"id": "m_shared", "stoichiometry": {"a": -1, "b": 1}},
        {"id": "m_only", "stoichiometry": {"u": -1, "v": 1}},
    ]
    result = compare_lumped_reactions(python, matlab)
    assert result.in_both["lumped_reactions"] == {"p_shared"}
    assert result.only_in_python["lumped_reactions"] == {"p_only"}
    assert result.only_in_matlab["lumped_reactions"] == {"m_only"}
    assert result.python_count == {"lumped_reactions": 2}
    assert result.matlab_count == {"lumped_reactions": 2}


# --- summary() ----------------------------------------------------------------


def test_summary_includes_reaction_jaccard_when_present():
    result = compare_reaction_sets({"A", "B"}, {"B", "C"})
    summary = result.summary()
    assert "MATLAB comparison" in summary
    assert "reactions" in summary
    assert "Jaccard" in summary


def test_summary_omits_metabolites_section_when_not_compared():
    result = compare_reaction_sets({"A"}, {"A"})
    summary = result.summary()
    assert "metabolites" not in summary


def test_summary_renders_lumped_reactions_note():
    python = [{"id": "p1", "stoichiometry": {"a": -1, "b": 1}}]
    matlab = [{"id": "m1", "stoichiometry": {"a": -1, "b": 1}}]
    result = compare_lumped_reactions(python, matlab)
    summary = result.summary()
    assert "Jaccard" in summary


# --- load_matlab_reference ----------------------------------------------------


def test_load_matlab_reference_roundtrip(tmp_path: Path):
    payload = {
        "matlab_workflow": "redGEM",
        "matlab_version": "deadbeef",
        "matlab_run_at": "2026-05-17T00:00:00Z",
        "model": "iML1515",
        "config": {"depth": 1},
        "output": {"reactions": ["A", "B"], "metabolites": ["x"], "lumped_reactions": []},
    }
    path = tmp_path / "ref.json"
    path.write_text(json.dumps(payload))
    loaded = load_matlab_reference(path)
    assert loaded == payload
    assert loaded["output"]["reactions"] == ["A", "B"]


def test_load_matlab_reference_accepts_string_path(tmp_path: Path):
    path = tmp_path / "ref.json"
    path.write_text('{"matlab_workflow": "NIS"}')
    loaded = load_matlab_reference(str(path))
    assert loaded == {"matlab_workflow": "NIS"}


# --- dataclass sanity ---------------------------------------------------------


def test_dataclass_defaults_are_empty_not_shared():
    """Mutable defaults must use ``field(default_factory=...)``; verify two
    instances don't share the same dict."""
    a = MatlabComparisonResult()
    b = MatlabComparisonResult()
    a.notes.append("a-note")
    a.only_in_python["reactions"] = {"X"}
    assert b.notes == []
    assert b.only_in_python == {}
