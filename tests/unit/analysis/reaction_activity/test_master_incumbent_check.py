"""
Unit tests for the defensive binary-integrality check at the master MIN
witness acceptance branch.

Background
----------
Gurobi's presolve can substitute a binary variable out of a 1-1-1 equality
constraint (``USE_SUM: NU + FU + BU = 1``) when that binary's coupling
constraints carry no LP signal in the reduced problem. At un-presolve
time the reconstructed value can land at ``-1`` or ``+2`` while the
*presolved* problem is solved at proven optimality. The 2026-05-10
worker 1 investigation observed this pathway on the EAR180x reaction in
the iML1515 M9 yield_090 smoke; the FVA snap-floor change (v8 2026-05-10)
closes that pathway by collapsing sub-activity-threshold reactions out
of the master MILP entirely, but the defensive check guards against the
artefact resurfacing on any future reaction at a future yield/medium.
"""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any

import pytest

from stoika.analysis.parsimony.reaction_activity.persistent_scan import (
    MasterIncumbentRejected,
    _check_master_incumbent_binary_integrality,
)


def _make_thermo_model(reaction_ids: list[str]) -> Any:
    """
    Build a minimal ThermoModel stand-in exposing the ``.reactions``
    attribute the binary-integrality check needs.

    Each reaction exposes ``.id`` and the three Use-variable name
    properties the check iterates over, matching the real ThermoModel
    surface used by ``validate_solution_feasibility``.

    Return type is ``Any`` rather than ``SimpleNamespace`` so the
    test-only stand-in passes mypy as a structural ThermoModel
    substitute at every call site (the helper is intentionally a
    duck-typed mock — `_check_master_incumbent_binary_integrality`
    only iterates ``.reactions`` and reads three string attributes
    per reaction).
    """
    reactions = [
        SimpleNamespace(
            id=rid,
            not_use_variable_name=f"NU_{rid}",
            forward_use_variable_name=f"FU_{rid}",
            backward_use_variable_name=f"BU_{rid}",
        )
        for rid in reaction_ids
    ]
    return SimpleNamespace(reactions=reactions)


class TestBinaryIntegrityCheckHelper:
    """Unit tests for ``_check_master_incumbent_binary_integrality``."""

    def test_clean_incumbent_passes_with_empty_violations(self) -> None:
        thermo_model = _make_thermo_model(["R1", "R2"])
        primals = {
            "NU_R1": 0.0,
            "FU_R1": 1.0,
            "BU_R1": 0.0,
            "NU_R2": 1.0,
            "FU_R2": 0.0,
            "BU_R2": 0.0,
        }
        violations = _check_master_incumbent_binary_integrality(
            primals,
            thermo_model,
            tol=1e-9,
            scan_label="UNIT",
        )
        assert violations == []

    def test_fu_at_negative_one_is_flagged(self) -> None:
        """
        The exact EAR180x signature observed on 2026-05-10:
        FU = -1.0, NU = 1.0, BU = 1.0 — reconstructed from a presolved
        ``FU = 1 - NU - BU`` substitution.
        """
        thermo_model = _make_thermo_model(["EAR180x"])
        primals = {
            "NU_EAR180x": 1.0,
            "FU_EAR180x": -1.0,
            "BU_EAR180x": 1.0,
        }
        violations = _check_master_incumbent_binary_integrality(
            primals,
            thermo_model,
            tol=1e-9,
            scan_label="UNIT",
        )
        assert len(violations) == 1
        assert violations[0]["variable_name"] == "FU_EAR180x"
        assert violations[0]["value"] == pytest.approx(-1.0)
        assert violations[0]["direction"] == "below_zero"
        assert violations[0]["reaction_id"] == "EAR180x"

    def test_binary_above_one_is_flagged(self) -> None:
        thermo_model = _make_thermo_model(["RXN_X"])
        primals = {"NU_RXN_X": 2.0, "FU_RXN_X": 0.0, "BU_RXN_X": 0.0}
        violations = _check_master_incumbent_binary_integrality(
            primals,
            thermo_model,
            tol=1e-9,
            scan_label="UNIT",
        )
        assert len(violations) == 1
        assert violations[0]["direction"] == "above_one"

    def test_within_tolerance_window_passes(self) -> None:
        """Values like 1 + 1e-10 or -1e-10 are accepted at tol=1e-9."""
        thermo_model = _make_thermo_model(["RXN_X"])
        primals = {
            "NU_RXN_X": 1.0 + 1e-10,
            "FU_RXN_X": -1e-10,
            "BU_RXN_X": 0.0,
        }
        violations = _check_master_incumbent_binary_integrality(
            primals,
            thermo_model,
            tol=1e-9,
            scan_label="UNIT",
        )
        assert violations == []

    def test_just_outside_tolerance_is_flagged(self) -> None:
        """Values 10x larger than tolerance trip the check unambiguously."""
        thermo_model = _make_thermo_model(["RXN_X"])
        primals = {
            "NU_RXN_X": 0.0,
            "FU_RXN_X": 1.0 + 1e-8,
            "BU_RXN_X": 0.0,
        }
        violations = _check_master_incumbent_binary_integrality(
            primals,
            thermo_model,
            tol=1e-9,
            scan_label="UNIT",
        )
        assert len(violations) == 1
        assert violations[0]["variable_name"] == "FU_RXN_X"

    def test_missing_primal_is_skipped_not_flagged(self) -> None:
        """
        If a binary isn't in the primals dict (no value reported), the
        check skips it rather than flagging a spurious violation.
        """
        thermo_model = _make_thermo_model(["R1"])
        primals = {"NU_R1": 0.0}  # FU/BU absent
        violations = _check_master_incumbent_binary_integrality(
            primals,
            thermo_model,
            tol=1e-9,
            scan_label="UNIT",
        )
        assert violations == []

    def test_multiple_violations_are_all_reported(self) -> None:
        thermo_model = _make_thermo_model(["R1", "R2"])
        primals = {
            "NU_R1": -0.5,
            "FU_R1": 0.0,
            "BU_R1": 0.0,
            "NU_R2": 0.0,
            "FU_R2": 1.5,
            "BU_R2": 0.0,
        }
        violations = _check_master_incumbent_binary_integrality(
            primals,
            thermo_model,
            tol=1e-9,
            scan_label="UNIT",
        )
        assert len(violations) == 2  # noqa: PLR2004 — two violations expected
        names = {v["variable_name"] for v in violations}
        assert names == {"NU_R1", "FU_R2"}


class TestMasterIncumbentRejectedException:
    """
    The exception class is a thin RuntimeError subclass, but callers
    rely on its name for surfacing-vs-retry decisions.
    """

    def test_is_runtime_error_subclass(self) -> None:
        assert issubclass(MasterIncumbentRejected, RuntimeError)

    def test_message_propagates(self) -> None:
        msg = "FU_X out of [0, 1]: binary fail"
        with pytest.raises(MasterIncumbentRejected, match="binary"):
            raise MasterIncumbentRejected(msg)
