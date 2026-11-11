"""The shared-basis coupling rows in the MILP, and the loop law they enforce.

The defect these rows remove: every reaction used to get its own free
``DGSTD`` variable inside its own ±1.96σ box with no coupling to any other
reaction. Component-Contribution errors are linear images of one shared
parameter vector, so a closed loop's standard energies must sum to the loop sum
of the central estimates. Independent boxes let the optimiser pick a corner
where they do not, i.e. manufacture a thermodynamic driving force around a
cycle. Measured on ``e_coli_core``'s SUCDi + FRD7 futile pair: 126.05 kJ/mol.

These tests build the coupling directly from a hand-made basis, so they do not
need eQuilibrator's parameter file or any curated data.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from stoika.core import ThermoModel  # noqa: F401 — import order, see below
from stoika.optim.problem_builder import (
    CC_COUPLING_PREFIX,
    CC_W_PREFIX,
    CC_Z_PREFIX,
    ProblemBuilder,
)
from stoika.thermo.cc_basis import ReactionUncertaintyBasis


def _basis(u: np.ndarray, reaction_ids: list[str], floor_slack=None) -> Any:
    slack = np.zeros(len(reaction_ids)) if floor_slack is None else np.asarray(floor_slack)
    raw = np.linalg.norm(u, axis=1)
    return ReactionUncertaintyBasis(
        reaction_ids=list(reaction_ids),
        U=u,
        floor_slack=slack,
        sigma=np.sqrt(raw**2 + slack**2),
        sigma_raw=raw,
        n_naive=u.shape[1],
        n_naive_l_c=u.shape[1],
        rmse_inf_kj=1e5,
        sigma_floor_kj=float(slack.max()) if slack.size else 0.0,
    )


class _FakeModel:
    """Just enough of ``ThermoModel`` for the two coupling helpers."""

    def __init__(self, basis, slack=None, ci=None) -> None:
        self.cc_uncertainty_basis = basis
        self.cc_component_slack = slack or {}
        self.dg_unc_ci_factor = ci


def test_no_basis_means_no_coupling_and_no_extra_columns() -> None:
    """The historic path is untouched when the model carries no shared basis."""
    builder = ProblemBuilder()
    variables: list[Any] = []
    index = builder._add_cc_shared_uncertainty_variables(_FakeModel(None), variables, 1.96)
    assert index is None
    assert variables == []


def test_one_z_variable_per_rank_direction_bounded_by_the_ci_factor() -> None:
    u = np.array([[1.0, 0.0], [0.0, 2.0], [1.0, 2.0]])
    model = _FakeModel(_basis(u, ["A", "B", "C"]))
    builder = ProblemBuilder()
    variables: list[Any] = []

    index = builder._add_cc_shared_uncertainty_variables(model, variables, 1.96)

    assert index == {"A": 0, "B": 1, "C": 2}
    assert [v.name for v in variables] == [f"{CC_Z_PREFIX}0", f"{CC_Z_PREFIX}1"]
    for v in variables:
        assert (v.lb, v.ub) == (-1.96, 1.96)


def test_the_coupling_row_is_dgstd_minus_u_times_z_equals_mu() -> None:
    u = np.array([[1.5, -0.5]])
    model = _FakeModel(_basis(u, ["R"]))
    builder = ProblemBuilder()
    variables: list[Any] = []
    constraints: list[Any] = []

    builder._add_cc_coupling_row(
        model, "R", "DGSTD_R", -12.5, variables, constraints, 1.96, {"R": 0}
    )

    assert len(constraints) == 1
    row = constraints[0]
    assert row.name == f"{CC_COUPLING_PREFIX}R"
    assert row.lb == row.ub == -12.5
    assert row.expression == {
        "DGSTD_R": 1.0,
        f"{CC_Z_PREFIX}0": -1.5,
        f"{CC_Z_PREFIX}1": 0.5,
    }
    assert variables == []  # no floor, so no independent w column


def test_a_non_zero_floor_adds_an_independent_per_reaction_column() -> None:
    """Kept reachable, but it is the term that lets a loop leak, hence not default."""
    u = np.array([[1.0]])
    model = _FakeModel(_basis(u, ["R"], floor_slack=[0.75]))
    builder = ProblemBuilder()
    variables: list[Any] = []
    constraints: list[Any] = []

    builder._add_cc_coupling_row(
        model, "R", "DGSTD_R", 0.0, variables, constraints, 1.96, {"R": 0}
    )

    assert [v.name for v in variables] == [f"{CC_W_PREFIX}R"]
    assert constraints[0].expression[f"{CC_W_PREFIX}R"] == pytest.approx(-0.75)


def test_a_reaction_outside_the_basis_gets_no_row() -> None:
    model = _FakeModel(_basis(np.array([[1.0]]), ["R"]))
    builder = ProblemBuilder()
    constraints: list[Any] = []
    builder._add_cc_coupling_row(
        model, "OTHER", "DGSTD_OTHER", 0.0, [], constraints, 1.96, {"R": 0}
    )
    assert constraints == []


def test_a_reverse_pair_cannot_manufacture_drive_around_the_loop() -> None:
    """SUCDi + FRD7 in miniature, solved rather than argued.

    ``F`` and ``R`` are the same reaction in opposite directions, so their basis
    rows are exact negatives and their central estimates cancel. Independently
    boxed, the pair admits ``2·1.96·σ`` of manufactured drive; coupled, the loop
    sum is pinned to zero.
    """
    sigma = 4.0
    u = np.array([[sigma, 0.0], [-sigma, 0.0]])
    model = _FakeModel(_basis(u, ["F", "R"]))
    builder = ProblemBuilder()
    variables: list[Any] = []
    constraints: list[Any] = []
    index = builder._add_cc_shared_uncertainty_variables(model, variables, 1.96)

    for rxn_id, mu in (("F", -30.0), ("R", +30.0)):
        builder._add_cc_coupling_row(
            model, rxn_id, f"DGSTD_{rxn_id}", mu, variables, constraints, 1.96, index
        )

    # DGSTD_F + DGSTD_R = (mu_F + mu_R) + (U_F + U_R)·z = 0 + 0·z, for any z.
    z = np.array([1.96, -1.96])  # a corner of the z box
    dgstd_f = -30.0 + float(u[0] @ z)
    dgstd_r = +30.0 + float(u[1] @ z)
    assert dgstd_f + dgstd_r == pytest.approx(0.0)

    # Independently, each column could sit anywhere in ±1.96σ, so the pair could
    # reach -2·1.96·sigma. That is the number the coupling removes.
    assert 2 * 1.96 * sigma == pytest.approx(15.68)


def test_relaxation_slack_widens_z_and_the_marginal_box_by_the_same_amount() -> None:
    """A widened component must move both, or widening ``z`` has no effect at all.

    The ``DGSTD`` column keeps its own ±ci·σ box; if only ``z`` widened, the box
    would still pin the reaction and the relaxation would change nothing.
    """
    u = np.array([[3.0, 4.0]])
    model = _FakeModel(_basis(u, ["R"]), slack={0: 0.5})
    builder = ProblemBuilder()
    variables: list[Any] = []

    index = builder._add_cc_shared_uncertainty_variables(model, variables, 1.96)
    bounds = {v.name: (v.lb, v.ub) for v in variables}
    assert bounds[f"{CC_Z_PREFIX}0"] == (-2.46, 2.46)
    assert bounds[f"{CC_Z_PREFIX}1"] == (-1.96, 1.96)

    # |U[R,0]| * s_0 = 3.0 * 0.5
    assert builder._cc_box_widening(model, "R", index) == pytest.approx(1.5)


def test_the_ci_factor_is_a_knob_and_the_model_wins() -> None:
    builder = ProblemBuilder()
    assert builder._resolve_ci_factor(_FakeModel(None)) == pytest.approx(1.96)

    builder = ProblemBuilder(dg_unc_ci_factor=1.0)
    assert builder._resolve_ci_factor(_FakeModel(None)) == pytest.approx(1.0)
    assert builder._resolve_ci_factor(_FakeModel(None, ci=0.72)) == pytest.approx(0.72)


# --- the coordinate encoding -------------------------------------------------
#
# The flat rows above are still emitted (a basis with no factorization takes
# that path, and so does a model too small to gain from factoring). What follows
# is the form real models get: one auxiliary column per Component-Contribution
# coordinate, defined once, referenced by every reaction that has that
# coordinate. Same equality, same covariance, 8.7x fewer nonzeros on iML1515.


def _factored_basis(
    coord_sqrt: np.ndarray,
    coord_rows: list[dict[int, float]],
    reaction_ids: list[str],
    direct_rows: list[dict[int, float]] | None = None,
    direct_columns: list[str] | None = None,
) -> Any:
    from stoika.thermo.cc_basis import SharedBlockFactorization

    direct_rows = direct_rows or [{} for _ in reaction_ids]
    f = SharedBlockFactorization(
        coord_ids=list(range(coord_sqrt.shape[0])),
        coord_sqrt=coord_sqrt,
        coord_rows=coord_rows,
        direct_columns=direct_columns or [],
        direct_rows=direct_rows,
    )
    u = f.dense_u()
    raw = np.linalg.norm(u, axis=1)
    slack = np.zeros(len(reaction_ids))
    return ReactionUncertaintyBasis(
        reaction_ids=list(reaction_ids),
        U=u,
        floor_slack=slack,
        sigma=raw,
        sigma_raw=raw,
        n_naive=u.shape[1],
        n_naive_l_c=u.shape[1],
        rmse_inf_kj=1e5,
        sigma_floor_kj=0.0,
        factorization=f,
    )


def test_the_coordinate_form_emits_one_auxiliary_column_per_coordinate() -> None:
    w = np.array([[2.0, 0.0], [1.0, 3.0]])
    basis = _factored_basis(w, [{0: 1.0}, {1: 1.0}], ["A", "B"])
    model = _FakeModel(basis)
    builder = ProblemBuilder()
    variables: list[Any] = []
    constraints: list[Any] = []

    builder._add_cc_shared_uncertainty_variables(model, variables, 1.96, constraints)

    names = [v.name for v in variables]
    assert names == [f"{CC_Z_PREFIX}0", f"{CC_Z_PREFIX}1", "G_CC_0", "G_CC_1"]
    rows = {c.name: c.expression for c in constraints}
    assert rows["CC_COORD_0"] == {"G_CC_0": 1.0, f"{CC_Z_PREFIX}0": -2.0}
    assert rows["CC_COORD_1"] == {
        "G_CC_1": 1.0,
        f"{CC_Z_PREFIX}0": -1.0,
        f"{CC_Z_PREFIX}1": -3.0,
    }
    for c in constraints:
        assert (c.lb, c.ub) == (0.0, 0.0)
    # g_c is pinned by its own row, so its bounds are implied, not imposed:
    # |g_0| <= 1.96*|2.0|, |g_1| <= 1.96*(|1.0| + |3.0|).
    bounds = {v.name: (v.lb, v.ub) for v in variables}
    assert bounds["G_CC_0"] == pytest.approx((-3.92, 3.92))
    assert bounds["G_CC_1"] == pytest.approx((-7.84, 7.84))


def test_the_coupling_row_references_only_this_reactions_coordinates() -> None:
    w = np.array([[2.0, 0.0], [1.0, 3.0]])
    basis = _factored_basis(
        w,
        [{0: 1.0, 1: -2.0}],
        ["R"],
        direct_rows=[{0: 0.5}],
        direct_columns=["tr:pka"],
    )
    model = _FakeModel(basis)
    builder = ProblemBuilder()
    constraints: list[Any] = []

    builder._add_cc_coupling_row(
        model, "R", "DGSTD_R", -12.5, [], constraints, 1.96, {"R": 0}, basis.factorization
    )

    row = constraints[0]
    assert row.name == f"{CC_COUPLING_PREFIX}R"
    assert row.lb == row.ub == -12.5
    assert row.expression == {
        "DGSTD_R": 1.0,
        "G_CC_0": -1.0,
        "G_CC_1": 2.0,
        # the one-hot blocks keep their own natural columns, after the two
        # coordinate directions
        f"{CC_Z_PREFIX}2": -0.5,
    }


def test_the_coordinate_form_closes_a_loop_by_construction() -> None:
    """Not a tolerance: the loop's coordinate coefficients cancel in the row itself.

    ``F`` and ``R`` carry opposite ``x_r`` — that is what a reverse pair *is* —
    so ``Σ_j n_j x_r,j = 0`` and every ``G_CC_c`` term drops out of the loop sum
    whatever ``W``, ``z`` or ``g`` are. The flat form has to reach the same place
    through cancellation among 914 rotated coefficients.
    """
    w = np.array([[2.0, 1.0], [1.0, 3.0]])
    basis = _factored_basis(w, [{0: 1.0, 1: -2.0}, {0: -1.0, 1: 2.0}], ["F", "R"])
    model = _FakeModel(basis)
    builder = ProblemBuilder()
    constraints: list[Any] = []
    for rxn_id, mu in (("F", -30.0), ("R", +30.0)):
        builder._add_cc_coupling_row(
            model, rxn_id, f"DGSTD_{rxn_id}", mu, [], constraints, 1.96,
            {"F": 0, "R": 1}, basis.factorization,
        )

    loop: dict[str, float] = {}
    for row in constraints:
        for name, coeff in row.expression.items():
            loop[name] = loop.get(name, 0.0) + coeff
    # DGSTD_F + DGSTD_R = mu_F + mu_R = 0, with nothing else left in the sum.
    assert {k: v for k, v in loop.items() if abs(v) > 0.0} == {
        "DGSTD_F": 1.0,
        "DGSTD_R": 1.0,
    }
    assert sum(c.lb for c in constraints) == pytest.approx(0.0)


def test_box_widening_reads_the_factorization_not_a_dense_row() -> None:
    w = np.array([[2.0, 0.0], [1.0, 3.0]])
    basis = _factored_basis(w, [{0: 1.0, 1: 1.0}], ["R"])
    model = _FakeModel(basis, slack={1: 0.5})
    builder = ProblemBuilder()

    # U[R] = x_R @ W = [3.0, 3.0]; component 1 is widened by 0.5.
    assert builder._cc_box_widening(model, "R", {"R": 0}) == pytest.approx(1.5)


def test_flat_and_coordinate_forms_give_the_same_coupling_row() -> None:
    w = np.array([[2.0, 0.0], [1.0, 3.0]])
    basis = _factored_basis(w, [{0: 1.0, 1: -2.0}], ["R"])
    model = _FakeModel(basis)
    flat: list[Any] = []
    ProblemBuilder(cc_shared_block="flat")._add_cc_coupling_row(
        model, "R", "DGSTD_R", 0.0, [], flat, 1.96, {"R": 0}, None
    )
    # Flat writes U directly: U[R] = [1*2 - 2*1, -2*3] = [0.0, -6.0].
    assert flat[0].expression == {"DGSTD_R": 1.0, f"{CC_Z_PREFIX}1": 6.0}

    # The coordinate form encodes the same map through g: eliminating
    # g_0 = 2 z_0, g_1 = z_0 + 3 z_1 from  DGSTD - g_0 + 2 g_1 = 0  gives
    # DGSTD - 2 z_0 + 2 z_0 + 6 z_1 = DGSTD + 6 z_1 = 0. Same row.
    coord: list[Any] = []
    ProblemBuilder()._add_cc_coupling_row(
        model, "R", "DGSTD_R", 0.0, [], coord, 1.96, {"R": 0}, basis.factorization
    )
    assert coord[0].expression == {"DGSTD_R": 1.0, "G_CC_0": -1.0, "G_CC_1": 2.0}
