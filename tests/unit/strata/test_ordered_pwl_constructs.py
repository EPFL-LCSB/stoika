"""E-CONSTRAINTS-R1 contract: ordered piecewise-linear constructs.

The flagship biological case was declared `E_no_existing_real_case` (see
`results/strata/e_constraints_r1/selection_rationale.md`). Per
`docs/strata/decisions/ADR_STRATA_BIOLOGY_VS_OPTIMIZATION_SCOPE.md` §4.1 the
retained package is a toy exact-positive control plus the CHO negative control,
and these tests pin both.

The point of the positive control is that the instrument can tell the three arms
apart at all. Without it, "the native and explicit encodings agree" is
unfalsifiable — two encodings of nothing also agree.
"""

from __future__ import annotations

import math

import pytest

from stoika.optim.constraints import OptimizationConstraint
from stoika.optim.objective import OptimizationObjective
from stoika.optim.problem import AbstractOptimizationProblem
from stoika.optim.variables import OptimizationVariable

# The synthetic positive control: convex in the maximised coordinate, so
# adjacency binds. Divided differences 0, 1, 3, 5 -> non-decreasing -> convex.
TOY_S = (0.0, 1.0, 2.0, 3.0, 4.0)
TOY_Q = (0.0, 0.0, 1.0, 4.0, 9.0)

# The shipped CHO glucose cap: concave, one-sided, so adjacency is redundant.
CHO_VMAX, CHO_KM = 1.0, 0.4
CHO_S = tuple(i * 10.0 for i in range(6))
CHO_Q = tuple(CHO_VMAX * s / (CHO_KM + s) for s in CHO_S)


def divided_differences(s, q):
    return [(q[i + 1] - q[i]) / (s[i + 1] - s[i]) for i in range(len(s) - 1)]


def curvature(s, q) -> str:
    d = divided_differences(s, q)
    if all(b >= a - 1e-12 for a, b in zip(d, d[1:])):
        return "convex"
    if all(b <= a + 1e-12 for a, b in zip(d, d[1:])):
        return "concave"
    return "neither"


def _pwl_problem(s_pts, q_pts, arm, *, s_fixed=None, link_is_equality=True):
    """Three arms over one breakpoint set; only the adjacency encoding differs."""
    n = len(s_pts)
    p = AbstractOptimizationProblem(name=f"pwl_{arm}")
    for k in range(n):
        p.add_variable(OptimizationVariable(name=f"lam_{k}", lb=0.0, ub=1.0))
    p.add_variable(OptimizationVariable(name="S", lb=min(s_pts), ub=max(s_pts)))
    p.add_variable(OptimizationVariable(name="q", lb=min(q_pts), ub=max(q_pts)))

    p.add_constraint(OptimizationConstraint(
        name="sum_lambda", expression={f"lam_{k}": 1.0 for k in range(n)},
        lb=1.0, ub=1.0))
    expr_s = {f"lam_{k}": -s_pts[k] for k in range(n)}
    expr_s["S"] = 1.0
    p.add_constraint(OptimizationConstraint(name="link_S", expression=expr_s,
                                            lb=0.0, ub=0.0))
    expr_q = {f"lam_{k}": -q_pts[k] for k in range(n)}
    expr_q["q"] = 1.0
    p.add_constraint(OptimizationConstraint(
        name="link_q", expression=expr_q,
        lb=0.0 if link_is_equality else -math.inf, ub=0.0))
    if s_fixed is not None:
        p.add_constraint(OptimizationConstraint(
            name="pin_S", expression={"S": 1.0}, lb=s_fixed, ub=s_fixed))

    if arm == "native":
        p.add_sos_constraint(sos_type=2, name="adjacency_sos2",
                             variables=[f"lam_{k}" for k in range(n)],
                             weights=[float(k + 1) for k in range(n)])
    elif arm == "explicit":
        for seg in range(n - 1):
            p.add_variable(OptimizationVariable(name=f"y_{seg}", lb=0.0, ub=1.0,
                                                type="binary"))
        p.add_constraint(OptimizationConstraint(
            name="one_segment", expression={f"y_{s}": 1.0 for s in range(n - 1)},
            lb=1.0, ub=1.0))
        for k in range(n):
            expr = {f"lam_{k}": 1.0}
            if k - 1 >= 0:
                expr[f"y_{k - 1}"] = -1.0
            if k <= n - 2:
                expr[f"y_{k}"] = -1.0
            p.add_constraint(OptimizationConstraint(
                name=f"lam_le_segments_{k}", expression=expr,
                lb=-math.inf, ub=0.0))
    elif arm != "relaxed":
        raise ValueError(arm)

    p.objective = OptimizationObjective(expression={"q": 1.0},
                                        quadratic_expression={},
                                        direction="max")
    return p


class TestTheCurvatureCriterion:
    """The rule that decides whether adjacency can possibly bind."""

    def test_the_toy_control_is_convex_in_the_maximised_coordinate(self):
        assert curvature(TOY_S, TOY_Q) == "convex"

    def test_the_shipped_cho_law_is_concave(self):
        assert curvature(CHO_S, CHO_Q) == "concave"

    def test_a_concave_law_maximised_makes_adjacency_redundant_by_construction(self):
        """Jensen: for concave f the interpolant IS the upper concave envelope."""
        d = divided_differences(CHO_S, CHO_Q)
        assert all(b <= a + 1e-12 for a, b in zip(d, d[1:])), (
            "slopes must be non-increasing for the redundancy argument to hold"
        )


class TestTheAbstractRepresentation:
    """Layer 2 must carry the ordered set faithfully, with no solver present."""

    def test_the_native_arm_emits_exactly_one_sos2_set(self):
        p = _pwl_problem(TOY_S, TOY_Q, "native")
        assert len(p.sos_constraints) == 1
        sos = p.sos_constraints[0]
        assert sos.sos_type == 2

    def test_the_sos_set_preserves_variable_order_and_weights(self):
        p = _pwl_problem(TOY_S, TOY_Q, "native")
        sos = p.sos_constraints[0]
        assert sos.variables == [f"lam_{k}" for k in range(len(TOY_S))]
        assert sos.weights == [1.0, 2.0, 3.0, 4.0, 5.0], (
            "SOS2 order is carried by the weights; an unordered set is a "
            "different mathematical object"
        )

    def test_the_explicit_arm_carries_binaries_and_no_sos(self):
        p = _pwl_problem(TOY_S, TOY_Q, "explicit")
        assert len(p.sos_constraints) == 0
        binaries = [v for v in p.variables if v.type == "binary"]
        assert len(binaries) == len(TOY_S) - 1, "one binary per segment"

    def test_the_relaxed_arm_carries_neither(self):
        p = _pwl_problem(TOY_S, TOY_Q, "relaxed")
        assert len(p.sos_constraints) == 0
        assert not [v for v in p.variables if v.type == "binary"]

    def test_the_three_arms_share_the_same_convex_weight_rows(self):
        """Only the adjacency encoding may differ between arms."""
        names = {}
        for arm in ("native", "explicit", "relaxed"):
            p = _pwl_problem(TOY_S, TOY_Q, arm)
            names[arm] = {c.name for c in p.constraints}
        shared = {"sum_lambda", "link_S", "link_q"}
        for arm in names:
            assert shared <= names[arm], f"{arm} lost a defining row"
        assert names["native"] == names["relaxed"], (
            "native vs relaxed must differ ONLY by the SOS set, not by any row"
        )


class TestNativeTranslationReachesTheSolver:
    """The abstract SOS must survive translation into the backend model."""

    def test_gurobi_receives_the_sos_set(self):
        gp = pytest.importorskip("gurobipy")
        from stoika.solvers.gurobi_interface import GurobiInterface

        p = _pwl_problem(TOY_S, TOY_Q, "native", s_fixed=2.0)
        solver = GurobiInterface()
        solver.build_problem_from_abstract(p)
        model = solver._solver_problem
        model.update()
        assert model.NumSOS == 1, (
            f"the abstract SOS2 did not reach the solver (NumSOS={model.NumSOS})"
        )

    def test_the_relaxed_arm_sends_no_sos(self):
        pytest.importorskip("gurobipy")
        from stoika.solvers.gurobi_interface import GurobiInterface

        solver = GurobiInterface()
        solver.build_problem_from_abstract(
            _pwl_problem(TOY_S, TOY_Q, "relaxed", s_fixed=2.0))
        solver._solver_problem.update()
        assert solver._solver_problem.NumSOS == 0


@pytest.mark.parametrize("s_fixed", [1.5, 2.0, 2.5, 3.5])
class TestTheToyPositiveControl:
    """Adjacency binds: native == explicit, and relaxed differs."""

    def _solve(self, arm, s_fixed):
        pytest.importorskip("gurobipy")
        from stoika.analysis.utils import solve_problem
        from stoika.solvers.config import SolverConfig
        from stoika.solvers.gurobi_interface import GurobiInterface

        return solve_problem(
            _pwl_problem(TOY_S, TOY_Q, arm, s_fixed=s_fixed),
            GurobiInterface(),
            solver_config=SolverConfig(time_limit_sec=60),
            enable_iis_extraction=False)

    def test_native_and_explicit_agree(self, s_fixed):
        a = self._solve("native", s_fixed)
        b = self._solve("explicit", s_fixed)
        assert a.status == b.status == "optimal"
        assert a.objective_value == pytest.approx(b.objective_value, abs=1e-6), (
            "two independent encodings of the same relation must agree"
        )

    def test_the_relaxed_arm_is_strictly_larger(self, s_fixed):
        a = self._solve("native", s_fixed)
        c = self._solve("relaxed", s_fixed)
        assert c.objective_value > a.objective_value + 1e-6, (
            "on a convex-coordinate relation the adjacency-free relaxation must "
            "reach the chord, i.e. outside the intended graph; if it does not, "
            "the instrument cannot detect an essential construct at all"
        )

    def test_the_relaxed_arm_uses_non_adjacent_weights(self, s_fixed):
        c = self._solve("relaxed", s_fixed)
        nz = [k for k in range(len(TOY_S))
              if abs(c.primals.get(f"lam_{k}", 0.0)) > 1e-8]
        assert len(nz) >= 2 and (nz[-1] - nz[0]) > 1, (
            f"expected a non-adjacent combination, got indices {nz}"
        )


class TestTheChoNegativeControl:
    """The repository's own SOS2 is redundant. Proven, not asserted."""

    def _solve(self, arm):
        pytest.importorskip("gurobipy")
        from stoika.analysis.utils import solve_problem
        from stoika.solvers.config import SolverConfig
        from stoika.solvers.gurobi_interface import GurobiInterface

        return solve_problem(
            _pwl_problem(CHO_S, CHO_Q, arm, s_fixed=25.0, link_is_equality=False),
            GurobiInterface(),
            solver_config=SolverConfig(time_limit_sec=60),
            enable_iis_extraction=False)

    def test_all_three_arms_return_the_same_objective(self):
        a = self._solve("native")
        b = self._solve("explicit")
        c = self._solve("relaxed")
        assert a.objective_value == pytest.approx(b.objective_value, abs=1e-9)
        assert a.objective_value == pytest.approx(c.objective_value, abs=1e-9), (
            "the shipped Michaelis-Menten SOS2 is redundant; if this ever fails, "
            "the law or its encoding changed and the SOS2 comment of the medium-design workflow "
            "needs re-reading"
        )

    def test_the_relaxation_already_satisfies_adjacency_here(self):
        c = self._solve("relaxed")
        nz = [k for k in range(len(CHO_S))
              if abs(c.primals.get(f"lam_{k}", 0.0)) > 1e-8]
        assert len(nz) <= 2 and (len(nz) < 2 or nz[1] - nz[0] == 1), (
            f"a concave law's optimum is already adjacent; got {nz}"
        )
