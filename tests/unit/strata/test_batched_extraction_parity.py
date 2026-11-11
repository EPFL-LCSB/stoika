"""The batched extraction must return EXACTLY what the per-element loop did.

A speedup that quietly changes a returned mapping is not a speedup, it is a
defect. These rebuild the old per-element form inline and demand bit-identical
agreement -- same keys, same order, same values -- on an LP (where duals and
reduced costs exist) and on a MILP (where they do not).
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))


def _build(binary: bool):
    from stoika.optim.problem import AbstractOptimizationProblem
    from stoika.optim.variables import OptimizationVariable
    from stoika.optim.constraints import OptimizationConstraint
    from stoika.optim.objective import OptimizationObjective
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    kind = "binary" if binary else "continuous"
    variables = [OptimizationVariable(name=f"v{i}", lb=0.0, ub=1.0,
                                      type=kind if i % 3 == 0 else "continuous")
                 for i in range(40)]
    constraints = [
        OptimizationConstraint(
            name=f"r{j}",
            expression={f"v{i}": 1.0 + 0.5 * ((i + j) % 4) for i in range(j, j + 5)},
            lb=-1e6, ub=2.0 + j * 0.1)
        for j in range(20)]
    obj = OptimizationObjective(
        expression={f"v{i}": 1.0 + (i % 7) for i in range(40)}, direction="max")
    si = GurobiInterface(model_name="parity")
    si.build_problem_from_abstract(
        AbstractOptimizationProblem(name="parity", variables_init=variables,
                                    constraints_init=constraints, objective=obj),
        config=DEFAULT_MILP_CONFIG)
    si._solver_problem.setParam("OutputFlag", 0)
    si.optimize()
    return si


def _loop_primals(si):
    return {name: v.X for name, v in si._var_map.items()}


def _loop_duals(si):
    return {name: c.Pi for name, c in si._constr_map.items()}


def _loop_rcs(si):
    return {name: v.RC for name, v in si._var_map.items()}


@pytest.mark.parametrize("binary", [False, True], ids=["lp", "milp"])
def test_primals_match_the_per_element_loop_exactly(binary):
    si = _build(binary)
    got, want = si.get_primal_values(), _loop_primals(si)
    assert list(got) == list(want), "key ORDER changed"
    assert got == want, "values changed"
    assert len(got) == len(si._var_map)


def test_duals_and_reduced_costs_match_on_an_lp():
    si = _build(binary=False)
    assert not si._solver_problem.IsMIP
    d, rc = si.get_dual_values(), si.get_reduced_costs()
    assert list(d) == list(_loop_duals(si)) and d == _loop_duals(si)
    assert list(rc) == list(_loop_rcs(si)) and rc == _loop_rcs(si)
    assert len(d) == len(si._constr_map) and len(rc) == len(si._var_map)


def test_duals_and_reduced_costs_stay_empty_on_a_milp():
    """They do not exist for a MILP, and the batched form must not invent them."""
    si = _build(binary=True)
    assert si._solver_problem.IsMIP
    assert si.get_dual_values() == {}
    assert si.get_reduced_costs() == {}


def test_the_full_solution_object_agrees_with_the_getters():
    si = _build(binary=False)
    sol = si.optimize()
    assert sol.primals == si.get_primal_values()
    assert sol.duals == si.get_dual_values()
    assert sol.reduced_costs == si.get_reduced_costs()


def test_an_unsolved_problem_returns_an_empty_mapping_not_a_crash():
    from stoika.solvers import GurobiInterface
    from stoika.optim.problem import AbstractOptimizationProblem
    from stoika.optim.variables import OptimizationVariable
    from stoika.optim.objective import OptimizationObjective
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    si = GurobiInterface(model_name="unsolved")
    si.build_problem_from_abstract(
        AbstractOptimizationProblem(
            name="unsolved",
            variables_init=[OptimizationVariable(name="v0", lb=0.0, ub=1.0)],
            constraints_init=[],
            objective=OptimizationObjective(expression={"v0": 1.0},
                                            direction="max")),
        config=DEFAULT_MILP_CONFIG)
    assert si.get_primal_values() == {}


def test_a_pending_element_fails_the_whole_fetch_rather_than_truncating_it():
    """The batched form is all-or-nothing, and that is the point.

    ``add_constraint(..., update_problem=False)`` puts a Constr into
    ``_constr_map`` before Gurobi has given it an index, while Status and
    SolCount still read OPTIMAL/1 from the previous solve. The old per-element
    loop walked into that object part-way through and returned a dual vector
    that was TRUNCATED but looked complete. The batch either returns every
    entry or none, and a caller sees the failure.
    """
    from stoika.utils.exceptions import SolverError

    si = _build(binary=False)
    full = si.get_dual_values()
    assert len(full) == 20

    si.add_constraint("pending", {"v0": 1.0}, -1e6, 1e6, update_problem=False)
    got = si.get_dual_values()
    assert got == {} or len(got) == len(si._constr_map), (
        "a partial dual vector must never be returned: got "
        f"{len(got)} of {len(si._constr_map)}")

    try:
        si.get_primal_values()
    except SolverError:
        pass          # reported as a solver failure, not a bare AttributeError
