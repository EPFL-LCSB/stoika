"""``slim_optimize`` returns the objective and nothing else.

It exists because the full extraction is measurably expensive -- 1.26x per
endpoint on iJO1366, 1.29x on Recon3D -- and a caller who genuinely does not
need the assignment should not be made to pay for it. It is deliberately NOT
the default, and nothing in the publication panel uses it: a value it returns
has not been checked against the evidence contract.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)


@pytest.fixture
def built_core():
    from tests.helpers.thermoguard import load_core_model
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim.problem_builder import ProblemBuilder
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    tm = ThermoModel(id_or_model=load_core_model(), name="slim")
    ap = ProblemBuilder().build_fba_problem(tm, representation="signed_net")
    si = GurobiInterface(model_name="slim")
    si.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    si._solver_problem.setParam("OutputFlag", 0)
    return si


def test_it_agrees_with_the_full_solve(built_core):
    """The number must be the same one; only the extraction is skipped."""
    slim = built_core.slim_optimize()
    full = built_core.optimize()
    assert slim == pytest.approx(full.objective_value, rel=1e-9)


def test_it_returns_no_assignment(built_core):
    """A float, not a Solution. The point is that nothing else is fetched."""
    assert isinstance(built_core.slim_optimize(), float)


def test_the_error_value_is_returned_instead_of_raising(built_core):
    """An unusable status yields error_value, matching COBRApy's contract."""
    gm = built_core._solver_problem
    v = gm.getVars()[0]
    v.LB, v.UB = 1.0, -1.0            # an empty box: infeasible by construction
    gm.update()
    assert built_core.slim_optimize(error_value=-1.0) == -1.0
    assert built_core.slim_optimize() is None


def test_a_fresh_interface_holds_an_empty_model_not_none():
    """Documents why the None guard in slim_optimize is belt-and-braces.

    ``GurobiInterface.__init__`` already creates an empty gurobipy model, so a
    caller who forgets ``build_problem_from_abstract`` does not hit the guard --
    they solve an empty problem and get 0.0. Worth pinning, because a reader of
    the guard would otherwise assume it is the live path.
    """
    from stoika.solvers import GurobiInterface

    si = GurobiInterface(model_name="empty")
    assert si._solver_problem is not None
    si._solver_problem.setParam("OutputFlag", 0)
    # and the caller gets error_value rather than a number they might trust
    assert si.slim_optimize() is None
    assert si.slim_optimize(error_value=-1.0) == -1.0


def test_the_evidence_contract_path_does_not_use_it():
    """The first-answer measurement enforces the evidence contract: full primal
    assignment, objective recomputed from it, row residual, bound violation. It
    must not reach for a path that skips the assignment.

    ``fna_first_answer.py`` is excluded deliberately -- its ``slim_optimize``
    is COBRApy's own, called on a cobra model in the COBRApy arm, which is that
    framework's normal API and not this one.
    """
    src = (ROOT / "scripts" / "strata" / "benchmark" / "strata_measure_first_answer.py").read_text()
    assert "slim_optimize" not in src
