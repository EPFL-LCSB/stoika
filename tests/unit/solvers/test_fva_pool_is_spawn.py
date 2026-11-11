"""The FVA worker pools must be SPAWN, on every platform.

The rule and the crash behind it: Gurobi is not fork-safe,
so forking a process that holds a live Gurobi environment clones that
environment into every child, which deadlocks and then segfaults. Both solver
interfaces used a bare ``multiprocessing.Pool``, which inherits the platform
default -- and the platform default on Linux, where this project's long runs
execute, is fork.

The failure these guard against is a hang or a segfault, not an exception, so
it cannot be asserted with ``pytest.raises``. They assert the two things that
are checkable instead: that the start method actually in force is spawn, and
that a real parallel FVA run through the whole path returns correct numbers.
"""

from __future__ import annotations

import multiprocessing
import subprocess
import sys
from pathlib import Path

import pytest

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))

pytest.importorskip("gurobipy")


def test_the_platform_default_really_is_unsafe_here():
    """If this ever fails, the rest of this file is guarding nothing.

    It documents WHY an explicit context is required rather than leaving the
    reader to assume the default was already fine.
    """
    from stoika.utils.spawn_pool import start_method_report

    r = start_method_report()
    assert r["required_start_method"] == "spawn"
    assert r["explicit_context_start_method"] == "spawn"
    if r["platform_default_start_method"] == "spawn":
        pytest.skip("platform default is already spawn (macOS); nothing to guard")
    assert r["platform_default_is_safe"] is False


def test_spawn_pool_is_spawn_backed_and_its_children_say_so():
    from stoika.utils.spawn_pool import spawn_pool

    with spawn_pool(processes=2, purpose="test") as pool:
        got = pool.map(_start_method_in_child, [None, None])
    assert got == ["spawn", "spawn"], got


def _start_method_in_child(_):
    return multiprocessing.get_start_method()


def _fva_model():
    from stoika.optim.problem import AbstractOptimizationProblem
    from stoika.optim.variables import OptimizationVariable
    from stoika.optim.constraints import OptimizationConstraint
    from stoika.optim.objective import OptimizationObjective
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    # v_in -> v_mid -> v_out, with a cap that makes the FVA answer arithmetic
    variables = [OptimizationVariable(name=n, lb=0.0, ub=10.0)
                 for n in ("v_in", "v_mid", "v_out")]
    constraints = [
        OptimizationConstraint(name="balance_a",
                               expression={"v_in": 1.0, "v_mid": -1.0},
                               lb=0.0, ub=0.0),
        OptimizationConstraint(name="balance_b",
                               expression={"v_mid": 1.0, "v_out": -1.0},
                               lb=0.0, ub=0.0),
        OptimizationConstraint(name="cap", expression={"v_in": 1.0},
                               lb=-1e6, ub=4.0),
    ]
    si = GurobiInterface(model_name="fva")
    si.build_problem_from_abstract(
        AbstractOptimizationProblem(
            name="fva", variables_init=variables, constraints_init=constraints,
            objective=OptimizationObjective(expression={"v_out": 1.0},
                                            direction="max")),
        config=DEFAULT_MILP_CONFIG)
    si._solver_problem.setParam("OutputFlag", 0)
    si.optimize()
    return si


@pytest.mark.parametrize("processes", [1, 2])
def test_a_real_parallel_fva_returns_the_right_interval(processes):
    """The whole path, under spawn, on a problem whose answer is known.

    Every flux is chained and capped at 4, so each interval is exactly [0, 4].
    """
    si = _fva_model()
    out = si.perform_fva_on_reactions(["v_in", "v_mid", "v_out"],
                                      processes=processes)
    assert set(out) == {"v_in", "v_mid", "v_out"}
    for rid, (lo, hi) in out.items():
        assert lo is not None and hi is not None, (rid, lo, hi)
        assert lo == pytest.approx(0.0, abs=1e-6), (rid, lo)
        assert hi == pytest.approx(4.0, abs=1e-6), (rid, hi)


def test_no_solver_interface_starts_a_pool_on_the_platform_default():
    """A grep guard, because the next such pool will be written by hand.

    Neither ``multiprocessing.Pool(...)`` nor a bare ``ProcessPoolExecutor()``
    may appear in the solvers package: both inherit fork on Linux. The helper
    in spawn_pool.py is the only sanctioned way in.
    """
    offenders = []
    for path in sorted((ROOT / "src/stoika/solvers").rglob("*.py")):
        for n, line in enumerate(path.read_text().splitlines(), 1):
            code = line.split("#", 1)[0]
            if "from multiprocessing import Pool" in code:
                offenders.append(f"{path.name}:{n}: {line.strip()}")
            if "Pool(" in code and "spawn_pool(" not in code and "ctx.Pool" not in code:
                offenders.append(f"{path.name}:{n}: {line.strip()}")
            if "ProcessPoolExecutor(" in code and "mp_context" not in code:
                offenders.append(f"{path.name}:{n}: {line.strip()}")
    assert not offenders, "process pools on the platform default:\n" + "\n".join(offenders)
