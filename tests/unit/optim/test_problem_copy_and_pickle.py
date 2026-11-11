"""Regression: abstract problems must survive deepcopy and pickle.

`OptimComponentContainer.__getattr__` went straight to `self._dict`. During
`copy.deepcopy` and unpickling, Python builds a bare instance and probes it for
`__deepcopy__` / `__getstate__` / `__setstate__` / `__reduce_ex__` before
`_dict` exists, so the lookup re-entered `__getattr__` looking for `_dict` and
recursed until the stack ran out.

Two consequences, both real:

* the STRATA formulation-parity experiment could not copy a problem in order to
  pin a transferred witness into it, which is how this was found;
* the project parallelises with `ProcessPoolExecutor` and its own guidance
  requires picklable arguments, so an unpicklable problem quietly forecloses
  passing one to a worker.

Fixed by refusing underscore-prefixed names before any lookup. A component is
never named with a leading underscore.
"""

from __future__ import annotations

import copy
import pickle

import pytest

from stoika.optim.constraints import OptimizationConstraint
from stoika.optim.objective import OptimizationObjective
from stoika.optim.problem import AbstractOptimizationProblem
from stoika.optim.variables import OptimizationVariable


def _problem(name: str = "p") -> AbstractOptimizationProblem:
    p = AbstractOptimizationProblem(name=name)
    for i in range(4):
        p.add_variable(OptimizationVariable(name=f"v{i}", lb=0.0, ub=10.0))
    p.add_variable(OptimizationVariable(name="b0", lb=0.0, ub=1.0, type="binary"))
    p.add_constraint(OptimizationConstraint(
        name="c0", expression={"v0": 1.0, "v1": -1.0}, lb=0.0, ub=5.0))
    p.add_constraint(OptimizationConstraint(
        name="c1", expression={"v2": 2.0, "b0": -3.0}, lb=-1.0, ub=1.0))
    p.add_sos_constraint(sos_type=2, name="s0",
                         variables=["v0", "v1", "v2"], weights=[1.0, 2.0, 3.0])
    p.objective = OptimizationObjective(expression={"v0": 1.0},
                                        quadratic_expression={},
                                        direction="max")
    return p


class TestDeepcopy:

    def test_a_problem_can_be_deepcopied(self):
        p = _problem()
        q = copy.deepcopy(p)          # used to raise RecursionError
        assert q is not p
        assert len(q.variables) == len(p.variables)
        assert len(q.constraints) == len(p.constraints)

    def test_the_copy_is_independent(self):
        p = _problem()
        q = copy.deepcopy(p)
        q.add_constraint(OptimizationConstraint(
            name="added_to_copy", expression={"v0": 1.0}, lb=0.0, ub=1.0))
        assert len(q.constraints) == len(p.constraints) + 1
        assert "added_to_copy" not in {c.name for c in p.constraints}

    def test_the_copy_preserves_sos_and_objective(self):
        q = copy.deepcopy(_problem())
        assert len(q.sos_constraints) == 1
        assert q.sos_constraints[0].sos_type == 2
        assert q.sos_constraints[0].variables == ["v0", "v1", "v2"]
        assert q.objective.direction == "max"

    def test_the_copy_has_the_same_identity(self):
        from stoika.optim.canonical import problem_digest
        p = _problem()
        assert (problem_digest(copy.deepcopy(p))["digest"]
                == problem_digest(p)["digest"]), (
            "a copy is the same mathematical problem and must digest identically"
        )


class TestPickle:

    def test_a_problem_round_trips_through_pickle(self):
        p = _problem()
        q = pickle.loads(pickle.dumps(p))
        assert len(q.variables) == len(p.variables)
        assert len(q.constraints) == len(p.constraints)

    def test_the_unpickled_problem_has_the_same_identity(self):
        from stoika.optim.canonical import problem_digest
        p = _problem()
        q = pickle.loads(pickle.dumps(p))
        assert problem_digest(q)["digest"] == problem_digest(p)["digest"]

    def test_container_attribute_access_still_works_after_a_round_trip(self):
        q = pickle.loads(pickle.dumps(_problem()))
        assert q._variables_container["v0"].ub == 10.0
        assert q._constraints_container["c0"].ub == 5.0


class TestTheGuardDoesNotBreakNormalAccess:

    def test_components_are_still_reachable_by_attribute(self):
        p = _problem()
        assert p._variables_container.v0.name == "v0"
        assert p._constraints_container.c0.name == "c0"

    def test_a_missing_public_name_still_raises_attribute_error(self):
        p = _problem()
        with pytest.raises(AttributeError):
            _ = p._variables_container.no_such_variable

    def test_a_missing_private_name_raises_attribute_error_not_recursion(self):
        p = _problem()
        with pytest.raises(AttributeError):
            _ = p._variables_container.__deepcopy__

    def test_a_bare_instance_does_not_recurse(self):
        """The exact shape copy/pickle creates before state is restored."""
        from stoika.optim.problem import OptimComponentContainer
        bare = OptimComponentContainer.__new__(OptimComponentContainer)
        with pytest.raises(AttributeError):
            _ = bare.__setstate__
        with pytest.raises(AttributeError):
            _ = bare.anything_at_all
