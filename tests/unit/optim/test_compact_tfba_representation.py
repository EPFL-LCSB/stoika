"""The compact TFA representation: pyTFA's formulation shape, same answer.

``explicit_net`` gives every reaction three columns (forward, reverse, net), a
row defining the net from the other two, and THREE use-binaries -- the third
being an explicit not-used binary whose row pins the net flux to zero. That
three-way partition is an exact statement, and the activity-witness and
reaction-classification work needs it.

pyTFA encodes the same thermodynamics with two columns and two binaries per
reaction: a reaction at zero flux simply has both direction binaries off.
Comparing the two implementations on speed while they solve differently shaped
problems measures the formulations, not the implementations -- so ``compact``
exists to hold the formulation fixed.

It must give the SAME ANSWER. A smaller problem that answers differently is a
different problem.
"""

from __future__ import annotations

import pytest


@pytest.fixture
def core_thermo():
    from tests.helpers.thermoguard import load_core_model
    from stoika.core.thermo_model import ThermoModel

    return ThermoModel(id_or_model=load_core_model(), name="compact_tfba")


def _build(model, representation):
    from stoika.optim.problem_builder import ProblemBuilder

    return ProblemBuilder().build_tfba_problem(
        model, representation=representation)


def test_an_unknown_representation_is_refused(core_thermo):
    with pytest.raises(ValueError, match="Invalid representation"):
        _build(core_thermo, "no_such_form")


def test_compact_drops_the_net_column_and_the_not_used_binary(core_thermo):
    explicit = _build(core_thermo, "explicit_net")
    compact = _build(core_thermo, "compact")

    rxn_ids = {r.id for r in core_thermo.reactions}
    e_names = {v.name for v in explicit.variables}
    c_names = {v.name for v in compact.variables}

    # the net column is named for the reaction; it exists in one and not the other
    assert rxn_ids & e_names, "explicit_net should carry a net column per reaction"
    assert not (rxn_ids & c_names), "compact must carry no net column"

    nu = {r.not_use_variable_name for r in core_thermo.reactions}
    assert nu & e_names, "explicit_net should carry a not-used binary"
    assert not (nu & c_names), "compact must carry no not-used binary"


def test_compact_has_two_binaries_per_reaction(core_thermo):
    """pyTFA's count exactly: forward and backward, and nothing else."""
    compact = _build(core_thermo, "compact")
    binaries = [v for v in compact.variables if v.type == "binary"]
    assert len(binaries) == 2 * len(core_thermo.reactions)


def test_compact_emits_no_net_flux_definition_or_coupling_rows(core_thermo):
    compact = _build(core_thermo, "compact")
    names = [c.name for c in compact.constraints]
    assert not [n for n in names if n.startswith("NET_FLUX_DEF_")]
    assert not [n for n in names if n.startswith("NU_NET_FLUX")]


def test_mutual_exclusion_weakens_to_at_most_one_direction(core_thermo):
    """With no not-used binary the equality cannot stand: a reaction carrying
    zero flux has both direction binaries off, which an equality would forbid."""
    compact = _build(core_thermo, "compact")
    use_sum = [c for c in compact.constraints if c.name.startswith("USE_SUM_")]
    assert use_sum
    for c in use_sum:
        assert len(c.expression) == 2
        assert c.ub == 1.0
        assert c.lb is None or c.lb < 1.0


def test_the_two_representations_agree_on_the_optimum(core_thermo):
    """The point of the whole exercise. Measured on Recon3D as well:
    31.10405056075383 against 31.104050560753908."""
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    values = {}
    for rep in ("explicit_net", "compact"):
        si = GurobiInterface(model_name=rep)
        si.build_problem_from_abstract(_build(core_thermo, rep),
                                       config=DEFAULT_MILP_CONFIG)
        si._solver_problem.setParam("OutputFlag", 0)
        values[rep] = si.slim_optimize()

    assert values["explicit_net"] is not None
    assert values["compact"] is not None
    assert values["compact"] == pytest.approx(values["explicit_net"], abs=1e-6)
