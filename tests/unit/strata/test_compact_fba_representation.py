"""The compact FBA representation must be an exact coordinate substitution.

`expression_net` removes the net-flux column and its defining row by rewriting
every reference to `v_j` as `f_j - r_j`. That is only legitimate if the net-flux
projection of the feasible set is unchanged, so these tests check the algebra
mechanically rather than inferring it from a few matching optima.

The subtle part is the net BOUND. `lb <= f - r <= ub` follows from the
directional boxes only when `lb <= 0 <= ub`; for a reaction with a strictly
positive lower bound (ATPM, or a growth floor) the box alone gives `f - r >= 0`,
which is weaker. The compact builder carries it on the directional lower bounds,
and `test_net_bounds_are_enforced_for_every_bound_shape` is what stops that from
silently enlarging the feasible set.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
pytest.importorskip("gurobipy")

CORE = ROOT / "models/e_coli/e_coli_core/model.json"
TOL = 1e-6


@pytest.fixture()
def model():
    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    return ThermoModel(load_model_auto_detect(str(CORE)))


def build(model, rep):
    from stoika.optim.problem_builder import ProblemBuilder
    return ProblemBuilder().build_fba_problem(model, representation=rep)


def close(a, b, tol=TOL):
    return abs(a - b) <= tol + tol * max(1.0, abs(a), abs(b))


# --------------------------------------------------------------------------- #
# structure
# --------------------------------------------------------------------------- #

def test_compact_drops_the_net_column_and_its_defining_row(model):
    e, c = build(model, "explicit_net"), build(model, "expression_net")
    n = len(model.reactions)
    assert len(e.variables) == 3 * n
    assert len(c.variables) == 2 * n
    assert sum(1 for k in e.constraints if k.name.startswith("NET_FLUX_DEF_")) == n
    assert not any(k.name.startswith("NET_FLUX_DEF_") for k in c.constraints)
    ids = {r.id for r in model.reactions}
    assert not (ids & {v.name for v in c.variables}), \
        "a net-flux column survived into the compact representation"


def test_substituting_v_into_the_explicit_rows_reproduces_the_compact_rows(model):
    """The mechanical check: eliminate v from explicit and compare matrices."""
    e, c = build(model, "explicit_net"), build(model, "expression_net")
    net = {r.id: (r.forward_variable_name, r.reverse_variable_name)
           for r in model.reactions}

    def substitute(expr):
        out = {}
        for k, v in expr.items():
            if k in net:
                f, r = net[k]
                out[f] = out.get(f, 0.0) + v
                out[r] = out.get(r, 0.0) - v
            else:
                out[k] = out.get(k, 0.0) + v
        return {k: v for k, v in out.items() if abs(v) > 1e-12}

    e_rows = {k.name: k for k in e.constraints
              if not k.name.startswith("NET_FLUX_DEF_")}
    c_rows = {k.name: k for k in c.constraints}
    assert set(e_rows) == set(c_rows), (
        f"row-name sets differ: {set(e_rows) ^ set(c_rows)}")
    for name, row in e_rows.items():
        want = substitute(row.expression)
        got = {k: v for k, v in c_rows[name].expression.items()
               if abs(v) > 1e-12}
        assert set(want) == set(got), f"{name}: variable sets differ"
        for k in want:
            assert close(want[k], got[k], 1e-12), f"{name}[{k}]"
        assert close(row.lb or 0.0, c_rows[name].lb or 0.0, 1e-12)
        assert close(row.ub or 0.0, c_rows[name].ub or 0.0, 1e-12)


def test_objective_is_substituted_not_dropped(model):
    e, c = build(model, "explicit_net"), build(model, "expression_net")
    assert e.objective.expression, "fixture has no objective to test"
    net = {r.id: (r.forward_variable_name, r.reverse_variable_name)
           for r in model.reactions}
    for rid, coeff in e.objective.expression.items():
        if rid not in net:
            continue
        f, r = net[rid]
        assert close(c.objective.expression[f], coeff, 1e-12)
        assert close(c.objective.expression[r], -coeff, 1e-12)
    assert c.objective.direction == e.objective.direction


@pytest.mark.parametrize("lo,hi", [
    (0.0, 1000.0),       # irreversible forward
    (-1000.0, 0.0),      # irreversible reverse
    (-1000.0, 1000.0),   # reversible
    (5.0, 20.0),         # strictly positive lower bound -- the hard case
    (-20.0, -5.0),       # strictly negative upper bound -- the mirror case
    (7.5, 7.5),          # fixed
    (0.0, 0.0),          # pinned to zero
])
def test_net_bounds_are_enforced_for_every_bound_shape(model, lo, hi):
    """The directional box must reproduce [lo, hi] on f - r exactly."""
    rid = sorted(r.id for r in model.reactions
                 if len(getattr(r, "metabolites", {}) or {}) > 1)[0]
    for r in model.reactions:
        if r.id == rid:
            r.lower_bound, r.upper_bound = lo, hi
    c = build(model, "expression_net")
    by = {v.name: v for v in c.variables}
    rxn = next(r for r in model.reactions if r.id == rid)
    f, rv = by[rxn.forward_variable_name], by[rxn.reverse_variable_name]
    # the reachable net interval implied by the two boxes
    net_lo, net_hi = f.lb - rv.ub, f.ub - rv.lb
    assert close(net_lo, lo, 1e-9), f"net lower bound {net_lo} != {lo}"
    assert close(net_hi, hi, 1e-9), f"net upper bound {net_hi} != {hi}"


def test_explicit_representation_is_untouched(model):
    """The default must not have moved: its directional lower bounds stay 0."""
    e = build(model, "explicit_net")
    by = {v.name: v for v in e.variables}
    for r in model.reactions:
        assert by[r.forward_variable_name].lb == 0.0
        assert by[r.reverse_variable_name].lb == 0.0


def test_unknown_representation_is_refused(model):
    from stoika.optim.problem_builder import ProblemBuilder
    with pytest.raises(ValueError, match="Unknown representation"):
        ProblemBuilder().build_fba_problem(model, representation="magic")


# --------------------------------------------------------------------------- #
# numerical equivalence, through the solver
# --------------------------------------------------------------------------- #

def solve_all(model, rep, targets):
    """min and max of each target's NET flux, in whichever coordinates exist."""
    import gurobipy as gp
    from stoika.solvers import GurobiInterface
    from stoika.solvers.config import DEFAULT_MILP_CONFIG

    ap = build(model, rep)
    s = GurobiInterface(model_name=f"cmp_{rep}")
    s.build_problem_from_abstract(ap, config=DEFAULT_MILP_CONFIG)
    gm = s._solver_problem
    gm.setParam("OutputFlag", 0)
    gm.update()
    out = {}
    for rid in targets:
        rxn = next(r for r in model.reactions if r.id == rid)
        if rep == "explicit_net":
            expr = gp.LinExpr(gm.getVarByName(rid))
        else:
            expr = gp.LinExpr(
                [1.0, -1.0],
                [gm.getVarByName(rxn.forward_variable_name),
                 gm.getVarByName(rxn.reverse_variable_name)])
        for sense in ("min", "max"):
            gm.setObjective(expr, gp.GRB.MINIMIZE if sense == "min"
                            else gp.GRB.MAXIMIZE)
            gm.update()
            gm.optimize()
            out[(rid, sense)] = (gm.ObjVal if gm.Status == gp.GRB.OPTIMAL
                                 else None)
    gm.dispose()
    return out


@pytest.fixture(scope="module")
def targets_mod():
    from stoika.core.thermo_model import ThermoModel
    from stoika.io import load_model_auto_detect
    m = ThermoModel(load_model_auto_detect(str(CORE)))
    return sorted(r.id for r in m.reactions
                  if len(getattr(r, "metabolites", {}) or {}) > 1)[:6]


def test_net_flux_projection_is_identical(model, targets_mod):
    a = solve_all(model, "explicit_net", targets_mod)
    b = solve_all(model, "expression_net", targets_mod)
    assert set(a) == set(b)
    for k in a:
        assert a[k] is not None and b[k] is not None, f"{k} unresolved"
        assert close(a[k], b[k]), f"{k}: {a[k]} vs {b[k]}"


def test_growth_floor_binds_identically_in_both(model, targets_mod):
    """A strictly positive lower bound is where a wrong compact form shows."""
    bio = max(model.reactions,
              key=lambda r: len(getattr(r, "metabolites", {}) or {})).id
    # a floor the model can actually meet: 30 % of its own optimum
    mu = solve_all(model, "explicit_net", [bio])[(bio, "max")]
    assert mu is not None and mu > 0, "fixture does not grow"
    for r in model.reactions:
        if r.id == bio:
            r.lower_bound = 0.3 * mu
    a = solve_all(model, "explicit_net", [bio] + targets_mod[:2])
    b = solve_all(model, "expression_net", [bio] + targets_mod[:2])
    assert set(a) == set(b)
    for k in a:
        # agreeing that an endpoint is unattainable is agreement too
        if a[k] is None or b[k] is None:
            assert a[k] is None and b[k] is None, f"{k}: {a[k]} vs {b[k]}"
            continue
        assert close(a[k], b[k]), f"{k}: {a[k]} vs {b[k]}"
    assert a[(bio, "min")] is not None, "the floor made the model infeasible"
    assert close(a[(bio, "min")], 0.3 * mu, 1e-5), \
        "the growth floor is not binding at its declared value"


# --------------------------------------------------------------------------- #
# signed_net: the unsplit form
#
# Added 2026-09-09. COBRApy splits every reaction into a forward and a reverse
# variable, and so did both of STRATA's representations, so no comparison
# between the two frameworks could say what splitting itself costs. `signed_net`
# carries the net flux in ONE column with its own signed bounds -- the textbook
# statement of FBA -- which makes that cost measurable for the first time.
# --------------------------------------------------------------------------- #

def test_signed_net_has_one_column_per_reaction(model):
    ap = build(model, "signed_net")
    n = len(model.reactions)
    assert len(ap.variables) == n
    assert {v.name for v in ap.variables} == {r.id for r in model.reactions}
    assert {v.type for v in ap.variables} == {"continuous"}


def test_signed_net_halves_the_columns_and_the_nonzeros(model):
    signed = build(model, "signed_net")
    split = build(model, "expression_net")
    assert len(signed.variables) * 2 == len(split.variables)
    nnz = lambda ap: sum(len(c.expression) for c in ap.constraints)
    assert nnz(signed) * 2 == nnz(split)
    # the row count is the same: splitting adds columns, not mass balances
    assert len(signed.constraints) == len(split.constraints)


def test_signed_net_emits_no_directional_column_or_defining_row(model):
    ap = build(model, "signed_net")
    names = {v.name for v in ap.variables}
    for rxn in model.reactions:
        assert rxn.forward_variable_name not in names
        assert rxn.reverse_variable_name not in names
    assert not [c for c in ap.constraints
                if c.name.startswith(("NET_FLUX_DEF_", "NET_BOUND_"))]


def test_signed_net_carries_the_reactions_own_bounds(model):
    ap = build(model, "signed_net")
    by_name = {v.name: v for v in ap.variables}
    for rxn in model.reactions:
        v = by_name[rxn.id]
        assert v.lb == rxn.lower_bound
        assert v.ub == rxn.upper_bound


def test_signed_net_mass_balance_uses_the_net_column_directly(model):
    ap = build(model, "signed_net")
    rows = {c.name: c for c in ap.constraints if c.name.startswith("stoich_")}
    assert rows, "no mass balance emitted"
    for met in model.metabolites:
        row = rows.get(f"stoich_{met.id}")
        if row is None:
            continue
        for rxn in model.reactions:
            coeff = rxn.metabolites.get(met, 0.0)
            if abs(coeff) > 1e-12:
                assert close(row.expression[rxn.id], coeff)


def test_signed_net_objective_needs_no_substitution(model):
    ap = build(model, "signed_net")
    assert ap.objective.expression, "fixture has no objective to test"
    explicit = build(model, "explicit_net")
    # the explicit form also names net columns directly, so the two objectives
    # must be term-for-term identical -- no substitution happens in either
    assert ap.objective.expression.keys() == explicit.objective.expression.keys()
    for rid, coeff in explicit.objective.expression.items():
        assert close(ap.objective.expression[rid], coeff, 1e-12)


@pytest.mark.parametrize("lo,hi", [
    (0.0, 1000.0), (-1000.0, 1000.0), (-1000.0, 0.0),
    (1.5, 10.0), (-10.0, -1.5), (0.0, 0.0), (-8.0, 1000.0),
])
def test_signed_net_bounds_survive_every_bound_shape(model, lo, hi):
    """The split forms need care here: a strictly positive lower bound is not
    implied by the directional boxes. One signed column has no such subtlety,
    and this pins that down rather than assuming it."""
    rxn = model.reactions[0]
    rxn.lower_bound, rxn.upper_bound = lo, hi
    ap = build(model, "signed_net")
    v = {x.name: x for x in ap.variables}[rxn.id]
    assert (v.lb, v.ub) == (lo, hi)


def test_signed_net_is_a_declared_representation(model):
    with pytest.raises(ValueError, match="signed_net"):
        build(model, "no_such_representation")
