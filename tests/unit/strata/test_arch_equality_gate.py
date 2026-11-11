"""The equality gate must FAIL on a perturbed problem, or it guards nothing.

A gate that only ever passes is indistinguishable from no gate. Each test
perturbs exactly one decision-relevant field and asserts the comparison
notices: a changed coefficient, a changed bound, a changed integer type, an
omitted row, and a permuted variable order.

Offline: these build tiny models directly, never the reference pipeline.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "benchmark"))


def _model(coeff=2.0, ub=10.0, vtype="C", drop_row=False, swap=False):
    import gurobipy as gp
    from gurobipy import GRB

    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    m = gp.Model("t", env=env)
    vt = {"C": GRB.CONTINUOUS, "B": GRB.BINARY, "I": GRB.INTEGER}[vtype]
    names = ["y", "x"] if swap else ["x", "y"]
    v = {n: m.addVar(lb=0.0, ub=ub, vtype=vt, name=n) for n in names}
    m.addLConstr(coeff * v["x"] + v["y"], GRB.LESS_EQUAL, 5.0, name="r1")
    if not drop_row:
        m.addLConstr(v["x"] - v["y"], GRB.GREATER_EQUAL, -3.0, name="r2")
    m.setObjective(v["x"] + 2.0 * v["y"], GRB.MAXIMIZE)
    m.update()
    return m


@pytest.fixture
def baseline():
    import arch_equality as EQ
    return EQ.snapshot(_model())


def _verdict(baseline, **kw):
    import arch_equality as EQ
    return EQ.compare(baseline, EQ.snapshot(_model(**kw)), "ref", "got")


def test_the_unperturbed_model_passes_strictly(baseline):
    r = _verdict(baseline)
    assert r["verdict"] == "strictly controlled native input"
    assert r["n_differences"] == 0


@pytest.mark.parametrize("kw,field", [
    ({"coeff": 2.5}, "a changed row coefficient"),
    ({"ub": 11.0}, "a changed variable bound"),
    ({"vtype": "I"}, "a changed integer type"),
    ({"drop_row": True}, "an omitted row"),
])
def test_a_perturbation_is_refused(baseline, kw, field):
    r = _verdict(baseline, **kw)
    assert not r["content_match"], f"{field} was not detected"
    assert r["verdict"] == "NOT EQUIVALENT"
    assert r["n_differences"] > 0


def test_a_permuted_variable_order_is_not_called_strictly_controlled(baseline):
    """Same mathematics, different emitted order. That is a SEMANTIC match and
    must be reported as one -- search differences under it cannot be charged to
    interface overhead."""
    r = _verdict(baseline, swap=True)
    assert not r["ordered_match"]
    assert r["verdict"] != "strictly controlled native input"


def test_the_gate_reports_which_field_diverged(baseline):
    r = _verdict(baseline, coeff=2.5)
    kinds = {d["kind"] for d in r["differences"]}
    assert kinds & {"row_terms", "row"}, r["differences"][:3]


def test_an_untouched_model_reports_no_non_mathematical_state():
    """Every attribute must be judged against ITS OWN default.

    Gurobi's Partition default is -1, not 0. A shared "unset" sentinel made an
    untouched model report all of its variables as partitioned, which is a
    false statement in the artefact even when all arms agree.
    """
    import arch_equality as EQ

    st = EQ.state_attributes(_model())
    for key in ("has_start", "branch_priority", "var_hint", "partition", "lazy"):
        assert st[key]["set_on"] == 0, (key, st[key])
        assert st[key]["of"] > 0, key
    assert st["NumStart"] == 0


def test_a_start_vector_is_detected():
    """The read-back has to be able to see state when it IS there."""
    import arch_equality as EQ

    m = _model()
    vs = m.getVars()
    vs[0].Start = 1.0
    vs[0].BranchPriority = 7
    m.getConstrs()[0].Lazy = 1
    m.update()
    st = EQ.state_attributes(m)
    assert st["has_start"]["set_on"] == 1, st["has_start"]
    assert st["branch_priority"]["set_on"] == 1, st["branch_priority"]
    assert st["lazy"]["set_on"] == 1, st["lazy"]
    assert st["partition"]["set_on"] == 0, st["partition"]


# --------------------------------------------------------------------------
# compare_by_name: the cross-PIPELINE comparison
#
# `compare` walks index against index, which is right for three rebuilds of one
# frozen registry and wrong for two independent pipelines whose emitted order
# has no reason to agree. These pin the behaviour the subset finding rests on.
# --------------------------------------------------------------------------

def _reg(variables, rows, sense=-1):
    fx = float.hex
    return {"variables": [{"name": n, "lb": fx(lb), "ub": fx(ub),
                           "vtype": t, "obj": fx(o)}
                          for n, lb, ub, t, o in variables],
            "rows": [{"name": n, "sense": s, "rhs": fx(r), "terms": []}
                     for n, s, r in rows],
            "model_sense": sense, "obj_con": fx(0.0)}


BASE_V = [("x", 0.0, 10.0, "C", 1.0), ("y", 0.0, 1.0, "B", 0.0)]
BASE_R = [("mass", "=", 0.0), ("couple", "<", 0.0)]


def test_identical_problems_in_a_different_ORDER_are_the_same_problem():
    """This is the case positional comparison gets wrong and this one must not."""
    import arch_equality as EQ

    a = _reg(BASE_V, BASE_R)
    b = _reg(list(reversed(BASE_V)), list(reversed(BASE_R)))
    r = EQ.compare_by_name(a, b, "a", "b")
    assert r["verdict"] == "same problem, same names"
    assert r["variables"]["only_in_ref"] == 0 and r["variables"]["only_in_got"] == 0
    assert r["rows"]["field_disagreements_on_shared"] == 0


def test_a_strict_subset_is_reported_as_one_sided_not_as_a_value_clash():
    """The finding this underwrites: STRATA's rows are a subset of pyTFA's.

    A one-sided row set and a value disagreement are different claims. If the
    comparison merged them, "strict subset, zero value disagreements" could not
    be stated.
    """
    import arch_equality as EQ

    full = _reg(BASE_V, BASE_R + [("redundant", "<", 0.0)])
    subset = _reg(BASE_V, BASE_R)
    r = EQ.compare_by_name(full, subset, "full", "subset")
    assert r["rows"]["only_in_ref"] == 1
    assert r["rows"]["only_in_got"] == 0
    assert r["rows"]["field_disagreements_on_shared"] == 0
    assert r["verdict"] == "different object sets"


def test_a_value_difference_on_a_shared_object_is_not_hidden_by_matching_names():
    import arch_equality as EQ

    a = _reg(BASE_V, BASE_R)
    b = _reg([("x", 0.0, 10.0, "C", 1.0), ("y", -1.0, 1.0, "B", 0.0)], BASE_R)
    r = EQ.compare_by_name(a, b, "a", "b")
    assert r["variables"]["only_in_ref"] == 0 and r["variables"]["only_in_got"] == 0
    assert r["variables"]["field_disagreements_on_shared"] == 1
    assert r["verdict"] == "same objects, different values"
    d = r["variables"]["field_disagreements_sample"][0]
    assert d["name"] == "y" and d["field"] == "lb"


def test_the_alias_map_is_what_makes_two_pipelines_comparable_at_all():
    """Without aliasing, differently-spelled identical objects read as unshared."""
    import arch_equality as EQ

    a = _reg(BASE_V, BASE_R)
    b = _reg([("F_x", 0.0, 10.0, "C", 1.0), ("y", 0.0, 1.0, "B", 0.0)],
             [("stoich_mass", "=", 0.0), ("couple", "<", 0.0)])

    bare = EQ.compare_by_name(a, b, "a", "b")
    assert bare["variables"]["only_in_ref"] == 1, "unaliased must look unshared"
    assert bare["rows"]["only_in_ref"] == 1

    aliased = EQ.compare_by_name(a, b, "a", "b",
                                 alias={"F_x": "x", "stoich_mass": "mass"})
    assert aliased["verdict"] == "same problem, same names"
    assert aliased["variables"]["only_in_ref"] == 0
    assert aliased["rows"]["only_in_ref"] == 0


def test_an_alias_cannot_manufacture_agreement_about_values():
    """Renaming must not paper over a real numerical difference."""
    import arch_equality as EQ

    a = _reg(BASE_V, BASE_R)
    b = _reg([("F_x", 0.0, 99.0, "C", 1.0), ("y", 0.0, 1.0, "B", 0.0)], BASE_R)
    r = EQ.compare_by_name(a, b, "a", "b", alias={"F_x": "x"})
    assert r["variables"]["only_in_ref"] == 0
    assert r["variables"]["field_disagreements_on_shared"] == 1
    assert r["verdict"] == "same objects, different values"




# --------------------------------------------------------------------------
# route M: the gurobipy matrix API must emit route G's native model exactly
# --------------------------------------------------------------------------

def _synthetic_registry():
    """Every sense, every domain, a free and an infinite bound, a dense row, an
    empty row, a non-zero objective constant, and a minimisation sense."""
    fx = float.hex
    inf = float("inf")
    variables = [("v0", 0.0, 10.0, "C", 1.5), ("v1", -inf, inf, "C", 0.0),
                 ("z0", 0.0, 1.0, "B", -2.0), ("k0", -3.0, 7.0, "I", 0.25),
                 ("v4", -1000.0, 1000.0, "C", 0.0)]
    rows = [("mass", "=", 0.0, [(0, 1.0), (1, -1.0), (4, 0.5)]),
            ("cap", "<", 4.25, [(0, 1.0), (2, -10.0)]),
            ("floor", ">", -1.0, [(3, 2.0), (1, 1e-9)]),
            ("dense", "<", 1e6, [(i, 0.1 * (i + 1)) for i in range(5)]),
            ("empty", "=", 0.0, [])]
    return {
        "variables": [{"i": i, "name": n, "lb": fx(lb), "ub": fx(ub),
                       "vtype": t, "obj": fx(o)}
                      for i, (n, lb, ub, t, o) in enumerate(variables)],
        "rows": [{"j": j, "name": n, "sense": s, "rhs": fx(r),
                  "terms": [(i, fx(c)) for i, c in terms]}
                 for j, (n, s, r, terms) in enumerate(rows)],
        "model_sense": 1, "objective_constant": fx(3.5),
        "general_constraints": [], "sos": []}


def test_route_M_emits_route_G_native_input_strictly():
    import arch_equality as EQ
    import arch_routes as RT

    reg = _synthetic_registry()
    g, _ = RT.build_G(reg)
    m, t = RT.build_M(reg)
    assert RT.native_model("M", m) is m
    for key in ("interface_objects_s", "rows_s", "native_flush_s", "total_s"):
        assert key in t, key
    rep = EQ.compare(EQ.snapshot(g), EQ.snapshot(m), "G", "M")
    assert rep["verdict"] == "strictly controlled native input", rep["differences"]
    snap = EQ.snapshot(m)
    assert [v["name"] for v in snap["variables"]] == ["v0", "v1", "z0", "k0", "v4"]
    assert [r["name"] for r in snap["rows"]] == ["mass", "cap", "floor",
                                                 "dense", "empty"]
    assert snap["model_sense"] == 1 and snap["obj_con"] == 3.5
    assert EQ.state_attributes(m)["NumStart"] == 0


def test_route_M_would_be_caught_if_it_diverged():
    """The gate is what certifies M; it must see a one-coefficient change."""
    import arch_equality as EQ
    import arch_routes as RT

    reg = _synthetic_registry()
    g, _ = RT.build_G(reg)
    bad = _synthetic_registry()
    bad["rows"][1]["terms"][1] = (2, float.hex(-10.5))
    m, _ = RT.build_M(bad)
    rep = EQ.compare(EQ.snapshot(g), EQ.snapshot(m), "G", "M")
    assert rep["verdict"] == "NOT EQUIVALENT"


def test_route_M_refuses_constructs_route_G_does_not_emit():
    import arch_routes as RT

    reg = _synthetic_registry()
    reg["sos"] = [{"type": 1, "vars": [0, 1]}]
    with pytest.raises(NotImplementedError):
        RT.build_M(reg)
