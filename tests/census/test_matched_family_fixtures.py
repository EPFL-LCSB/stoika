"""The matched-family pair, checked rather than asserted.

The pair exists because the previous calibration ladder did not isolate what it
was built to isolate: two complementary supports already cover the whole union,
so union discovery there is degenerate and a cap on the enumeration says nothing
about union coverage.

The replacement holds the counted universe, ``k*`` and the participation union
fixed **by name**, and varies only ``|F_min|`` between 2 and ``2**q``.  A fixture
whose truth is a claim in a docstring is worth nothing as a control, so the truth
is re-derived here two independent ways:

* by brute force over every subset at small ``q``, deciding feasibility with an
  exact hypergraph-reachability fixpoint — no solver, no tolerance, no floats;
* by the closed forms at every width.

It also checks the property the old ladder could not test at all: a component
that is FEASIBLE BUT ABOVE MINIMUM, present in supports of size ``k*+1`` and in
none of size ``k*``.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_fixtures import (  # noqa: E402
    BY_NAME,
    MATCHED_PAIRS,
    matched_family,
    matched_family_pair,
)


# ---------------------------------------------------------------------------
# exact feasibility without a solver
# ---------------------------------------------------------------------------
def _producible(subset: set[str], fx) -> set[str]:
    """Every metabolite reachable from nothing using only ``subset``.

    A fixpoint over the reaction hypergraph: a reaction may fire once all its
    substrates are available, and firing it makes its products available.  All
    coefficients in these fixtures are +-1 and every intermediate is produced
    before it is consumed, so this decides steady-state feasibility exactly.
    """
    avail: set[str] = set()
    changed = True
    while changed:
        changed = False
        for rid in subset:
            stoich, _lb, _ub = fx.reactions[rid]
            subs = {m for m, c in stoich.items() if c < 0}
            prods = {m for m, c in stoich.items() if c > 0}
            if subs <= avail and not prods <= avail:
                avail |= prods
                changed = True
    return avail


def _carries(subset, fx) -> bool:
    """Can ``subset`` supply everything the requirement reaction consumes?"""
    demand_stoich = fx.reactions[fx.requirement[0]][0]
    needed = {m for m, c in demand_stoich.items() if c < 0}
    return needed <= _producible(set(subset), fx)


def _supports_of_size(fx, size: int) -> list[frozenset[str]]:
    return [frozenset(c) for c in itertools.combinations(fx.counted, size)
            if _carries(c, fx)]


def _minimum_supports(fx) -> tuple[int, list[frozenset[str]]]:
    for size in range(len(fx.counted) + 1):
        found = _supports_of_size(fx, size)
        if found:
            return size, found
    raise AssertionError("no feasible subset at any cardinality")


def _is_minimal(s, fx) -> bool:
    """Feasible, and no single removal leaves it feasible.

    Needed because a feasible set of size above k* may simply be a support with
    inert reactions bolted on: ``{a1, a2, a3, d1}`` carries the task, but d1 is
    baggage, not a participant.  Only inclusion-minimal sets say anything about
    membership.
    """
    s = set(s)
    return _carries(s, fx) and not any(
        _carries(s - {r}, fx) for r in s)


# ---------------------------------------------------------------------------
# the pair is matched
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("q", [1, 2, 3, 4, 8, 12])
def test_the_two_halves_share_J_k_star_and_the_union(q):
    coupled, independent = matched_family_pair(q)
    assert coupled.counted == independent.counted, "same J, by name"
    assert coupled.k_star == independent.k_star == q
    assert coupled.union == independent.union
    assert len(coupled.union) == 2 * q
    assert len(coupled.counted) == 3 * q + 1 + 2
    assert coupled.never == independent.never


@pytest.mark.parametrize("q", [1, 2, 3, 4, 8, 12])
def test_only_the_family_size_differs(q):
    coupled, independent = matched_family_pair(q)
    assert len(coupled.family) == 2
    assert len(independent.family) == 2 ** q
    assert all(len(s) == q for s in coupled.family)
    assert all(len(s) == q for s in independent.family)
    assert len({frozenset(s) for s in independent.family}) == 2 ** q


# ---------------------------------------------------------------------------
# brute force agrees with the stated truth
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("q", [1, 2, 3])
@pytest.mark.parametrize("coupled", [True, False])
def test_brute_force_agrees_with_the_stated_family(q, coupled):
    fx = matched_family(q, coupled=coupled)
    k, found = _minimum_supports(fx)
    assert k == fx.k_star, f"k* is {k}, fixture claims {fx.k_star}"
    assert {frozenset(s) for s in fx.family} == set(found)
    assert frozenset().union(*found) == fx.union


@pytest.mark.parametrize("q", [1, 2, 3])
@pytest.mark.parametrize("coupled", [True, False])
def test_no_decoy_is_ever_a_participant(q, coupled):
    """A decoy is never in an inclusion-minimal feasible set, at any size.

    Padding matters here: ``{a1, a2, a3, d1}`` carries the task and would count
    as a "support of size 4" under a naive test, but d1 is inert baggage.  The
    real property is that no minimal set needs a decoy.
    """
    fx = matched_family(q, coupled=coupled, n_decoys=2)
    decoys = {"d1", "d2"}
    for size in range(len(fx.counted) + 1):
        for s in _supports_of_size(fx, size):
            if s & decoys:
                assert not _is_minimal(s, fx), (
                    f"a structurally blocked decoy is required by {sorted(s)}")


# ---------------------------------------------------------------------------
# the property the old ladder could not test
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("q", [1, 2, 3])
@pytest.mark.parametrize("coupled", [True, False])
def test_the_c_route_is_feasible_but_above_minimum(q, coupled):
    """Excluded from F_min is not the same as structurally infeasible."""
    fx = matched_family(q, coupled=coupled)
    c_route = {"ctok", *(f"c{i}" for i in range(1, q + 1))}

    at_minimum = _supports_of_size(fx, fx.k_star)
    assert at_minimum, "the fixture must be feasible at k*"
    assert all(not (s & c_route) for s in at_minimum), (
        "no minimum-cardinality support may contain a c component")

    # it is a genuine participant one scale_tier up: feasible, inclusion-minimal, and
    # exactly k*+1 components — not a support padded with inert reactions
    assert len(c_route) == q + 1 == fx.k_star + 1
    assert _carries(c_route, fx), "the c route must be feasible in isolation"
    assert _is_minimal(c_route, fx), "the c route must be inclusion-minimal"
    assert not (c_route & fx.union), "and disjoint from A*"


@pytest.mark.parametrize("q", [1, 2, 3])
@pytest.mark.parametrize("coupled", [True, False])
def test_the_two_kinds_of_non_member_are_distinguishable(q, coupled):
    """A decoy cannot carry the task; the above-minimum route can."""
    fx = matched_family(q, coupled=coupled)
    assert not _carries({"d1"}, fx)
    assert not _carries({"d1", "d2"}, fx)
    assert _carries({"ctok", *(f"c{i}" for i in range(1, q + 1))}, fx)


# ---------------------------------------------------------------------------
# structure and wiring
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("q", [1, 2, 4, 12])
@pytest.mark.parametrize("coupled", [True, False])
def test_the_family_intersection_is_empty(q, coupled):
    fx = matched_family(q, coupled=coupled)
    inter = set(fx.family[0])
    for s in fx.family[1:]:
        inter &= s
    assert inter == set() == set(fx.backbone)


def test_the_coupled_half_is_all_or_nothing():
    """Dropping one reaction from a pathway must break it entirely."""
    fx = matched_family(3, coupled=True)
    assert _carries({"a1", "a2", "a3"}, fx)
    for drop in ("a1", "a2", "a3"):
        partial = {"a1", "a2", "a3"} - {drop}
        assert not _carries(partial, fx), f"dropping {drop} must break the chain"
    assert not _carries({"a1", "a2", "b3"}, fx), "the pathways must not mix"


def test_the_independent_half_really_is_free():
    """Every sign pattern must work, and mixing is the point."""
    fx = matched_family(3, coupled=False)
    for pattern in itertools.product("ab", repeat=3):
        s = {f"{c}{i}" for i, c in enumerate(pattern, start=1)}
        assert _carries(s, fx), f"pattern {pattern} must carry the task"


def test_the_pairs_are_registered_and_names_do_not_collide():
    assert len(MATCHED_PAIRS) == 3
    names = [f.name for pair in MATCHED_PAIRS for f in pair]
    assert len(set(names)) == 6
    for pair in MATCHED_PAIRS:
        for f in pair:
            assert BY_NAME[f.name] is f
    assert "f1_alternative_combinations" in BY_NAME, "the old fixtures survive"
    assert "cal_either_or_q4_d2" in BY_NAME, "the ladder survives as a record"


def test_a_nonsense_width_is_refused():
    with pytest.raises(ValueError, match="q must be at least 1"):
        matched_family(0, coupled=True)
    with pytest.raises(ValueError, match="n_decoys must not be negative"):
        matched_family(2, coupled=False, n_decoys=-1)
