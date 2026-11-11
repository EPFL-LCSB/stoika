"""The calibration ladder's analytic truth, checked rather than asserted.

``either_or_with_decoys(q)`` states its own family, union and ``k*`` by
construction.  A fixture whose "truth" is a claim in a docstring is worth
nothing as a control, so here the claim is re-derived two independent ways:

* by brute force over every subset of the counted universe at q = 4, solving
  each candidate's steady state by hand -- no solver, the arithmetic is linear
  and the model is tiny;
* by the closed forms |F| = 2**q, |A*| = 2q, k* = q at every width.

If the two ever disagree, the fixture is wrong and every method judged against
it is judged against nothing.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_fixtures import (  # noqa: E402
    CALIBRATION_LADDER,
    BY_NAME,
    either_or_with_decoys,
)


def _supports_by_brute_force(fx) -> list[frozenset[str]]:
    """Every minimum-cardinality subset of J that can carry v_DEMAND >= 1.

    The fixture's structure makes the feasibility test exact without a solver:
    DEMAND consumes one unit of each P_i, each P_i is produced only by a_i and
    b_i, and each decoy's product is consumed by nothing.  A subset is feasible
    iff it contains a producer for every P_i.
    """
    producers: dict[str, set[str]] = {}
    for rid, (stoich, _lb, _ub) in fx.reactions.items():
        if rid == "DEMAND":
            continue
        for met, coeff in stoich.items():
            if coeff > 0:
                producers.setdefault(met, set()).add(rid)
    required = {m for m, c in fx.reactions["DEMAND"][0].items() if c < 0}

    feasible: list[frozenset[str]] = []
    best = None
    for size in range(len(fx.counted) + 1):
        if best is not None and size > best:
            break
        for combo in itertools.combinations(fx.counted, size):
            s = set(combo)
            if all(producers.get(m, set()) & s for m in required):
                if best is None:
                    best = size
                if size == best:
                    feasible.append(frozenset(s))
    return feasible


def test_brute_force_agrees_with_the_stated_truth_at_q4():
    fx = either_or_with_decoys(4)
    found = _supports_by_brute_force(fx)
    assert {frozenset(s) for s in fx.family} == set(found)
    assert len(found) == 16
    assert min(len(s) for s in found) == fx.k_star == 4
    assert frozenset().union(*found) == fx.union
    assert len(fx.union) == 8


def test_no_decoy_appears_in_any_support():
    for q in (1, 2, 4):
        fx = either_or_with_decoys(q, n_decoys=3)
        found = _supports_by_brute_force(fx)
        assert fx.never == {f"d{j}" for j in (1, 2, 3)}
        for s in found:
            assert not (s & fx.never), f"a decoy reached a support at q={q}"
        assert not (fx.union & fx.never)


@pytest.mark.parametrize("q", [1, 2, 3, 4, 8, 12])
def test_the_closed_forms_hold_at_every_width(q):
    fx = either_or_with_decoys(q)
    assert fx.k_star == q
    assert len(fx.family) == 2 ** q
    assert len(fx.union) == 2 * q
    assert all(len(s) == q for s in fx.family)
    assert len({frozenset(s) for s in fx.family}) == 2 ** q, "no duplicates"
    assert frozenset().union(*fx.family) == fx.union


@pytest.mark.parametrize("q", [1, 2, 4, 8, 12])
def test_the_family_intersection_is_empty(q):
    """Every component is omitted by some support: the backbone is empty."""
    fx = either_or_with_decoys(q)
    inter = set(fx.family[0])
    for s in fx.family[1:]:
        inter &= s
    assert inter == set() == set(fx.backbone)


def test_the_two_size_axes_move_independently():
    """The point of the ladder: union linear, family exponential."""
    widths = [f.k_star for f in CALIBRATION_LADDER]
    unions = [len(f.union) for f in CALIBRATION_LADDER]
    families = [len(f.family) for f in CALIBRATION_LADDER]
    assert widths == [4, 8, 12]
    assert unions == [8, 16, 24]
    assert families == [16, 256, 4096]
    # union ratios are 2 and 1.5; family ratios are 16 and 16
    assert families[1] / families[0] == families[2] / families[1] == 16
    assert unions[1] - unions[0] == unions[2] - unions[1] == 8


def test_the_ladder_is_registered_and_names_do_not_collide():
    for f in CALIBRATION_LADDER:
        assert BY_NAME[f.name] is f
    assert len({f.name for f in CALIBRATION_LADDER}) == 3
    assert "f1_alternative_combinations" in BY_NAME, "the old fixtures survive"


def test_every_counted_component_is_a_reaction_and_demand_is_not_counted():
    for fx in CALIBRATION_LADDER:
        assert set(fx.counted) <= set(fx.reactions)
        assert "DEMAND" not in fx.counted
        assert fx.requirement == ("DEMAND", 1.0)
        assert len(fx.counted) == 2 * fx.k_star + len(fx.never)


def test_a_nonsense_width_is_refused():
    with pytest.raises(ValueError, match="q must be at least 1"):
        either_or_with_decoys(0)
    with pytest.raises(ValueError, match="n_decoys must not be negative"):
        either_or_with_decoys(2, n_decoys=-1)
