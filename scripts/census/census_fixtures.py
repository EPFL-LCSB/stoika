#!/usr/bin/env python
"""Small CENSUS correctness fixtures whose target family is known analytically.

Each fixture is a tiny stoichiometric network with integer coefficients.  The
truth (k*, the family F0 of minimum-cardinality supports, and the participation
union A*) is stated here *by construction* and is re-derived independently by
:mod:`run_exact_controls` with a brute-force subset enumerator that never calls
any CENSUS strategy.

Conventions
-----------
* ``reactions`` maps reaction id -> (stoichiometry, lb, ub).  Stoichiometry is
  ``{metabolite: coefficient}`` with the usual sign convention (negative =
  consumed).  A reaction with a single metabolite is a boundary reaction.
* ``counted`` (= J) is the counted universe.  Everything else is mandatory,
  unselected background and is held identical in every arm.
* ``requirement`` is ``(reaction_id, lower_bound)``: the declared case theta.
* A reversible counted reaction is counted ONCE, on its net flux.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping


@dataclass(frozen=True)
class Fixture:
    name: str
    purpose: str
    reactions: Mapping[str, tuple[Mapping[str, float], float, float]]
    counted: tuple[str, ...]
    requirement: tuple[str, float]
    # analytic truth, stated by construction
    k_star: int | None
    family: tuple[frozenset[str], ...] | None
    union: frozenset[str] | None
    never: frozenset[str] = frozenset()
    backbone: frozenset[str] | None = None   # intersection of the family
    feasible: bool = True
    truth_argument: str = ""
    notes: str = ""

    @property
    def metabolites(self) -> list[str]:
        seen: list[str] = []
        for stoich, _, _ in self.reactions.values():
            for m in stoich:
                if m not in seen:
                    seen.append(m)
        return seen


# ---------------------------------------------------------------------------
# F1  alternative combinations: 2^4 = 16 supports, union 8, plus a decoy
# ---------------------------------------------------------------------------
_f1_rxns: dict[str, tuple[dict[str, float], float, float]] = {}
for i in (1, 2, 3, 4):
    _f1_rxns[f"a{i}"] = ({f"P{i}": 1.0}, 0.0, 10.0)
    _f1_rxns[f"b{i}"] = ({f"P{i}": 1.0}, 0.0, 10.0)
_f1_rxns["d"] = ({"X": 1.0}, 0.0, 10.0)          # X has no consumer -> d == 0
_f1_rxns["DEMAND"] = ({f"P{i}": -1.0 for i in (1, 2, 3, 4)}, 0.0, 10.0)

F1 = Fixture(
    name="f1_alternative_combinations",
    purpose=(
        "Four independent either/or requirements.  Separates the number of "
        "minimum-cardinality supports (16) from the size of their union (8): a "
        "union is not one combined route."
    ),
    reactions=_f1_rxns,
    counted=tuple([f"{s}{i}" for i in (1, 2, 3, 4) for s in ("a", "b")] + ["d"]),
    requirement=("DEMAND", 1.0),
    k_star=4,
    family=tuple(
        frozenset({f"{c1}1", f"{c2}2", f"{c3}3", f"{c4}4"})
        for c1 in "ab" for c2 in "ab" for c3 in "ab" for c4 in "ab"
    ),
    union=frozenset({f"{s}{i}" for i in (1, 2, 3, 4) for s in ("a", "b")}),
    never=frozenset({"d"}),
    backbone=frozenset(),
    truth_argument=(
        "Each P_i is produced only by a_i or b_i and consumed only by DEMAND, "
        "which is forced to at least 1, so every feasible flux uses at least one "
        "of {a_i, b_i} for each i; hence k* = 4 and a support of size 4 picks "
        "exactly one per requirement.  X is produced only by d and consumed by "
        "nothing, so steady state forces v_d = 0 and d is in no support.  "
        "|F0| = 2^4 = 16, |A*| = 8, the family intersection is empty."
    ),
)

# ---------------------------------------------------------------------------
# F2  strict minimum versus inclusion-minimal
# ---------------------------------------------------------------------------
F2 = Fixture(
    name="f2_minimum_vs_inclusion_minimal",
    purpose=(
        "Inclusion-minimal supports {a} and {b,c} both exist, but the strict "
        "minimum-cardinality family is {{a}} alone.  A component can be freely "
        "usable in ordinary FBA and still be absent from the minimum family."
    ),
    reactions={
        "a": ({"T": 1.0}, 0.0, 10.0),
        "b": ({"M": 1.0}, 0.0, 10.0),
        "c": ({"M": -1.0, "T": 1.0}, 0.0, 10.0),
        "DEMAND": ({"T": -1.0}, 0.0, 10.0),
    },
    counted=("a", "b", "c"),
    requirement=("DEMAND", 1.0),
    k_star=1,
    family=(frozenset({"a"}),),
    union=frozenset({"a"}),
    never=frozenset(),
    backbone=frozenset({"a"}),
    truth_argument=(
        "T is produced by a or by c, and c needs M from b.  {a} is feasible with "
        "|S| = 1, so k* = 1 and no other single component suffices (b alone "
        "makes only M; c alone has no M).  {b,c} is inclusion-minimal but has "
        "cardinality 2, so it is outside F0.  A* = {a}; b and c are 'possible in "
        "FBA, absent from the minimum family'."
    ),
)

# ---------------------------------------------------------------------------
# F3  always / sometimes / never must stay three distinct labels
# ---------------------------------------------------------------------------
F3 = Fixture(
    name="f3_always_sometimes_never",
    purpose=(
        "Supports {a,c} and {b,c} with an excluded d.  The participation union "
        "{a,b,c} and the obligatory-membership intersection {c} must not "
        "collapse into a single label."
    ),
    reactions={
        "a": ({"M": 1.0}, 0.0, 10.0),
        "b": ({"M": 1.0}, 0.0, 10.0),
        "c": ({"M": -1.0, "T": 1.0}, 0.0, 10.0),
        "d": ({"X": 1.0}, 0.0, 10.0),
        "DEMAND": ({"T": -1.0}, 0.0, 10.0),
    },
    counted=("a", "b", "c", "d"),
    requirement=("DEMAND", 1.0),
    k_star=2,
    family=(frozenset({"a", "c"}), frozenset({"b", "c"})),
    union=frozenset({"a", "b", "c"}),
    never=frozenset({"d"}),
    backbone=frozenset({"c"}),
    truth_argument=(
        "T comes only from c, and c needs M from a or b, so every feasible flux "
        "uses c and at least one of a,b: k* = 2 with F0 = {{a,c},{b,c}}.  "
        "A* = {a,b,c} (sometimes), the intersection is {c} (always), and X has "
        "no consumer so v_d = 0 and d is never a member."
    ),
)

# ---------------------------------------------------------------------------
# F4  internal signed / net control
# ---------------------------------------------------------------------------
F4 = Fixture(
    name="f4_internal_signed_net",
    purpose=(
        "A reversible internal reaction r and a reaction q that closes a futile "
        "cycle with it.  r must be counted once, on its NET flux, and a witness "
        "must not be accepted on the strength of two cancelling split fluxes."
    ),
    reactions={
        "u": ({"M1": 1.0}, 0.0, 10.0),
        "r": ({"M1": -1.0, "M2": 1.0}, -10.0, 10.0),   # reversible, counted once
        "q": ({"M2": -1.0, "M1": 1.0}, 0.0, 10.0),     # cycles against r
        "s": ({"M2": -1.0, "T": 1.0}, 0.0, 10.0),
        "DEMAND": ({"T": -1.0}, 0.0, 10.0),
    },
    counted=("u", "r", "q", "s"),
    requirement=("DEMAND", 1.0),
    k_star=3,
    family=(frozenset({"u", "r", "s"}),),
    union=frozenset({"u", "r", "s"}),
    never=frozenset({"q"}),
    backbone=frozenset({"u", "r", "s"}),
    truth_argument=(
        "T comes only from s, s needs M2, M2 comes only from r running forward "
        "(q consumes M2), and M1 comes only from u or from q which itself needs "
        "M2.  So {u,r,s} is forced and k* = 3 with a single support.  q is a "
        "pure recycle: any solution using it strictly enlarges the support.  A "
        "split-variable encoding that counts r's forward and reverse variables "
        "separately would report k* = 3 with a support of four bits, or would "
        "accept v_r_fwd = v_r_rev > 0 as activity at zero net flux; both are "
        "detected by this fixture."
    ),
)

# ---------------------------------------------------------------------------
# F5  edge states
# ---------------------------------------------------------------------------
F5_EMPTY = Fixture(
    name="f5a_empty_support_is_valid",
    purpose=(
        "The requirement is met entirely by mandatory background, so the "
        "minimum support is genuinely empty.  k* = 0 and A* = {} must be "
        "reported as an established answer, not as 'nothing found'."
    ),
    reactions={
        "BG": ({"T": 1.0}, 0.0, 10.0),          # background: not counted
        "a": ({"T": 1.0}, 0.0, 10.0),
        "b": ({"T": 1.0}, 0.0, 10.0),
        "DEMAND": ({"T": -1.0}, 0.0, 10.0),
    },
    counted=("a", "b"),
    requirement=("DEMAND", 1.0),
    k_star=0,
    family=(frozenset(),),
    union=frozenset(),
    never=frozenset({"a", "b"}),
    backbone=frozenset(),
    truth_argument=(
        "BG alone satisfies DEMAND >= 1 and BG is background, not counted, so "
        "the empty subset of J is achievable: k* = 0, F0 = {{}} and A* = {}.  "
        "Neither a nor b is in any minimum-cardinality support."
    ),
)

F5_INFEASIBLE = Fixture(
    name="f5b_infeasible_task",
    purpose=(
        "No flux satisfies the requirement.  k* is undefined and must be "
        "reported as infeasible, which is a different state from 'unresolved' "
        "and from 'empty support'."
    ),
    reactions={
        "a": ({"M": 1.0}, 0.0, 10.0),
        "b": ({"M": 1.0}, 0.0, 10.0),
        "DEMAND": ({"T": -1.0}, 0.0, 10.0),     # nothing makes T
    },
    counted=("a", "b"),
    requirement=("DEMAND", 1.0),
    k_star=None,
    family=None,
    union=None,
    feasible=False,
    truth_argument=(
        "T is consumed by DEMAND and produced by no reaction, so the steady-"
        "state constraint forces v_DEMAND = 0, which contradicts the requirement "
        "v_DEMAND >= 1.  The case is infeasible for every subset of J, including "
        "J itself."
    ),
)

ALL_FIXTURES: tuple[Fixture, ...] = (F1, F2, F3, F4, F5_EMPTY, F5_INFEASIBLE)
BY_NAME = {f.name: f for f in ALL_FIXTURES}


# ---------------------------------------------------------------------------
# the calibration ladder: F1 generalised to q either/or requirements
# ---------------------------------------------------------------------------
def either_or_with_decoys(q: int, n_decoys: int = 2) -> Fixture:
    """``q`` independent either/or requirements plus ``n_decoys`` dead branches.

    This is F1 with its width made a parameter, and it is the only fixture shape
    in this repository whose two size axes move independently:

        |F_min| = 2**q            the family grows exponentially
        |A*|    = 2*q             its union grows linearly
        k*      = q

    That separation is the whole point.  A method that CLOSES A UNION pays a cost
    in ``2*q``; a method that ENUMERATES THE FAMILY pays it in ``2**q``.  At
    q = 4 the two are 8 and 16 and nothing distinguishes them; at q = 12 they are
    24 and 4096 and the distinction is the result.  Any comparison that reports
    one number per method, on one width, cannot see it.

    The decoys are the control for a different error: each produces a metabolite
    that nothing consumes, so steady state forces its flux to zero and it belongs
    to no support at any cardinality.  A method that lists a decoy has not merely
    lost precision -- it has ESTABLISHED a component the reference proves absent,
    which is the failure mode this phase is quarantining.

    The analytic truth is stated by construction, not measured, and
    ``truth_argument`` carries the derivation.
    """
    if q < 1:
        raise ValueError(f"q must be at least 1, got {q}")
    if n_decoys < 0:
        raise ValueError(f"n_decoys must not be negative, got {n_decoys}")

    rxns: dict[str, tuple[dict[str, float], float, float]] = {}
    for i in range(1, q + 1):
        rxns[f"a{i}"] = ({f"P{i}": 1.0}, 0.0, 10.0)
        rxns[f"b{i}"] = ({f"P{i}": 1.0}, 0.0, 10.0)
    for j in range(1, n_decoys + 1):
        rxns[f"d{j}"] = ({f"X{j}": 1.0}, 0.0, 10.0)
    rxns["DEMAND"] = ({f"P{i}": -1.0 for i in range(1, q + 1)}, 0.0, 10.0)

    counted = tuple([f"{s}{i}" for i in range(1, q + 1) for s in ("a", "b")]
                    + [f"d{j}" for j in range(1, n_decoys + 1)])
    union = frozenset(f"{s}{i}" for i in range(1, q + 1) for s in ("a", "b"))
    decoys = frozenset(f"d{j}" for j in range(1, n_decoys + 1))

    family: list[frozenset[str]] = []
    for mask in range(1 << q):
        family.append(frozenset(
            f"{'b' if (mask >> (i - 1)) & 1 else 'a'}{i}"
            for i in range(1, q + 1)))

    return Fixture(
        name=f"cal_either_or_q{q}_d{n_decoys}",
        purpose=(
            f"Calibration width q = {q}: {2 ** q} minimum-cardinality supports "
            f"over a union of {2 * q}, with {n_decoys} decoys that belong to no "
            "support.  Separates the cost of closing a union from the cost of "
            "enumerating a family."
        ),
        reactions=rxns,
        counted=counted,
        requirement=("DEMAND", 1.0),
        k_star=q,
        family=tuple(family),
        union=union,
        never=decoys,
        backbone=frozenset(),
        truth_argument=(
            f"Each P_i (i = 1..{q}) is produced only by a_i or b_i and consumed "
            "only by DEMAND, which is forced to at least 1.  Steady state on "
            "P_i therefore requires v_{a_i} + v_{b_i} = v_DEMAND >= 1, so every "
            "feasible flux uses at least one of {a_i, b_i} for each i, giving "
            f"k* = {q}; and a support of size {q} picks exactly one per "
            f"requirement, giving |F_min| = 2**{q} = {2 ** q} and "
            f"|A*| = 2*{q} = {2 * q}.  Each X_j is produced only by d_j and "
            "consumed by nothing, so steady state forces v_{d_j} = 0 and no "
            "support contains a decoy at any cardinality.  The family "
            "intersection is empty: for every component there is a support "
            "that omits it."
        ),
        notes=(
            "generated by either_or_with_decoys(); the family is enumerated "
            "here as the 2**q sign patterns, which is the same object the "
            "truth_argument derives"
        ),
    )


#: the calibration ladder this phase uses.  Three widths, one shape, so a cost
#: that grows with the FAMILY and a cost that grows with the UNION cannot be
#: confused with each other or with a property of a particular case.
CALIBRATION_LADDER: tuple[Fixture, ...] = tuple(
    either_or_with_decoys(q) for q in (4, 8, 12)
)
BY_NAME.update({f.name: f for f in CALIBRATION_LADDER})


# ---------------------------------------------------------------------------
# the matched-family pair: family size varied, everything else held fixed
# ---------------------------------------------------------------------------
#
# The ladder above was reviewed on 2026-09-22 and does not isolate what it was
# built to isolate.  Two complementary supports -- {a_1..a_q} and {b_1..b_q} --
# already cover the WHOLE union, so at q = 12 two of 4096 supports reach all 24
# participants.  Union discovery there is degenerate, and a cap on the
# enumeration says nothing about union coverage.
#
# The replacement varies ONE quantity.  Both fixtures below have
#
#     the same counted universe J, by NAME and not merely by size
#     the same k* = q
#     the same participation union A*, of size 2q
#
# and differ only in
#
#     |F_min| = 2      (coupled: two parallel pathways, all-or-nothing)
#     |F_min| = 2**q   (independent: q free binary choices)
#
# Each also carries TWO kinds of non-member, which the previous fixture ran
# together:
#
#   * decoys d_j -- structurally blocked.  Their product is consumed by
#     nothing, so steady state forces zero flux.  They are in no support at any
#     cardinality.
#   * the c route -- FEASIBLE but ABOVE MINIMUM.  It carries the task, and it
#     appears in supports of size k*+1, but in none of size k*.  This is the
#     component that tests exclusion from F_min specifically, rather than
#     structural infeasibility, and the ladder had no such component at all.


def _chain(prefix: str, n: int, target: str,
           rxns: dict) -> None:
    """Emit a linear pathway of ``n`` reactions ending at ``target``.

    Every intermediate has exactly one producer and one consumer, so carrying
    flux to ``target`` through this pathway requires ALL ``n`` reactions: it is
    the all-or-nothing motif.
    """
    for i in range(1, n + 1):
        src = f"{prefix}_{i - 1}" if i > 1 else None
        dst = target if i == n else f"{prefix}_{i}"
        stoich: dict[str, float] = {}
        if src is not None:
            stoich[src] = -1.0
        stoich[dst] = 1.0
        rxns[f"{prefix}{i}"] = (stoich, 0.0, 10.0)


def matched_family(q: int, *, coupled: bool, n_decoys: int = 2,
                   materialize_family: bool = True) -> Fixture:
    """One half of the matched pair.  ``coupled`` selects |F_min| = 2 vs 2**q.

    The counted universe is identical in both halves, by name:

        a1..aq, b1..bq      the two routes, q components each
        ctok, c1..cq        the above-minimum route, q+1 components
        d1..d{n_decoys}     structurally blocked decoys

    so |J| = 3q + 1 + n_decoys in both, k* = q in both, and A* = {a*, b*} of
    size 2q in both. Set materialize_family=False to use the analytical truth
    without constructing the exponential list of independent supports.
    """
    if q < 1:
        raise ValueError(f"q must be at least 1, got {q}")
    if n_decoys < 0:
        raise ValueError(f"n_decoys must not be negative, got {n_decoys}")

    rxns: dict[str, tuple[dict[str, float], float, float]] = {}

    if coupled:
        # Two parallel linear pathways to one target.  Each intermediate has a
        # single producer and a single consumer, so a support must take one
        # pathway whole: F_min = {all a, all b}.
        _chain("a", q, "T", rxns)
        _chain("b", q, "T", rxns)
        # the above-minimum route: one reaction longer than either pathway
        _chain("c", q, "T_c", rxns)
        rxns["ctok"] = ({"T_c": -1.0, "T": 1.0}, 0.0, 10.0)
        demand = {"T": -1.0}
    else:
        # q independent binary choices: a_i and b_i are interchangeable
        # producers of P_i, so F_min is every sign pattern.
        for i in range(1, q + 1):
            rxns[f"a{i}"] = ({f"P{i}": 1.0}, 0.0, 10.0)
            rxns[f"b{i}"] = ({f"P{i}": 1.0}, 0.0, 10.0)
        # the above-minimum route: c_i also produces P_i, but only by spending
        # a token that ctok alone supplies, so ANY use of the c route costs one
        # component more than the route it displaces.
        rxns["ctok"] = ({"K": 1.0}, 0.0, 10.0)
        for i in range(1, q + 1):
            rxns[f"c{i}"] = ({"K": -1.0, f"P{i}": 1.0}, 0.0, 10.0)
        demand = {f"P{i}": -1.0 for i in range(1, q + 1)}

    for j in range(1, n_decoys + 1):
        rxns[f"d{j}"] = ({f"W{j}": 1.0}, 0.0, 10.0)
    rxns["DEMAND"] = (demand, 0.0, 10.0)

    a_ids = [f"a{i}" for i in range(1, q + 1)]
    b_ids = [f"b{i}" for i in range(1, q + 1)]
    c_ids = ["ctok", *(f"c{i}" for i in range(1, q + 1))]
    d_ids = [f"d{j}" for j in range(1, n_decoys + 1)]
    counted = tuple([*a_ids, *b_ids, *c_ids, *d_ids])
    union = frozenset([*a_ids, *b_ids])

    if coupled:
        family = (frozenset(a_ids), frozenset(b_ids))
        shape = "two parallel pathways"
        why = (
            f"Each pathway is a chain of {q} reactions in which every "
            "intermediate has exactly one producer and one consumer, so "
            "carrying flux to T through a pathway requires ALL of its "
            f"reactions; hence k* = {q} and F_min = {{all a, all b}}, "
            f"|F_min| = 2.")
    else:
        family = tuple(
            frozenset(f"{'b' if (mask >> (i - 1)) & 1 else 'a'}{i}"
                      for i in range(1, q + 1))
            for mask in range(1 << q)) if materialize_family else None
        shape = "q independent binary choices"
        why = (
            f"Each P_i is produced by a_i or b_i and consumed only by DEMAND, "
            f"so every feasible flux uses at least one of each pair; hence "
            f"k* = {q} and F_min is every sign pattern, |F_min| = 2**{q} = "
            f"{2 ** q}.")

    return Fixture(
        name=f"cal_matched_{'coupled' if coupled else 'independent'}_q{q}",
        purpose=(
            f"Matched-family pair, {shape}: |J| = {len(counted)}, k* = {q}, "
            f"|A*| = {2 * q}, |F_min| = {2 if coupled else 2 ** q}.  Its "
            "partner fixture holds J, k* and A* identical and changes only "
            "the family size."),
        reactions=rxns,
        counted=counted,
        requirement=("DEMAND", 1.0),
        k_star=q,
        family=family,
        union=union,
        never=frozenset([*c_ids, *d_ids]),
        backbone=frozenset(),
        truth_argument=(
            why + "  The c route carries the task but needs "
            f"{q + 1} components, so it appears in supports of size k*+1 and "
            "in none of size k*: it is FEASIBLE BUT ABOVE MINIMUM, and it is "
            "what distinguishes exclusion from F_min from structural "
            "infeasibility.  Each W_j is produced only by d_j and consumed by "
            "nothing, so steady state forces v_{d_j} = 0 and the decoys are in "
            "no support at any cardinality.  The family intersection is empty."
        ),
        notes=(
            "generated by matched_family(); its partner is "
            f"cal_matched_{'independent' if coupled else 'coupled'}_q{q}, "
            "which shares this counted universe BY NAME"),
    )


def matched_family_pair(q: int, *, n_decoys: int = 2) -> tuple[Fixture, Fixture]:
    """``(coupled, independent)`` at width ``q`` — the comparison to run."""
    return (matched_family(q, coupled=True, n_decoys=n_decoys),
            matched_family(q, coupled=False, n_decoys=n_decoys))


#: the widths the chapter compares.  Family size moves 2 -> 2**q while the
#: counted universe, k* and the union stay put.
MATCHED_PAIRS: tuple[tuple[Fixture, Fixture], ...] = tuple(
    matched_family_pair(q) for q in (4, 8, 12)
)
BY_NAME.update({f.name: f for pair in MATCHED_PAIRS for f in pair})
