"""The family enumerator's claim, checked against a brute-forced truth.

The adapter exists because ``find_alternative_activity_states`` states its own
completeness in a vocabulary this chapter cannot use: it writes
``exhausted_parsimony_optimal_alternatives`` for a ``cutoff`` as readily as for
an ``infeasible``, it cuts numerically-invalid candidates out of the search
space permanently, and it stores the active-set size in a field that means the
opposite thing for ``FU``/``BU`` than it does for ``NU``.

So the tests here do not check that the adapter agrees with the engine.  They
check what the adapter is allowed to claim, against a family derived from the
fixture itself by exact hypergraph reachability -- no solver, no tolerance, no
floats.  The engine's return dict is then *synthesised* from that truth, in the
exact shape ``alternative_states.py`` writes it, so a scenario can be posed
(complete run, capped run, pruned stop, invalid candidate) without a solve.

The two questions every test below is an instance of:

* does the run prove no further member exists?  Only then may ``A+`` shrink to
  ``A-``, and only then is a decoy *absent* rather than *not found*;
* if it does not, does the result say so in the guide's own words, and name the
  thing that stopped it?
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_family_enumerator import (  # noqa: E402
    EVIDENCE_STATES,
    PRUNED_TERMINAL_STATUSES,
    TIME_LIMITED_TERMINAL_STATUSES,
    active_reactions,
    apply_proof_resolve,
    attempts_needed_for_proof,
    audit_enumeration,
    no_good_cut,
    prove_exhaustion,
    support_id,
    verify_distinct_support_ids,
)
from census_fixtures import (  # noqa: E402
    F1,
    F5_EMPTY,
    matched_family,
)


# ---------------------------------------------------------------------------
# exact feasibility without a solver -- the same fixpoint the matched-family
# fixtures are checked with, kept local so this file's truth is its own.
# ---------------------------------------------------------------------------
def _producible(subset: set[str], fx) -> set[str]:
    """Every metabolite reachable from nothing using only ``subset``."""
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
    demand_stoich = fx.reactions[fx.requirement[0]][0]
    needed = {m for m, c in demand_stoich.items() if c < 0}
    return needed <= _producible(set(subset), fx)


def _brute_forced_family(fx) -> tuple[int, list[frozenset[str]]]:
    """``(k*, F_min)`` by exhaustive subset search at the smallest feasible size.

    Background reactions are not in ``fx.counted`` and are always available, so
    a subset here is a candidate support and nothing else.
    """
    background = set(fx.reactions) - set(fx.counted)
    for size in range(len(fx.counted) + 1):
        found = [
            frozenset(c)
            for c in itertools.combinations(fx.counted, size)
            if _carries(set(c) | background, fx)
        ]
        if found:
            return size, found
    raise AssertionError("no feasible subset at any cardinality")


# ---------------------------------------------------------------------------
# the engine's return dict, synthesised from a stated truth
# ---------------------------------------------------------------------------
def _alternative(
    members,
    counted,
    index: int,
    *,
    activity: str = "NU",
    status: str = "optimal",
    extra_active: frozenset[str] = frozenset(),
    n_total: int | None = None,
    objective: float | None = None,
) -> dict:
    """One ``valid_alternatives`` entry, in the engine's exact shape.

    ``NU`` is the NOT-use variable, so the reactions this solution USES are the
    ones whose variable came back at 0 -- ``reactions_with_target_var_off``.
    ``active_set_size`` is ``len(..._off)`` unconditionally, which is the engine's
    own formula and is why it means the active count for ``NU`` and the inactive
    count for ``FU``/``BU``.
    """
    used = set(members) | set(extra_active)
    off = sorted(used)
    on = sorted(set(counted) - used)
    if activity != "NU":
        on, off = off, on
    return {
        "alternative_index": index,
        "objective_value_milp": float(len(on)) if objective is None else objective,
        "status": status,
        "target_activity_type": activity,
        "target_activity_variables_values": {},
        "reactions_with_target_var_on": on,
        "reactions_with_target_var_off": off,
        "all_primals": {},
        "active_set_size": len(off),
        "nu_sum": float(len(on)),
        "total_reactions_considered": len(counted) if n_total is None else n_total,
        "min_plus_p_used": 0,
    }


def _engine_return(
    supports,
    counted,
    *,
    termination_reason: str,
    last_status: str | None,
    activity: str = "NU",
    n_invalid: int = 0,
    indices=None,
    alt_overrides=None,
) -> dict:
    alts = []
    for i, members in enumerate(supports):
        idx = indices[i] if indices is not None else i + 1
        kw = (alt_overrides or {}).get(i, {})
        alts.append(_alternative(members, counted, idx, activity=activity, **kw))
    return {
        "valid_alternatives": alts,
        "invalid_candidates": [
            {
                "attempt_index": 100 + j,
                "status": "optimal_validation_failed",
                "objective_value": 1.0,
                "violations": ["a constraint the primal does not satisfy"],
                "primals": {},
            }
            for j in range(n_invalid)
        ],
        "termination_reason": termination_reason,
        "last_terminating_status": last_status,
    }


def _complete_run(fx, family, **kw) -> dict:
    """The run that really did exhaust: every member, then a proved infeasible."""
    return _engine_return(
        family,
        fx.counted,
        termination_reason="exhausted_parsimony_optimal_alternatives",
        last_status="infeasible",
        **kw,
    )


def _audit(raw, fx, **kw):
    kw.setdefault("max_attempts_requested", 4096)
    return audit_enumeration(raw, counted=fx.counted, case_id=fx.name, **kw)


assert prove_exhaustion is not None  # imported for the section-9 tests


# ===========================================================================
# 1. a complete enumeration, checked against the brute-forced family
# ===========================================================================
@pytest.mark.parametrize("q", [1, 2, 3])
@pytest.mark.parametrize("coupled", [True, False])
def test_a_complete_enumeration_returns_the_brute_forced_family(q, coupled):
    fx = matched_family(q, coupled=coupled)
    k, family = _brute_forced_family(fx)
    assert k == fx.k_star, "the fixture's own truth must hold first"

    out = _audit(_complete_run(fx, family), fx)

    assert out.family_complete is True
    assert out.completeness_state == "proof-complete"
    assert out.terminal_state == "exhausted:infeasible"
    assert out.defects == []
    assert len(out.supports) == len(family)
    assert {frozenset(s.members) for s in out.supports} == set(family)
    assert out.k_star == fx.k_star
    assert out.union == fx.union


@pytest.mark.parametrize("q", [1, 2, 3])
@pytest.mark.parametrize("coupled", [True, False])
def test_the_support_ids_are_distinct_and_order_free(q, coupled):
    """The no-good cuts exist to make this true; the adapter checks it."""
    fx = matched_family(q, coupled=coupled)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family), fx)

    assert len(set(out.support_ids)) == len(out.support_ids) == len(family)
    assert verify_distinct_support_ids(out.supports) == {}
    # order-free: the id of a support does not depend on how it was listed
    for s in out.supports:
        assert s.support_id == support_id(frozenset(reversed(sorted(s.members))))


# ===========================================================================
# 2. only a proof lets A+ shrink -- "absent" versus "not found"
# ===========================================================================
@pytest.mark.parametrize("coupled", [True, False])
def test_a_proof_excludes_the_decoys_and_the_above_minimum_route(coupled):
    """With the family proved complete, a non-member is genuinely absent."""
    fx = matched_family(3, coupled=coupled)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family), fx)

    assert out.a_plus == out.a_minus == fx.union
    assert out.unresolved == frozenset()
    for non_member in fx.never:
        assert non_member not in out.a_plus, (
            f"{non_member} is proved outside F_min, so it must leave A+")


@pytest.mark.parametrize("coupled", [True, False])
def test_without_a_proof_nothing_is_excluded(coupled):
    """A capped enumeration excludes nothing: A+ is the whole counted universe.

    This is the difference the chapter is about.  The same support list, with
    the same union, licenses an exclusion in one run and none in the other --
    and the thing that changed is the evidence, not the answer.
    """
    fx = matched_family(3, coupled=coupled)
    _k, family = _brute_forced_family(fx)
    capped = _engine_return(
        family, fx.counted,
        termination_reason="max_attempts_reached", last_status=None)
    out = _audit(capped, fx, max_attempts_requested=len(family))

    assert out.family_complete is False
    assert out.a_minus == fx.union, "what was exhibited is still established"
    assert out.a_plus == frozenset(fx.counted)
    assert out.unresolved == frozenset(fx.counted) - fx.union
    for non_member in fx.never:
        assert non_member in out.a_plus, (
            f"{non_member} was never exhibited, but nothing here proves it out")


# ===========================================================================
# 3. the pruned-status refusal
# ===========================================================================
@pytest.mark.parametrize("status", sorted(PRUNED_TERMINAL_STATUSES))
def test_a_pruned_status_is_not_a_proof_however_the_engine_labels_it(status):
    """The engine writes exhaustion for ``cutoff``; the adapter refuses it.

    Twelve arms of the 2026-09-14 replay stopped exactly here and carried
    "family enumeration exhausted" while returning 4, 2 and 10 supports against
    a reference family of 10.
    """
    fx = matched_family(3, coupled=False)
    _k, family = _brute_forced_family(fx)
    raw = _engine_return(
        family, fx.counted,
        termination_reason="exhausted_parsimony_optimal_alternatives",
        last_status=status)
    out = _audit(raw, fx)

    assert out.engine_claimed_exhaustion is True, "the engine did claim it"
    assert out.family_complete is False, "the adapter does not"
    assert out.completeness_state == "lower bound"
    assert out.terminal_state == f"ambiguous_stop:{status}"
    assert status in out.completeness_reason
    assert out.a_plus == frozenset(fx.counted)


def test_the_engine_reading_stays_reproducible_as_a_labelled_diagnostic():
    """The old reading is available, and cannot be mistaken for the new one."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    raw = _engine_return(
        family, fx.counted,
        termination_reason="exhausted_parsimony_optimal_alternatives",
        last_status="cutoff")

    strict = _audit(raw, fx)
    legacy = _audit(raw, fx, accept_pruned_status_as_proof=True)

    assert strict.family_complete is False
    assert legacy.family_complete is True
    assert legacy.diagnostics["pruned_status_accepted_as_proof"] is True
    assert strict.diagnostics["pruned_status_accepted_as_proof"] is False


def test_suboptimal_is_not_optimal():
    """Gurobi's SUBOPTIMAL is a feasible point, not a proved optimum.

    The engine's C0 branch accepts ``("optimal", "suboptimal")`` alike; only the
    first of those proves the maximum under the cuts is below the floor.
    """
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    proved = _engine_return(
        family, fx.counted,
        termination_reason="exhausted_parsimony_optimal_alternatives",
        last_status="optimal")
    unproved = _engine_return(
        family, fx.counted,
        termination_reason="exhausted_parsimony_optimal_alternatives",
        last_status="suboptimal")

    assert _audit(proved, fx).completeness_state == "proof-complete"
    assert _audit(unproved, fx).completeness_state == "lower bound"


# ===========================================================================
# 4. the budget is stated, not inferred
# ===========================================================================
def test_attempts_needed_for_proof_is_one_more_than_the_family():
    assert attempts_needed_for_proof(0) == 1
    assert attempts_needed_for_proof(16) == 17
    assert attempts_needed_for_proof(4096) == 4097
    with pytest.raises(ValueError, match="must not be negative"):
        attempts_needed_for_proof(-1)


@pytest.mark.parametrize("q", [3, 4])
def test_a_budget_stop_names_the_budget_and_what_a_proof_needed(q):
    fx = matched_family(q, coupled=False)
    _k, family = _brute_forced_family(fx)
    assert len(family) == 2 ** q
    budget = 3
    raw = _engine_return(
        family[:budget], fx.counted,
        termination_reason="max_attempts_reached", last_status=None)
    out = _audit(raw, fx, max_attempts_requested=budget,
                 expected_family_size=len(family))

    assert out.budget_exhausted is True
    assert out.terminal_state == "budget:max_attempts"
    assert out.completeness_state == "lower bound"
    assert out.attempts_needed_for_proof == 2 ** q + 1
    assert out.budget_was_proof_eligible is False
    assert str(budget) in out.completeness_reason
    assert str(2 ** q + 1) in out.completeness_reason


def test_a_budget_wide_enough_is_reported_as_wide_enough():
    """Stated before the run, so 'did not exhaust' separates from 'was not allowed to'."""
    fx = matched_family(3, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family), fx,
                 max_attempts_requested=len(family) + 1,
                 expected_family_size=len(family))
    assert out.budget_was_proof_eligible is True
    assert out.budget_exhausted is False
    assert out.family_complete is True


def test_the_attempt_count_is_a_lower_bound_and_says_so():
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family, n_invalid=2), fx)
    # four members, two invalid candidates, one terminating solve
    assert out.attempts_observed_lower_bound == len(family) + 2 + 1
    assert "LOWER bound" in out.diagnostics["attempt_accounting"]

    capped = _engine_return(
        family[:2], fx.counted,
        termination_reason="max_attempts_reached", last_status=None)
    assert _audit(capped, fx).attempts_observed_lower_bound == 2


# ===========================================================================
# 5. the defects that void a proof
# ===========================================================================
def test_a_repeated_support_voids_the_proof():
    """A cut that did not bind means the enumeration cannot be exhaustive."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, [*family, family[0]]), fx)

    assert out.family_complete is False
    assert out.completeness_state == "partial inventory"
    assert any("no-good cut" in d for d in out.defects)
    assert out.diagnostics["duplicate_full_active_sets"]
    # the members already exhibited still stand
    assert out.a_minus == fx.union


def test_a_projection_collapse_is_recorded_but_does_not_void_the_proof():
    """Two solutions differing only outside J are one support, not a defect.

    The family over J is the set of distinct projections, so completeness
    survives; what does not survive is any cost claim that reads the attempt
    count as the family size.
    """
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    counted_plus = (*fx.counted, "BG_ONLY")
    raw = _engine_return(
        [*family, family[0]], counted_plus,
        termination_reason="exhausted_parsimony_optimal_alternatives",
        last_status="infeasible",
        alt_overrides={len(family): {"extra_active": frozenset({"BG_ONLY"})}})
    out = audit_enumeration(raw, counted=fx.counted, case_id=fx.name,
                            max_attempts_requested=64)

    assert out.family_complete is True
    assert out.defects == []
    assert out.diagnostics["projection_collapsed_pairs"] == 1
    assert "overcounts" in out.diagnostics["projection_collapse_note"]


def test_a_binary_left_between_zero_and_one_is_caught():
    """|on| + |off| short of the objective width means a fractional witness."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(
        _complete_run(fx, family,
                      alt_overrides={0: {"n_total": len(fx.counted) + 1}}), fx)

    assert out.family_complete is False
    assert out.completeness_state == "partial inventory"
    assert any("strictly between" in d for d in out.defects)
    assert out.diagnostics["alternatives_with_non_integral_binaries"] == [0]


def test_an_objective_that_disagrees_with_its_own_binaries_is_caught():
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family, alt_overrides={1: {"objective": 0.0}}), fx)

    assert out.family_complete is False
    assert any("disagrees with their own binary count" in d for d in out.defects)
    assert out.diagnostics["alternatives_with_objective_binary_mismatch"] == [1]


def test_mixed_cardinality_at_min_plus_p_zero_is_a_defect():
    """Every member of F_min has the same size; two sizes means a lost baseline."""
    fx = matched_family(3, coupled=False)
    _k, family = _brute_forced_family(fx)
    bigger = frozenset({*family[0], "d1"})
    out = _audit(_complete_run(fx, [*family, bigger]), fx)

    assert out.family_complete is False
    assert any("different sizes" in d for d in out.defects)
    assert out.diagnostics["support_sizes"] == [3, 4]


def test_a_restarted_alternative_index_is_a_defect():
    """The visible trace of ``solutions_found.clear()`` after a smaller minimum."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family, indices=[1, 2, 1, 2]), fx)

    assert out.family_complete is False
    assert any("restarts" in d for d in out.defects)
    assert out.diagnostics["alternative_indices_monotone"] is False


def test_an_invalid_candidate_voids_the_proof_but_keeps_the_supports():
    """Its cut removed a pattern from the search without disproving it."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family, n_invalid=1), fx)

    assert out.family_complete is False
    assert out.completeness_state == "partial inventory"
    assert out.diagnostics["n_invalid_candidates_cut"] == 1
    assert any("without disproving it" in d for d in out.defects)
    assert len(out.supports) == len(family)
    assert out.a_minus == fx.union


# ===========================================================================
# 6. reading the right field -- NU is the NOT-use variable
# ===========================================================================
@pytest.mark.parametrize("activity", ["NU", "FU", "BU"])
def test_the_active_set_is_read_from_the_field_that_encoding_uses(activity):
    fx = matched_family(2, coupled=False)
    members = frozenset({"a1", "b2"})
    alt = _alternative(members, fx.counted, 1, activity=activity)
    assert active_reactions(alt, activity) == members


def test_reading_the_nu_field_as_a_use_variable_returns_the_complement():
    """The trap, stated: the same entry read wrongly is its own complement."""
    fx = matched_family(2, coupled=False)
    members = frozenset({"a1", "b2"})
    alt = _alternative(members, fx.counted, 1, activity="NU")

    assert active_reactions(alt, "NU") == members
    assert active_reactions(alt, "FU") == frozenset(fx.counted) - members
    # and the stored field is the engine's own formula, right only for NU
    assert alt["active_set_size"] == len(members)


def test_an_unknown_activity_variable_type_is_refused():
    alt = _alternative(frozenset({"a1"}), ("a1", "b1"), 1)
    with pytest.raises(ValueError, match="FU, BU or NU"):
        active_reactions(alt, "XX")


# ===========================================================================
# 7. the edge states: empty support versus infeasible case
# ===========================================================================
def test_an_empty_support_is_an_established_answer_not_a_failure():
    """k* = 0 and A* = {} is a result; it must not read as 'nothing found'."""
    fx = F5_EMPTY
    _k, family = _brute_forced_family(fx)
    assert family == [frozenset()], "background alone satisfies the requirement"

    out = _audit(_complete_run(fx, family), fx)
    assert out.family_complete is True
    assert out.completeness_state == "proof-complete"
    assert out.k_star == 0
    assert out.support_ids == ["<empty>"]
    assert out.union == frozenset()
    assert out.a_plus == frozenset()


def test_an_infeasible_case_is_a_proof_eligible_absence():
    raw = _engine_return([], ("a", "b"),
                         termination_reason="exhausted_parsimony_optimal_alternatives",
                         last_status="infeasible")
    out = audit_enumeration(raw, counted=("a", "b"), case_id="f5b",
                            max_attempts_requested=8)

    assert out.completeness_state == "proof-eligible infeasible"
    assert out.family_complete is True
    assert out.supports == []
    assert out.a_plus == frozenset()
    assert out.k_star is None


def test_no_support_on_a_pruned_status_is_unresolved_not_absent():
    """Failure to find is not infeasibility -- the guide's 6.5 distinction."""
    raw = _engine_return([], ("a", "b"),
                         termination_reason="exhausted_parsimony_optimal_alternatives",
                         last_status="cutoff")
    out = audit_enumeration(raw, counted=("a", "b"), case_id="f5b",
                            max_attempts_requested=8)

    assert out.completeness_state == "unresolved"
    assert out.family_complete is False
    assert "failure to find, not an absence" in out.completeness_reason
    assert out.a_plus == frozenset({"a", "b"})


def test_an_infeasible_first_solve_after_an_invalid_candidate_is_unresolved():
    """A cut candidate means the emptiness proved is the cut polytope's."""
    raw = _engine_return([], ("a", "b"),
                         termination_reason="exhausted_parsimony_optimal_alternatives",
                         last_status="infeasible", n_invalid=1)
    out = audit_enumeration(raw, counted=("a", "b"), case_id="f5b",
                            max_attempts_requested=8)
    assert out.completeness_state == "unresolved"
    assert out.family_complete is False


# ===========================================================================
# 8. the time limit is its own state
# ===========================================================================
@pytest.mark.parametrize("status", sorted(TIME_LIMITED_TERMINAL_STATUSES))
def test_a_time_limit_is_time_limited_feasible(status):
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    raw = _engine_return(family[:2], fx.counted,
                         termination_reason=status, last_status=status)
    out = _audit(raw, fx)

    assert out.completeness_state == "time-limited feasible"
    assert out.family_complete is False
    assert out.terminal_state == f"stopped:{status}"


def test_an_integer_cut_failure_is_named():
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    raw = _engine_return(family[:1], fx.counted,
                         termination_reason="integer_cut_failed",
                         last_status=None)
    out = _audit(raw, fx)
    assert out.terminal_state == "integer_cut_failed"
    assert out.family_complete is False
    assert out.completeness_state == "lower bound"


# ===========================================================================
# 9. the proof re-solve — the only route to proof-complete on this engine
# ===========================================================================
class _Rxn:
    def __init__(self, rid):
        self.id = rid
        self.not_use_variable_name = f"NU_{rid}"
        self.forward_use_variable_name = f"FU_{rid}"
        self.backward_use_variable_name = f"BU_{rid}"


class _Reactions:
    def __init__(self, ids):
        self._by_id = {r: _Rxn(r) for r in ids}

    def get_by_id(self, rid):
        return self._by_id[rid]


class _Model:
    def __init__(self, ids):
        self.reactions = _Reactions(ids)


def test_the_no_good_cut_excludes_its_own_support_and_nothing_else():
    """The engine does not return its cuts, so they are rebuilt; check the maths.

    ``sum_{NU=0} NU - sum_{NU=1} NU >= 1 - |{NU=1}|``.  At the accepted
    pattern the left side is exactly one below the bound; at any other pattern
    at least one variable has moved and it is not.
    """
    ids = ["a1", "b1", "a2", "b2"]
    nu = {r: f"NU_{r}" for r in ids}
    members = frozenset({"a1", "b2"})
    cut = no_good_cut(members, ids, nu, name="C0")

    def value(pattern):
        """sum of the cut expression at a given ACTIVE set."""
        return sum(
            coeff * (0.0 if r in pattern else 1.0)
            for r, coeff in ((r, cut.expression[nu[r]]) for r in ids))

    assert cut.lb == 1 - 2  # two reactions outside the support
    assert value(members) < cut.lb, "the accepted pattern must be excluded"
    for other in (frozenset({"a1", "a2"}), frozenset({"b1", "b2"}),
                  frozenset({"b1", "a2"}), frozenset(ids), frozenset()):
        if other == members:
            continue
        assert value(other) >= cut.lb, f"{sorted(other)} must survive the cut"


def test_the_cut_names_the_right_variables():
    ids = ["x", "y", "z"]
    nu = {r: f"NU_{r}" for r in ids}
    cut = no_good_cut(frozenset({"x"}), ids, nu, name="C")
    assert cut.expression == {"NU_x": 1.0, "NU_y": -1.0, "NU_z": -1.0}
    assert cut.lb == -1.0


@pytest.mark.parametrize("activity,attr", [
    ("NU", "not_use_variable_name"),
    ("FU", "forward_use_variable_name"),
    ("BU", "backward_use_variable_name"),
])
def test_the_proof_resolve_reads_the_encoding_s_own_variable(activity, attr,
                                                             monkeypatch):
    """A proof built on the wrong variable proves something else."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family, activity=activity), fx,
                 activity_variable_type=activity)
    seen = {}

    def fake(**kw):
        seen["cuts"] = kw["additional_constraints_for_base"]
        return {"valid_alternatives": [], "invalid_candidates": [],
                "termination_reason": "x", "last_terminating_status": "infeasible"}

    import census_family_enumerator as cfe
    monkeypatch.setattr(
        "stoika.analysis.parsimony.reaction_activity.alternative_states."
        "find_alternative_activity_states", fake, raising=False)
    proof = cfe.prove_exhaustion(
        _Model(fx.counted), fx.counted, out.supports,
        solver_config=_Cfg(), solver_prototype=object(),
        activity_variable_type=activity)
    assert proof["state"] == "proved"
    prefix = {"NU": "NU_", "FU": "FU_", "BU": "BU_"}[activity]
    for cut in seen["cuts"]:
        assert all(v.startswith(prefix) for v in cut.expression)


class _Cfg:
    """The shape prove_exhaustion needs of a SolverConfig."""

    def __init__(self, params=None):
        self.solver_specific_params = dict(params or {"gurobi": {}})

    def model_copy(self, deep=False):
        return _Cfg({k: dict(v) for k, v in self.solver_specific_params.items()})


def _proof_with(monkeypatch, fx, supports, raw):
    import census_family_enumerator as cfe

    monkeypatch.setattr(
        "stoika.analysis.parsimony.reaction_activity.alternative_states."
        "find_alternative_activity_states", lambda **kw: raw, raising=False)
    return cfe.prove_exhaustion(
        _Model(fx.counted), fx.counted, supports,
        solver_config=_Cfg(), solver_prototype=object())


def test_an_optimum_below_z_star_proves_the_family_complete(monkeypatch):
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family), fx)
    z = out.supports[0].objective_value
    raw = _engine_return([frozenset({"d1"})], fx.counted,
                         termination_reason="max_attempts_reached",
                         last_status=None,
                         alt_overrides={0: {"objective": z - 1.0}})
    raw["valid_alternatives"][0]["status"] = "optimal"
    proof = _proof_with(monkeypatch, fx, out.supports, raw)

    assert proof["state"] == "proved"
    assert proof["n_cuts"] == len(family)
    assert proof["presolve"] == 0, "a certificate may not rest on presolve"
    assert "no support of cardinality k* remains" in proof["reading"]


def test_an_optimum_at_z_star_means_a_member_was_missed(monkeypatch):
    """The decisive failure the re-solve exists to catch."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family[:2]), fx)
    z = out.supports[0].objective_value
    missed = family[2]
    raw = _engine_return([missed], fx.counted,
                         termination_reason="max_attempts_reached",
                         last_status=None, alt_overrides={0: {"objective": z}})
    raw["valid_alternatives"][0]["status"] = "optimal"
    proof = _proof_with(monkeypatch, fx, out.supports, raw)

    assert proof["state"] == "member_missed"
    assert set(proof["missed_support"]) == set(missed)
    assert "hiding one" in proof["reading"]


def test_an_infeasible_re_solve_proves_it_more_strongly(monkeypatch):
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family), fx)
    raw = _engine_return([], fx.counted, termination_reason="x",
                         last_status="infeasible")
    proof = _proof_with(monkeypatch, fx, out.supports, raw)
    assert proof["state"] == "proved"
    assert "infeasible" in proof["reading"]


def test_a_pruned_re_solve_decides_nothing(monkeypatch):
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family), fx)
    raw = _engine_return([], fx.counted, termination_reason="x",
                         last_status="cutoff")
    proof = _proof_with(monkeypatch, fx, out.supports, raw)
    assert proof["state"] == "inconclusive"


def test_a_proof_lifts_a_cutoff_stop_to_proof_complete():
    """The measured case: 16 of 16 supports, terminated on cutoff.

    Without the re-solve this run reports a lower bound, because the engine
    sets Cutoff = z* - eps from iteration 2 and so never gets the chance to
    prove infeasibility.  The engine's status did not change; the evidence did.
    """
    fx = matched_family(3, coupled=False)
    _k, family = _brute_forced_family(fx)
    raw = _engine_return(family, fx.counted,
                         termination_reason="exhausted_parsimony_optimal_alternatives",
                         last_status="cutoff")
    out = _audit(raw, fx)
    assert out.completeness_state == "lower bound"

    apply_proof_resolve(out, {"state": "proved", "n_cuts": len(family),
                              "reading": "the maximum is below z*"})
    assert out.family_complete is True
    assert out.completeness_state == "proof-complete"
    assert out.terminal_state == "exhausted:proof_resolve"
    assert "cutoff" in out.completeness_reason
    assert out.a_plus == out.a_minus == fx.union
    for non_member in fx.never:
        assert non_member not in out.a_plus


def test_a_proof_cannot_launder_an_audit_defect():
    """The cut polytope is only the supports' if the supports are sound."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family, n_invalid=1), fx)
    assert out.defects

    apply_proof_resolve(out, {"state": "proved", "n_cuts": len(family),
                              "reading": "the maximum is below z*"})
    assert out.family_complete is False
    assert out.completeness_state == "partial inventory"
    assert "the cut polytope is not the one" in out.completeness_reason


def test_a_missed_member_downgrades_and_says_so():
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family[:2]), fx)
    apply_proof_resolve(out, {
        "state": "member_missed", "n_cuts": 2,
        "reading": "a pattern at sigma NU = 11 >= z* = 11 still exists",
        "missed_support": sorted(family[2])})
    assert out.completeness_state == "partial inventory"
    assert out.terminal_state == "incomplete:member_missed"
    assert any("hiding a member" in d for d in out.defects)
    assert out.family_complete is False


def test_the_proof_refuses_an_ambiguous_z_star(monkeypatch):
    """Supports at two objective values mean the baseline moved; no proof."""
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family,
                               alt_overrides={0: {"objective": 3.0}}), fx)
    proof = _proof_with(monkeypatch, fx, out.supports, {})
    assert proof["state"] == "ambiguous_z_star"
    assert proof["ran"] is False


def test_the_proof_is_not_attempted_without_supports(monkeypatch):
    fx = matched_family(2, coupled=False)
    proof = _proof_with(monkeypatch, fx, [], {})
    assert proof["state"] == "no_supports_to_cut"


def test_the_json_carries_the_proof_re_solve():
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    out = _audit(_complete_run(fx, family), fx)
    assert out.to_json()["proof_resolve"] == {}
    apply_proof_resolve(out, {"state": "proved", "n_cuts": 4,
                              "reading": "r", "solver_status": "optimal"})
    d = out.to_json()
    assert d["proof_resolve"]["state"] == "proved"
    assert d["completeness_state"] == "proof-complete"
    import json

    json.loads(json.dumps(d))


# ===========================================================================
# 10. the declared vocabulary, and the serialised contract
# ===========================================================================
def test_every_reachable_completeness_state_is_in_the_declared_vocabulary():
    fx = matched_family(2, coupled=False)
    _k, family = _brute_forced_family(fx)
    scenarios = [
        _complete_run(fx, family),
        _complete_run(fx, family, n_invalid=1),
        _engine_return(family, fx.counted,
                       termination_reason="exhausted_parsimony_optimal_alternatives",
                       last_status="cutoff"),
        _engine_return(family[:1], fx.counted,
                       termination_reason="max_attempts_reached", last_status=None),
        _engine_return(family[:1], fx.counted,
                       termination_reason="time_limit", last_status="time_limit"),
        _engine_return([], fx.counted,
                       termination_reason="exhausted_parsimony_optimal_alternatives",
                       last_status="infeasible"),
        _engine_return([], fx.counted,
                       termination_reason="max_attempts_reached", last_status=None),
    ]
    seen = {_audit(r, fx).completeness_state for r in scenarios}
    assert seen <= EVIDENCE_STATES
    assert len(seen) == 6, f"expected all six states to be reachable, got {seen}"


def test_the_json_carries_the_claim_and_what_backs_it():
    fx = F1
    _k, family = _brute_forced_family(fx)
    assert len(family) == 16 and _k == 4, "F1's stated truth"
    out = _audit(_complete_run(fx, family), fx, expected_family_size=16)
    d = out.to_json()

    assert d["family_complete"] is True
    assert d["completeness_state"] == "proof-complete"
    assert d["n_supports"] == 16
    assert d["k_star"] == 4
    assert d["n_a_minus"] == d["n_a_plus"] == 8
    assert d["n_d_union"] == 0
    assert d["attempts_needed_for_proof"] == 17
    assert d["defects"] == []
    # every field a caption would quote is present and JSON-serialisable
    import json

    json.loads(json.dumps(d))


def test_the_union_is_never_mistaken_for_a_support():
    """One entry holding A* is what maxflip and the scan return; it is not F_min.

    The adapter cannot prevent a caller handing it a union, but the audit makes
    the substitution visible: a single support equal to the whole union, at a
    cardinality the fixture's k* refutes.
    """
    fx = matched_family(3, coupled=False)
    raw = _complete_run(fx, [fx.union])
    out = _audit(raw, fx)

    assert len(out.supports) == 1
    assert out.k_star == len(fx.union) == 6
    assert out.k_star != fx.k_star, (
        "a union presented as a support reports a cardinality the truth refutes")
