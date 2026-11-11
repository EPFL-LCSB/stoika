#!/usr/bin/env python
"""A family enumerator for CENSUS, and the audit that makes its claim readable.

Why this file exists
--------------------
The registry contains **no family enumerator**.  ``expansion``,
``max_coverage``, ``convergence_kbest`` and ``exhaustive_enumeration`` all stop
on a UNION criterion -- the Layer-2 early exit at ``strategy_runners.py:3155``
fires once every candidate has been active at least once -- so they are union
discovery with support witnesses; ``backbone.*`` returns a partition; and
``superset.maxflip`` and ``superset.per_reaction_scan`` put the UNION in their
single entry and say so in the engine.  The chapter's central contrast, between
closing a union and enumerating a family, therefore has nothing to compare
against until a family enumerator exists.

:func:`stoika.analysis.parsimony.reaction_activity.alternative_states.find_alternative_activity_states`
is the one primitive in the repository that really does enumerate: it solves
``max sigma NU`` and adds a no-good cut on each accepted solution, so successive
solutions are distinct minimum-cardinality supports.  It is not wrapped here to
add search power.  It is wrapped to make its **evidence state** legible, because
the raw return dict states its own completeness in a way this chapter cannot
use:

1. ``termination_reason == "exhausted_parsimony_optimal_alternatives"`` is
   written for ``infeasible`` **and for ``cutoff``** (``alternative_states.py``
   :1282-1296), on the argument that a pruned tree is a proof.  Mathematically a
   Gurobi ``CUTOFF`` does mean "no solution better than the cutoff exists"; in
   this repository, measured, it does not survive as evidence.  Twelve arms of
   the 2026-09-14 replay stopped at ``ambiguous_stop:cutoff`` while carrying
   "family enumeration exhausted", and returned **4, 2 and 10 supports against a
   reference family of 10**.  A status that has been observed accompanying a
   two-thirds-short answer is not a proof no further member exists, which is
   what the guide's *was complete* verb requires.  So this module accepts only
   ``infeasible`` and a proven ``optimal`` below the parsimony floor, and
   downgrades everything else -- ``cutoff`` included -- to a lower bound, saying
   which status caused the downgrade.
2. A numerically-invalid candidate is cut permanently (``A. NUMERICALLY-INVALID
   -> store, cut, continue``).  The cut removes a pattern from the search space
   without disproving it, so a later ``infeasible`` proves the *cut* polytope is
   empty, not the family.  Any invalid candidate therefore voids the proof here,
   while the supports already listed stand.
3. ``max_attempts`` is consumed by the loop head directly -- there is no
   ``K_EFFECTIVE = min(K, 2*|J|, k_hard_cap)`` narrowing on this path, unlike
   the registry strategies -- so a budget stop is exactly and only a budget
   stop, and proving exhaustion needs ``|F_min| + 1`` attempts: one per member
   plus the one that comes back infeasible.  That number is reported before the
   run, so "did not exhaust" can be told apart from "was not allowed to".
4. ``active_set_size`` is ``len(reactions_with_target_var_off)``.  For ``NU``
   that is right -- ``NU = 0`` means the reaction IS used -- and for ``FU``/
   ``BU`` it is the count of the INACTIVE ones.  Reading the same field for all
   three is how a support becomes its own complement.
5. **``proof-complete`` is unreachable through this engine path as shipped**,
   which is (1) one level deeper.  From the first accepted solution onward the
   loop sets ``BestObjStop = Cutoff = z* - eps`` on EVERY iteration
   (:1083-1097), so when the accumulated cuts empty the parsimony-optimal
   region the solver prunes the tree and returns ``cutoff`` -- it is never
   given the chance to prove infeasibility.  Measured on 2026-09-25: the
   enumerator returned 2 of 2 and 16 of 16 supports on the matched pair,
   exactly the analytic family both times, and terminated on ``cutoff`` both
   times.  A correct and complete enumeration could not say so.

   :func:`prove_exhaustion` closes that.  The engine leaves iteration 1 clean
   -- ``BestObjStop``/``Cutoff`` are unset until ``z*`` is known -- so one
   extra call with ``max_attempts=1`` and the accumulated no-good cuts
   re-supplied as base constraints re-solves ``max sigma NU`` with nothing
   pruning it.  If that optimum is strictly below ``z*``, no parsimony-optimal
   support remains and the family is proved complete; if it reaches ``z*``, the
   enumeration missed a member and the cutoff was hiding it.  One solve, no
   reimplementation, and the certificate does not rest on presolve.

What the audit checks
---------------------
Every check below is on the returned object, never on a claim about it:

* **distinct support ids** -- the point of the no-good cuts.  A repeated full
  active set means a cut did not bind, and voids the proof;
* **integral witnesses** -- ``|on| + |off|`` must equal the objective width, and
  for ``NU`` the objective value must equal ``|on|``.  A shortfall is a binary
  the solver left between 0 and 1;
* **one cardinality** -- at ``min_plus_p = 0`` every member of ``F_min`` has the
  same size, so a mixed inventory means the baseline moved and the earlier
  members were silently discarded;
* **monotone indices** -- ``alternative_index`` restarts at 1 when a smaller
  minimum is discovered and ``solutions_found`` is cleared, which is the visible
  trace of that discard;
* **no invalid candidates** -- see (2) above.

Nothing here re-implements enumeration, and nothing here turns a weaker result
into a stronger one: the only direction this module moves a claim is down.

Usage
-----
:func:`audit_enumeration` is a pure function of the raw dict and is what the
tests exercise -- no solver, no model, no floats beyond the ones the engine
would have written.  :func:`enumerate_family` is the thin part that runs, and
:func:`no_good_cut` is pure and tested too.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import time
from typing import Any, Literal, Mapping, Sequence

REPO = Path(__file__).resolve().parents[2]


# ---------------------------------------------------------------------------
# terminal-status vocabulary
# ---------------------------------------------------------------------------
#: Statuses on which the enumeration loop's stop is a *proof* that the cut
#: polytope holds no further parsimony-optimal solution.
#:
#: ``infeasible``  the accumulated no-good cuts emptied the feasible region.
#: ``optimal``     the C0 branch: the solver PROVED the maximum sigma NU under the
#:                 cuts is below the parsimony floor.  Proven optimality is the
#:                 whole content of the claim, so ``suboptimal`` is excluded --
#:                 Gurobi's SUBOPTIMAL means the returned point is feasible and
#:                 not proven optimal, and the engine's C0 branch accepts it
#:                 (``("optimal", "suboptimal")`` at :1322).
PROOF_ELIGIBLE_TERMINAL_STATUSES: frozenset[str] = frozenset({"infeasible", "optimal"})

#: Statuses the engine may present as exhaustion but which report a *pruned* or
#: *stopped* search.  ``cutoff`` is the one that matters: it is written into
#: ``termination_reason = "exhausted_parsimony_optimal_alternatives"`` alongside
#: ``infeasible``, and it is the status the twelve short arms carried.
PRUNED_TERMINAL_STATUSES: frozenset[str] = frozenset(
    {
        "cutoff",
        "objective_limit",
        "user_obj_limit",
        "inf_or_unbd",
        "suboptimal",
        "node_limit",
        "solution_limit",
        "iteration_limit",
        "numeric",
    }
)

#: Statuses that say the solver ran out of wall clock rather than of solutions.
TIME_LIMITED_TERMINAL_STATUSES: frozenset[str] = frozenset(
    {"time_limit", "time_limit_feasible", "aborted", "aborted_feasible", "interrupted"}
)

#: ``termination_reason`` written by the engine when the loop head, not the
#: solver, ended the search.
BUDGET_TERMINATION_REASON = "max_attempts_reached"

#: The declared evidence vocabulary of the publication guide (6.5, "State
#: evidence strength").  ``completeness_state`` takes one of these and nothing
#: else, so a Results sentence can be written straight off the field.
EVIDENCE_STATES: frozenset[str] = frozenset(
    {
        "proof-complete",
        "lower bound",
        "time-limited feasible",
        "unresolved",
        "partial inventory",
        "proof-eligible infeasible",
    }
)


def attempts_needed_for_proof(n_family: int) -> int:
    """Attempts required to *prove* a family of ``n_family`` members complete.

    One solve per member, plus the one that must come back infeasible after the
    last cut.  There is no ``K_EFFECTIVE`` narrowing on this path -- the loop
    head is a bare ``range(max_attempts)`` -- so this is the true budget, and a
    run given fewer attempts cannot prove completeness however it terminates.
    """
    if n_family < 0:
        raise ValueError(f"n_family must not be negative, got {n_family}")
    return n_family + 1


# ---------------------------------------------------------------------------
# one enumerated support
# ---------------------------------------------------------------------------
def active_reactions(
    alternative: Mapping[str, Any],
    activity_variable_type: Literal["FU", "BU", "NU"],
) -> frozenset[str]:
    """The reactions this alternative actually USES.

    ``NU`` is the not-use variable, so ``NU = 1`` means the reaction is off and
    the active set is ``reactions_with_target_var_off``.  ``FU``/``BU`` are
    use variables and the active set is ``reactions_with_target_var_on``.  The
    stored ``active_set_size`` field is ``len(..._off)`` unconditionally, so it
    is the active count for ``NU`` and the INACTIVE count for the other two;
    this function is the reason no caller has to remember that.
    """
    if activity_variable_type == "NU":
        key = "reactions_with_target_var_off"
    elif activity_variable_type in ("FU", "BU"):
        key = "reactions_with_target_var_on"
    else:
        raise ValueError(
            f"activity_variable_type must be FU, BU or NU, got "
            f"{activity_variable_type!r}"
        )
    return frozenset(alternative.get(key) or ())


def support_id(members: frozenset[str]) -> str:
    """A canonical, order-free, float-free name for one support."""
    return "+".join(sorted(members)) if members else "<empty>"


@dataclass(frozen=True)
class Support:
    """One enumerated support, as returned and as projected onto ``J``."""

    support_id: str
    members: frozenset[str]          # active reactions INSIDE the counted universe
    full_active: frozenset[str]      # active reactions over the whole objective set
    alternative_index: int
    solver_status: str
    objective_value: float | None
    n_target_var_on: int
    n_target_var_off: int
    total_reactions_considered: int

    @property
    def size(self) -> int:
        return len(self.members)

    def to_json(self) -> dict[str, Any]:
        return {
            "support_id": self.support_id,
            "members": sorted(self.members),
            "size": self.size,
            "alternative_index": self.alternative_index,
            "solver_status": self.solver_status,
            "objective_value": self.objective_value,
            "n_target_var_on": self.n_target_var_on,
            "n_target_var_off": self.n_target_var_off,
            "total_reactions_considered": self.total_reactions_considered,
        }


# ---------------------------------------------------------------------------
# the audited result
# ---------------------------------------------------------------------------
@dataclass
class FamilyEnumeration:
    """What the enumeration returned, and what it is allowed to claim.

    ``family_complete`` is deliberately NOT the engine's
    ``termination_reason``: it is true only when the loop stopped on a
    proof-eligible status AND the audit found no defect that voids the proof.
    ``union_complete`` is a strictly weaker flag and is set on the same
    evidence, because a family proof closes the union but a union closure never
    closes a family.
    """

    case_id: str
    method_id: str = "census.family_enumeration"
    counted: tuple[str, ...] = ()
    activity_variable_type: str = "NU"
    min_plus_p: int = 0

    supports: list[Support] = field(default_factory=list)
    k_star: int | None = None
    k_star_evidence: str = ""

    family_complete: bool = False
    union_complete: bool = False
    completeness_state: str = "unresolved"
    completeness_reason: str = ""

    terminal_state: str = ""
    engine_termination_reason: str | None = None
    engine_last_status: str | None = None
    engine_claimed_exhaustion: bool = False

    attempts_requested: int = 0
    attempts_observed_lower_bound: int = 0
    native_solves: int | None = None
    budget_exhausted: bool = False
    attempts_needed_for_proof: int | None = None
    budget_was_proof_eligible: bool | None = None

    proof_resolve: dict[str, Any] = field(default_factory=dict)

    defects: list[str] = field(default_factory=list)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    wall_sec: float = 0.0
    state: str = "ran"  # ran | error
    why: str = ""

    # -- derived sets ------------------------------------------------------
    @property
    def support_ids(self) -> list[str]:
        return [s.support_id for s in self.supports]

    @property
    def union(self) -> frozenset[str]:
        """``A*`` as far as this run establishes it: the union of what it found."""
        out: frozenset[str] = frozenset()
        for s in self.supports:
            out |= s.members
        return out

    @property
    def a_minus(self) -> frozenset[str]:
        """Every member here was exhibited in a returned support: established."""
        return self.union

    @property
    def a_plus(self) -> frozenset[str]:
        """Without a completeness proof every counted component stays possible.

        A capped enumeration excludes nothing.  Only a proved-complete family
        licenses ``A+ = A-``; otherwise ``A+`` is the whole counted universe,
        which is the cheapest sound outer bound and the honest one.
        """
        return self.union if self.family_complete else frozenset(self.counted)

    @property
    def unresolved(self) -> frozenset[str]:
        return self.a_plus - self.a_minus

    def to_json(self) -> dict[str, Any]:
        return {
            "case_id": self.case_id,
            "method_id": self.method_id,
            "state": self.state,
            "why": self.why,
            "counted": list(self.counted),
            "n_counted": len(self.counted),
            "activity_variable_type": self.activity_variable_type,
            "min_plus_p": self.min_plus_p,
            "n_supports": len(self.supports),
            "support_ids": self.support_ids,
            "supports": [s.to_json() for s in self.supports],
            "k_star": self.k_star,
            "k_star_evidence": self.k_star_evidence,
            "a_minus": sorted(self.a_minus),
            "n_a_minus": len(self.a_minus),
            "a_plus": sorted(self.a_plus),
            "n_a_plus": len(self.a_plus),
            "d_union": sorted(self.unresolved),
            "n_d_union": len(self.unresolved),
            "family_complete": self.family_complete,
            "union_complete": self.union_complete,
            "completeness_state": self.completeness_state,
            "completeness_reason": self.completeness_reason,
            "terminal_state": self.terminal_state,
            "engine_termination_reason": self.engine_termination_reason,
            "engine_last_status": self.engine_last_status,
            "engine_claimed_exhaustion": self.engine_claimed_exhaustion,
            "attempts_requested": self.attempts_requested,
            "attempts_observed_lower_bound": self.attempts_observed_lower_bound,
            "native_solves": self.native_solves,
            "budget_exhausted": self.budget_exhausted,
            "attempts_needed_for_proof": self.attempts_needed_for_proof,
            "budget_was_proof_eligible": self.budget_was_proof_eligible,
            "proof_resolve": dict(self.proof_resolve),
            "defects": list(self.defects),
            "diagnostics": dict(self.diagnostics),
            "wall_sec": round(self.wall_sec, 4),
        }


# ---------------------------------------------------------------------------
# the audit -- a pure function of the raw return dict
# ---------------------------------------------------------------------------
def verify_distinct_support_ids(supports: Sequence[Support]) -> dict[str, list[int]]:
    """Support ids that appear more than once, with the indices that carry them.

    Distinctness is the property the no-good cuts exist to enforce, so this is
    the check that says whether they bound.  It is run on the PROJECTED support
    (inside ``J``); :func:`audit_enumeration` runs the same test on the full
    active set, and the two disagree exactly when two genuinely different
    solutions differ only outside the counted universe.
    """
    seen: dict[str, list[int]] = {}
    for i, s in enumerate(supports):
        seen.setdefault(s.support_id, []).append(i)
    return {sid: idx for sid, idx in seen.items() if len(idx) > 1}


def audit_enumeration(
    raw: Mapping[str, Any],
    *,
    counted: Sequence[str],
    case_id: str,
    max_attempts_requested: int,
    activity_variable_type: Literal["FU", "BU", "NU"] = "NU",
    min_plus_p: int = 0,
    native_solves: int | None = None,
    expected_family_size: int | None = None,
    accept_pruned_status_as_proof: bool = False,
) -> FamilyEnumeration:
    """Turn one ``find_alternative_activity_states`` return into a claim.

    Parameters
    ----------
    raw
        The dict the engine returned: ``valid_alternatives``,
        ``invalid_candidates``, ``termination_reason``,
        ``last_terminating_status``.
    counted
        The counted universe ``J``.  Supports are projected onto it; anything
        outside is mandatory background and is not a member.
    max_attempts_requested
        What was asked for.  Recorded next to what a proof would have needed,
        so a budget stop is never read as an absence.
    expected_family_size
        ``|F_min|`` when the case has an analytic truth.  Used only to state in
        advance whether the budget could have sufficed; never to decide the
        outcome.
    accept_pruned_status_as_proof
        Default ``False``: the engine's own reading, restored so the difference
        stays reproducible as a labelled diagnostic.  Setting it ``True``
        stamps ``pruned_status_accepted_as_proof`` in the diagnostics, which is
        what a publication gate must refuse on.

    The only direction this function moves a claim is down.
    """
    counted_t = tuple(counted)
    counted_set = frozenset(counted_t)
    valid = list(raw.get("valid_alternatives") or [])
    invalid = list(raw.get("invalid_candidates") or [])
    reason = raw.get("termination_reason")
    status = raw.get("last_terminating_status")
    status_key = (status or "").strip().lower()

    out = FamilyEnumeration(
        case_id=case_id,
        counted=counted_t,
        activity_variable_type=activity_variable_type,
        min_plus_p=int(min_plus_p),
        attempts_requested=int(max_attempts_requested),
        native_solves=native_solves,
        engine_termination_reason=reason,
        engine_last_status=status,
        engine_claimed_exhaustion=(
            reason == "exhausted_parsimony_optimal_alternatives"
        ),
    )

    defects: list[str] = out.defects
    diag: dict[str, Any] = out.diagnostics

    # -- build the supports ------------------------------------------------
    supports: list[Support] = []
    full_ids: list[str] = []
    for alt in valid:
        full = active_reactions(alt, activity_variable_type)
        members = full & counted_set
        on = list(alt.get("reactions_with_target_var_on") or ())
        off = list(alt.get("reactions_with_target_var_off") or ())
        supports.append(
            Support(
                support_id=support_id(members),
                members=members,
                full_active=full,
                alternative_index=int(alt.get("alternative_index") or 0),
                solver_status=str(alt.get("status") or ""),
                objective_value=alt.get("objective_value_milp"),
                n_target_var_on=len(on),
                n_target_var_off=len(off),
                total_reactions_considered=int(
                    alt.get("total_reactions_considered") or (len(on) + len(off))
                ),
            )
        )
        full_ids.append(support_id(full))
    out.supports = supports

    # -- 1. distinct support ids ------------------------------------------
    dup_full = {
        sid: [i for i, x in enumerate(full_ids) if x == sid]
        for sid in set(full_ids)
        if full_ids.count(sid) > 1
    }
    dup_projected = verify_distinct_support_ids(supports)
    diag["duplicate_full_active_sets"] = {k: v for k, v in sorted(dup_full.items())}
    diag["duplicate_projected_support_ids"] = {
        k: v for k, v in sorted(dup_projected.items())
    }
    if dup_full:
        defects.append(
            f"repeated full active set on {len(dup_full)} id(s): a no-good cut "
            "did not bind, so the enumeration cannot be exhaustive"
        )
    #: Two distinct solutions that project to the same support differ only in
    #: background reactions.  That is not a defect -- the family over J is still
    #: the set of distinct projections -- but it means the attempt count and the
    #: family size are different quantities, which matters for any cost claim.
    projection_collapse = len(dup_projected) - len(dup_full)
    diag["projection_collapsed_pairs"] = max(projection_collapse, 0)
    if projection_collapse > 0:
        diag["projection_collapse_note"] = (
            "distinct alternatives projected onto the same support: they differ "
            "only outside the counted universe, so |alternatives| overcounts "
            "|F_min| here"
        )

    # -- 2. integral witnesses --------------------------------------------
    non_integral = []
    objective_mismatch = []
    for i, s in enumerate(supports):
        if s.n_target_var_on + s.n_target_var_off != s.total_reactions_considered:
            non_integral.append(i)
        if (
            activity_variable_type == "NU"
            and s.objective_value is not None
            and abs(float(s.objective_value) - s.n_target_var_on) > 0.5
        ):
            objective_mismatch.append(i)
    diag["alternatives_with_non_integral_binaries"] = non_integral
    diag["alternatives_with_objective_binary_mismatch"] = objective_mismatch
    if non_integral:
        defects.append(
            f"{len(non_integral)} alternative(s) left a binary strictly between "
            "0 and 1: the witness is not a support"
        )
    if objective_mismatch:
        defects.append(
            f"{len(objective_mismatch)} alternative(s) report an objective that "
            "disagrees with their own binary count by more than half a unit"
        )

    # -- 3. one cardinality at min_plus_p = 0 ------------------------------
    sizes = sorted({s.size for s in supports})
    diag["support_sizes"] = sizes
    if supports:
        out.k_star = min(sizes)
        out.k_star_evidence = (
            "smallest returned support; the enumeration fixes sigma NU at its "
            "optimum, so every returned member is minimum-cardinality"
        )
    if min_plus_p == 0 and len(sizes) > 1:
        defects.append(
            f"supports of {len(sizes)} different sizes {sizes} at min_plus_p=0: "
            "the baseline moved mid-run and earlier members were discarded"
        )

    # -- 4. monotone alternative indices -----------------------------------
    idx = [s.alternative_index for s in supports]
    monotone = all(b > a for a, b in zip(idx, idx[1:], strict=False))
    diag["alternative_indices"] = idx
    diag["alternative_indices_monotone"] = monotone
    if idx and not monotone:
        defects.append(
            "alternative_index restarts: a smaller minimum was found mid-run "
            "and solutions_found was cleared, so the attempts before the reset "
            "bought nothing"
        )

    # -- 5. no invalid candidate was cut -----------------------------------
    diag["n_invalid_candidates_cut"] = len(invalid)
    diag["invalid_candidate_statuses"] = sorted(
        {str(c.get("status") or "") for c in invalid}
    )
    if invalid:
        defects.append(
            f"{len(invalid)} numerically-invalid candidate(s) were cut: each cut "
            "removes a pattern from the search space without disproving it, so "
            "a later infeasibility proves the cut polytope empty, not the family"
        )

    # -- budget accounting --------------------------------------------------
    out.attempts_observed_lower_bound = (
        len(valid)
        + len(invalid)
        + (1 if reason != BUDGET_TERMINATION_REASON else 0)
    )
    out.budget_exhausted = reason == BUDGET_TERMINATION_REASON
    if expected_family_size is not None:
        need = attempts_needed_for_proof(int(expected_family_size))
        out.attempts_needed_for_proof = need
        out.budget_was_proof_eligible = max_attempts_requested >= need
        diag["expected_family_size"] = int(expected_family_size)
    diag["attempt_accounting"] = (
        "attempts_observed_lower_bound = valid + invalid + (1 if the loop broke "
        "on a non-solution); it is a LOWER bound because a baseline reset spends "
        "attempts whose solutions are then discarded.  native_solves, when "
        "present, is measured rather than derived."
    )

    # -- terminal state and the claim --------------------------------------
    proof_eligible_status = status_key in PROOF_ELIGIBLE_TERMINAL_STATUSES
    pruned_status = status_key in PRUNED_TERMINAL_STATUSES
    time_limited = status_key in TIME_LIMITED_TERMINAL_STATUSES
    diag["pruned_status_accepted_as_proof"] = bool(accept_pruned_status_as_proof)
    diag["status_classification"] = (
        "proof-eligible"
        if proof_eligible_status
        else "pruned"
        if pruned_status
        else "time-limited"
        if time_limited
        else "unclassified"
    )

    if out.budget_exhausted:
        out.terminal_state = "budget:max_attempts"
    elif reason == "integer_cut_failed":
        out.terminal_state = "integer_cut_failed"
    elif out.engine_claimed_exhaustion and proof_eligible_status:
        out.terminal_state = f"exhausted:{status_key}"
    elif out.engine_claimed_exhaustion:
        out.terminal_state = f"ambiguous_stop:{status_key or 'unknown'}"
    elif time_limited:
        out.terminal_state = f"stopped:{status_key}"
    else:
        out.terminal_state = f"stopped:{status_key or reason or 'unknown'}"

    proof_allowed = proof_eligible_status or (
        pruned_status and accept_pruned_status_as_proof
    )

    if not supports:
        # No member at all.  "infeasible" on the FIRST solve is a proof the case
        # has no support; anything else is a failure to find, which the guide's
        # verb table separates from absence.
        if status_key == "infeasible" and not invalid:
            out.completeness_state = "proof-eligible infeasible"
            out.completeness_reason = (
                "the first solve returned a proved infeasibility, so no support "
                "of any cardinality exists under this case"
            )
            out.family_complete = True
            out.union_complete = True
        else:
            out.completeness_state = "unresolved"
            out.completeness_reason = (
                f"no support was returned and the run ended on "
                f"{status_key or reason or 'an unrecorded status'}: this is a "
                "failure to find, not an absence"
            )
    elif out.engine_claimed_exhaustion and proof_allowed and not defects:
        out.family_complete = True
        out.union_complete = True
        out.completeness_state = "proof-complete"
        out.completeness_reason = (
            f"the enumeration ended on a proof-eligible {status_key} status "
            f"after {len(supports)} distinct supports, with no audit defect: no "
            "further minimum-cardinality support exists"
        )
    elif out.engine_claimed_exhaustion and proof_allowed and defects:
        out.completeness_state = "partial inventory"
        out.completeness_reason = (
            f"the enumeration ended on {status_key}, which would license a "
            f"proof, but {len(defects)} audit defect(s) void it; the "
            f"{len(supports)} supports listed stand as members"
        )
    elif out.engine_claimed_exhaustion and pruned_status:
        out.completeness_state = "lower bound"
        out.completeness_reason = (
            f"the engine recorded exhaustion on a {status_key} status, which "
            "reports a pruned or stopped search rather than a proved "
            f"infeasibility; the {len(supports)} supports listed are a lower "
            "bound on F_min"
        )
    elif out.budget_exhausted:
        need = out.attempts_needed_for_proof
        out.completeness_state = "lower bound"
        out.completeness_reason = (
            f"the loop consumed its {max_attempts_requested}-attempt budget"
            + (
                f", where a proof needs {need}"
                if need is not None
                else " before the search was exhausted"
            )
            + f"; the {len(supports)} supports listed are a lower bound on F_min"
        )
    elif time_limited:
        out.completeness_state = "time-limited feasible"
        out.completeness_reason = (
            f"the solver stopped on {status_key} with {len(supports)} supports "
            "in hand: their existence is established, completeness is not"
        )
    else:
        ended_on = status_key or reason or "an unrecorded status"
        out.completeness_state = "lower bound"
        out.completeness_reason = (
            f"the enumeration ended on {ended_on} without claiming exhaustion; "
            f"the {len(supports)} supports listed are a lower bound on F_min"
        )

    if out.completeness_state != "proof-complete" and defects:
        out.completeness_reason += f" ({len(defects)} audit defect(s) recorded)"

    return out


def apply_proof_resolve(
    out: FamilyEnumeration, proof: Mapping[str, Any]
) -> FamilyEnumeration:
    """Fold a proof re-solve's verdict into an audited result, in place.

    The re-solve is ADDITIONAL evidence obtained cleanly -- no cutoff, no
    presolve -- so it can raise a lower bound to proof-complete.  It cannot
    launder a defect: an audit failure (a repeated support, a fractional
    binary, a cut invalid candidate) still voids the claim, because the proof
    is that no further member exists *in the polytope the cuts define*, and a
    defect means that polytope is not the one the supports describe.
    """
    out.proof_resolve = dict(proof)
    state = proof.get("state")
    if state == "proved" and not out.defects and out.supports:
        out.family_complete = True
        out.union_complete = True
        out.completeness_state = "proof-complete"
        out.terminal_state = "exhausted:proof_resolve"
        out.completeness_reason = (
            f"the enumeration stopped on "
            f"{out.engine_last_status or 'a pruned status'}, which proves "
            f"nothing; a clean re-solve with all {proof.get('n_cuts')} "
            f"supports cut then showed {proof.get('reading')}"
        )
    elif state == "proved" and out.defects:
        out.completeness_state = "partial inventory"
        out.completeness_reason = (
            f"a clean re-solve showed {proof.get('reading')}, but "
            f"{len(out.defects)} audit defect(s) mean the cut polytope is not "
            f"the one the {len(out.supports)} listed supports describe"
        )
    elif state == "member_missed":
        out.family_complete = False
        out.union_complete = False
        out.completeness_state = "partial inventory"
        out.terminal_state = "incomplete:member_missed"
        out.completeness_reason = (
            f"{proof.get('reading')}.  The {len(out.supports)} supports "
            f"listed are members; the family is not closed"
        )
        out.defects.append(
            "a clean re-solve found a parsimony-optimal pattern the "
            "enumeration never listed: the terminating status was hiding a "
            "member")
    return out


# ---------------------------------------------------------------------------
# the proof re-solve
# ---------------------------------------------------------------------------
#: Statuses that make a proof re-solve conclusive.  ``suboptimal`` is excluded
#: for the same reason it is excluded above: it is a feasible point, not a
#: proved optimum, and the whole content of the claim is that the optimum is
#: below the floor.
PROOF_RESOLVE_CONCLUSIVE: frozenset[str] = frozenset({"optimal", "infeasible"})


def no_good_cut(
    members: frozenset[str],
    objective_ids: Sequence[str],
    nu_name: Mapping[str, str],
    *,
    name: str,
):
    """The engine's own integer cut for one support, rebuilt from the support.

    The loop writes, for the pattern it has just accepted::

        sum_{NU = 0} NU  -  sum_{NU = 1} NU  >=  1 - |{NU = 1}|

    For a support ``S`` over the objective set ``O``, ``NU = 0`` on ``S`` (those
    reactions are USED) and ``NU = 1`` on ``O \ S``.  At the accepted pattern
    the left side is ``-|O \ S|``, one below the bound, so the pattern is
    excluded and every other pattern is not.  Rebuilt here rather than captured
    because the loop does not return its cuts.
    """
    from stoika.optim import OptimizationConstraint

    inside = [r for r in objective_ids if r in members]
    outside = [r for r in objective_ids if r not in members]
    expr: dict[str, float] = {nu_name[r]: 1.0 for r in inside}
    expr.update({nu_name[r]: -1.0 for r in outside})
    return OptimizationConstraint(name=name, expression=expr,
                                  lb=float(1 - len(outside)))


def prove_exhaustion(
    thermo_model,
    counted: Sequence[str],
    supports: Sequence[Support],
    *,
    solver_config,
    solver_prototype=None,
    activity_variable_type: Literal["FU", "BU", "NU"] = "NU",
) -> dict[str, Any]:
    """One clean solve that decides whether any member of ``F_min`` remains.

    The enumeration loop cannot answer this itself: it prunes with
    ``Cutoff = z* - eps`` from iteration 2 onward, so it terminates on a status
    that reports a pruned tree.  Here the accumulated no-good cuts are
    re-supplied as base constraints and ``max sigma NU`` is solved ONCE, on the
    engine's iteration 1, where no cutoff is set.

    Reading the result::

        optimal, sigma NU < z*    no parsimony-optimal support remains: PROVED
        optimal, sigma NU >= z*   a member was missed; the cutoff hid it
        infeasible                every pattern is cut: PROVED, more strongly
        anything else             inconclusive; the claim stays a lower bound

    ``Presolve`` is forced to 0: this repository has measured presolve
    returning a wrong optimum with a matching bound, and the standing rule is
    that discovery may use presolve while a certificate may not rest on it.
    """
    from stoika.analysis.parsimony.reaction_activity.alternative_states import (
        find_alternative_activity_states,
    )

    out: dict[str, Any] = {"ran": False, "state": "not_attempted"}
    if not supports:
        out["state"] = "no_supports_to_cut"
        return out

    z_values = {s.objective_value for s in supports if s.objective_value is not None}
    if len(z_values) != 1:
        out["state"] = "ambiguous_z_star"
        out["objective_values_seen"] = sorted(z_values)
        return out
    z_star = float(next(iter(z_values)))

    objective_ids = list(counted)
    nu_name: dict[str, str] = {}
    for rid in objective_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rid)
        except KeyError:
            out["state"] = "reaction_missing"
            out["reaction"] = rid
            return out
        if activity_variable_type == "NU":
            nu_name[rid] = rxn.not_use_variable_name
        elif activity_variable_type == "FU":
            nu_name[rid] = rxn.forward_use_variable_name
        else:
            nu_name[rid] = rxn.backward_use_variable_name

    cuts = [
        no_good_cut(s.members, objective_ids, nu_name,
                    name=f"PROOF_CUT_{activity_variable_type}_{i}")
        for i, s in enumerate(supports)
    ]

    if solver_prototype is None:
        from stoika.solvers.gurobi_interface import GurobiInterface

        solver_prototype = GurobiInterface()

    cfg = solver_config.model_copy(deep=True)
    cfg.solver_specific_params.setdefault("gurobi", {})
    cfg.solver_specific_params["gurobi"]["Presolve"] = 0
    # belt and braces: the engine leaves iteration 1 clean, but a caller-
    # supplied config could carry them in from somewhere else.
    for k in ("BestObjStop", "Cutoff"):
        cfg.solver_specific_params["gurobi"].pop(k, None)

    t0 = time.time()
    try:
        raw = find_alternative_activity_states(
            thermo_model=thermo_model,
            solver_prototype=solver_prototype,
            reaction_focus=objective_ids,
            activity_variable_type=activity_variable_type,
            max_attempts=1,
            additional_constraints_for_base=cuts,
            first_call_solver_config=cfg,
            subsequent_call_solver_config=cfg,
            min_plus_p=0,
        )
    except Exception as exc:  # noqa: BLE001
        out.update(state="error", why=f"{type(exc).__name__}: {exc}",
                   wall_sec=round(time.time() - t0, 4))
        return out

    alts = list(raw.get("valid_alternatives") or [])
    status = str(raw.get("last_terminating_status") or
                 (alts[0].get("status") if alts else "") or "").lower()
    best = alts[0].get("objective_value_milp") if alts else None
    out.update(
        ran=True,
        n_cuts=len(cuts),
        z_star=z_star,
        solver_status=status,
        best_objective=best,
        presolve=0,
        wall_sec=round(time.time() - t0, 4),
        invalid_candidates=len(raw.get("invalid_candidates") or []),
    )
    if status not in PROOF_RESOLVE_CONCLUSIVE:
        out["state"] = "inconclusive"
        out["reading"] = (
            f"the proof re-solve ended on {status or 'an unrecorded status'}, "
            "which decides nothing either way")
        return out
    if not alts:
        out["state"] = "proved"
        out["reading"] = (
            "with every returned support cut, the problem is infeasible: no "
            "further activity pattern exists at all")
        return out
    if best is not None and float(best) < z_star - 0.5:
        out["state"] = "proved"
        out["reading"] = (
            f"with every returned support cut, the maximum sigma "
            f"{activity_variable_type} is {float(best):.0f} < z* = "
            f"{z_star:.0f}: no support of cardinality k* remains")
        return out
    out["state"] = "member_missed"
    out["reading"] = (
        f"with every returned support cut, a pattern at sigma "
        f"{activity_variable_type} = {float(best):.0f} >= z* = {z_star:.0f} "
        "still exists: the enumeration did NOT list every member, and the "
        "cutoff status was hiding one")
    out["missed_support"] = sorted(
        active_reactions(alts[0], activity_variable_type) & frozenset(counted))
    return out


# ---------------------------------------------------------------------------
# the part that runs
# ---------------------------------------------------------------------------
def enumerate_family(
    thermo_model,
    counted: Sequence[str],
    *,
    case_id: str,
    solver_config,
    max_attempts: int,
    solver_prototype=None,
    base_tfba_problem=None,
    activity_variable_type: Literal["FU", "BU", "NU"] = "NU",
    min_plus_p: int = 0,
    expected_family_size: int | None = None,
    accept_pruned_status_as_proof: bool = False,
    native_solves: int | None = None,
    proof_resolve: bool = True,
) -> FamilyEnumeration:
    """Run the enumeration once and return the audited result.

    One call, not a loop of calls: ``find_alternative_activity_states`` does not
    persist its no-good cuts between invocations, so a second call with a fresh
    budget re-walks the same members instead of continuing.  "Run to exhaustion
    or report the budget" therefore means *ask for enough attempts and say what
    happened*, which is why :func:`attempts_needed_for_proof` is reported beside
    the request.

    ``reaction_focus`` is the counted universe itself.  Passing ``"internal"``
    or ``"all"`` would enumerate over reactions the case does not count, and the
    projection onto ``J`` would then collapse distinct alternatives -- reported,
    but avoidable by construction.

    ``proof_resolve`` (default ``True``) spends ONE further solve to decide
    what the loop's own termination cannot.  Without it, ``proof-complete`` is
    unreachable: the loop prunes with ``Cutoff = z* - eps`` from iteration 2,
    so an exhausted enumeration returns ``cutoff``, and a correct and complete
    answer can only be reported as a lower bound.  Set it ``False`` to record
    exactly what the loop alone establishes.
    """
    from stoika.analysis.parsimony.reaction_activity.alternative_states import (
        find_alternative_activity_states,
    )

    if solver_prototype is None:
        from stoika.solvers.gurobi_interface import GurobiInterface

        solver_prototype = GurobiInterface()

    t0 = time.time()
    try:
        raw = find_alternative_activity_states(
            thermo_model=thermo_model,
            solver_prototype=solver_prototype,
            reaction_focus=list(counted),
            activity_variable_type=activity_variable_type,
            max_attempts=int(max_attempts),
            base_tfba_problem=base_tfba_problem,
            first_call_solver_config=solver_config,
            subsequent_call_solver_config=solver_config,
            min_plus_p=int(min_plus_p),
        )
    except Exception as exc:  # noqa: BLE001
        out = FamilyEnumeration(
            case_id=case_id,
            counted=tuple(counted),
            activity_variable_type=activity_variable_type,
            min_plus_p=int(min_plus_p),
            attempts_requested=int(max_attempts),
            state="error",
            why=f"{type(exc).__name__}: {exc}",
            completeness_state="unresolved",
            completeness_reason="the enumeration raised before returning",
            wall_sec=time.time() - t0,
        )
        return out

    out = audit_enumeration(
        raw,
        counted=counted,
        case_id=case_id,
        max_attempts_requested=int(max_attempts),
        activity_variable_type=activity_variable_type,
        min_plus_p=int(min_plus_p),
        native_solves=native_solves,
        expected_family_size=expected_family_size,
        accept_pruned_status_as_proof=accept_pruned_status_as_proof,
    )
    # Only worth a solve where the loop stopped short of a proof and there is
    # something to cut.  A budget stop leaves members unlisted, so cutting what
    # WAS listed proves nothing about the rest -- the re-solve would just find
    # the next member, which the attempt count already told us exists.
    if (
        proof_resolve
        and out.supports
        and not out.family_complete
        and not out.budget_exhausted
        and out.completeness_state != "time-limited feasible"
    ):
        proof = prove_exhaustion(
            thermo_model, counted, out.supports,
            solver_config=solver_config,
            solver_prototype=solver_prototype,
            activity_variable_type=activity_variable_type,
        )
        apply_proof_resolve(out, proof)
    out.wall_sec = time.time() - t0
    return out
