# File: src/stoika/analysis/reaction_activity/strategy_runners.py
"""
Uniform entry points for the four backbone-identification strategies.

Each runner returns a :class:`BackboneResult` with the same schema, making
cross-strategy comparison in
``notebooks/algorithmic_complexity/strategy_comparison.ipynb`` trivial.

Strategies
----------

``backbone_by_probing``
    Strategy 1. Uses :func:`persistent_variable_scan` (existing
    per-reaction NU-fix-and-resolve probing) on the FVA / topology
    pre-classified pool.

``backbone_by_maxflip_enumeration``
    Strategy 2. Pure :func:`maxflip_enumerate` to convergence (or to
    the time limit). Returns ``proven_complete = True`` only when the
    Φ ≥ 1 MILP is proven infeasible.

``backbone_hybrid_lprefix_probe``
    Strategy 3. Enumerate ``L`` parsimony-optimal solutions with
    no-good cuts only (:func:`find_alternative_activity_states`),
    derive seen0/seen1 from the union of those solutions, then
    certify the unresolved ones via a per-reaction probe pass
    (:func:`backbone_by_probing` on the unresolved subset).

``backbone_hybrid_maxflip_probe``
    Strategy 4. Run :func:`maxflip_enumerate` to a time-limited prefix.
    If proven_complete, no probing needed. Otherwise certify the
    tentative backbone via per-reaction probes.

All four runners
~~~~~~~~~~~~~~~~

- Apply :func:`preprocess_for_enumeration` first (FVA strict-sign +
  topology) and merge the pre-classified buckets into the final result.
- Use the master-equipped problem from :func:`solve_master_z_star`.
- Honor the same time-limit semantics: timed-out reactions go in
  ``unknown`` and ``proven_complete`` is set ``False``.
- Use the maximum number of solver threads available — single-threaded
  apples-to-apples comparison was explicitly rejected; observed-better
  is what counts.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
import logging
import math
from threading import Event
import time
from typing import TYPE_CHECKING, Any

from stoika.solvers.config import (
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.utils.threads import detect_available_threads

from .coverage_proof import zero_unseen_coverage_proven

from .alternative_states import (
    DEFAULT_ACTIVITY_WITNESS_EPSILON,
    find_alternative_activity_states,
)
from .master_solve import MasterSolveResult, solve_master_z_star
from .maxflip_enumeration import MaxFlipResult, maxflip_enumerate
from .persistent_scan import persistent_variable_scan
from .topology_preprocessing import (
    EnumerationPreprocessingResult,
    preprocess_for_enumeration,
)
from .utils import (
    IncompletePrimalsError,
    decode_nu_solution,
)


def _build_witness_sequential_config(
    max_threads: int,
    concurrent_mip_count: int = 1,
) -> SolverConfig:
    """Witness-equipped MILP config for **sequential** single-shot solves
    (master MILP, MaxFlip enumeration, no-good-cut L-prefix enumeration).

    Differs from ``BINARY_MILP_CONFIG`` in:

    - ``Threads = max_threads`` (not 1) — sequential solves should use
      every available thread in a single Gurobi instance.

    The base is ``DEFAULT_MILP_CONFIG``, which carries
    ``numeric_emphasis_level = 1`` (NumericFocus=1) and
    ``IntegralityFocus = 1``. The IntegralityFocus is the *targeted*
    guard against Big-M trickle flow — the specific failure mode the
    witness layer (ε=1e-8) introduces. NumericFocus=1 is moderate
    care across the board for the 11-decade matrix range; we
    deliberately do NOT bump to NumericFocus=2 because the trickle-flow
    risk is already handled by IntegralityFocus, and the extra
    presolve/factorization conservatism of NumericFocus=2 compounds
    badly across enumeration loops with many iterations.

    When ``concurrent_mip_count > 1`` we additionally set Gurobi's
    ``ConcurrentMIP = N`` parameter so each MILP solve runs N seeded
    races on Threads/N cores each. Whichever seed terminates first wins.
    Mirrors the behavior of ``min_scan_strategy="proof_first_concurrent"``
    on the probing path, but at the strategy level — used by
    ``backbone_by_maxflip_enumeration`` and ``backbone_hybrid_lprefix_probe``
    to bound per-MILP variance on hard instances. ``concurrent_mip_count=1``
    (default) leaves ConcurrentMIP unset (single-strategy solve).
    """
    cfg = DEFAULT_MILP_CONFIG.model_copy(deep=True)
    # numeric_emphasis_level inherits DEFAULT_MILP_CONFIG's default of 1.
    # IntegralityFocus=1 (set below) is the targeted trickle-flow guard;
    # NumericFocus=2 was over-insurance that compounded badly across
    # enumeration loops.
    cfg.solver_specific_params.setdefault("gurobi", {})
    cfg.solver_specific_params["gurobi"]["Threads"] = int(max_threads)
    cfg.solver_specific_params["gurobi"].setdefault("IntegralityFocus", 1)
    if concurrent_mip_count and int(concurrent_mip_count) > 1:
        cfg.solver_specific_params["gurobi"]["ConcurrentMIP"] = int(concurrent_mip_count)
    return cfg

if TYPE_CHECKING:
    from stoika.core import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel
    from stoika.solvers import SolverConfig, SolverInterface

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Output schema
# ---------------------------------------------------------------------------


@dataclass
class BackboneResult:
    """Uniform output for every backbone-identification strategy.

    Attributes
    ----------
    positive_backbone : set[str]
        Reactions classified as always-active (NU = 0 in every observed
        optimum). Provably so iff ``proven_complete``.
    negative_backbone : set[str]
        Always-inactive (NU = 1 in every observed optimum).
    flexible : set[str]
        Reactions where both NU = 0 and NU = 1 were observed (or that
        were FVA/topology pre-classified as flexible-active).
    unknown : set[str]
        Reactions whose classification is uncertified — typically
        time-out cases. Empty when ``proven_complete``.
    z_star : int
        Optimal Σ NU from the master solve.
    wall_time_sec : float
        Total wall time including preprocessing, master solve, and the
        strategy's own work.
    n_milp_solves : int
        Total MILPs invoked by the strategy (preprocessing FVA pass not
        counted; master solve counted as 1).
    proven_complete : bool
        ``True`` iff the strategy's classification is provably exact.
    strategy : str
        Strategy identifier, e.g. ``"probing"``,
        ``"maxflip_enumeration"``, ``"hybrid_lprefix_probe"``,
        ``"hybrid_maxflip_probe"``.
    extras : dict
        Strategy-specific diagnostics (n_iterations, stopping_reason,
        per-phase wall times, etc.).
    """

    positive_backbone: set[str] = field(default_factory=set)
    negative_backbone: set[str] = field(default_factory=set)
    flexible: set[str] = field(default_factory=set)
    unknown: set[str] = field(default_factory=set)
    z_star: int = 0
    wall_time_sec: float = 0.0
    n_milp_solves: int = 0
    proven_complete: bool = False
    strategy: str = ""
    extras: dict = field(default_factory=dict)

    def summary(self) -> str:
        return (
            f"BackboneResult[{self.strategy}]: "
            f"positive={len(self.positive_backbone)} "
            f"negative={len(self.negative_backbone)} "
            f"flexible={len(self.flexible)} "
            f"unknown={len(self.unknown)} "
            f"z*={self.z_star} "
            f"wall={self.wall_time_sec:.1f}s "
            f"n_milp={self.n_milp_solves} "
            f"complete={self.proven_complete}"
        )

    def total_classified(self) -> int:
        return (
            len(self.positive_backbone)
            + len(self.negative_backbone)
            + len(self.flexible)
            + len(self.unknown)
        )


# ---------------------------------------------------------------------------
# CertifiedSupersetResult — the reachability/superset framing (audit F4).
# ---------------------------------------------------------------------------
#
# Consolidation refactor Stage 1 (2026-05-28): promoted from
# a separate workflow. Where
# ``BackboneResult`` is a *backbone* partition (positive/negative/flexible/
# unknown), ``CertifiedSupersetResult`` is the *active-superset* framing
# used by the reduced-model lumpers: which reactions can be active in some
# point of the admissible polytope G. The two are the same underlying
# data under the adapter below:
#     superset        = positive_backbone ∪ flexible
#     certified_absent = negative_backbone
#     undefined        = unknown
# Both types stay public (decision F4: unified + adapter).


@dataclass
class CertifiedSupersetResult:
    """Certified active-superset over the admissible polytope ``G``.

    Guarantee: ``superset ⊆ A* ⊆ superset ∪ undefined``; and when
    ``proven_complete`` (⇔ ``undefined`` empty ∧ all inputs certified ∧
    exact slack), ``superset == A*`` exactly.

    See ``docs/reaction_activity_consolidation_audit.md`` §5 and the
    MT-lumper Stage-4 docstring for the full target definition.
    """

    z_star: float
    p_floor: float
    superset: set[str]
    certified_absent: set[str] = field(default_factory=set)
    undefined: set[str] = field(default_factory=set)
    proven_complete: bool = False
    p_floor_certified: bool = True
    n_solutions: int = 0
    entries: list[dict] = field(default_factory=list)
    top_m_union: set[str] = field(default_factory=set)
    # How the Stage-4 seeder loop terminated, e.g. "always_inactive_empty"
    # / "polytope_exhausted" (both ⇒ the seed alone is complete) vs "cap"
    # (hit the K_EFFECTIVE iteration limit ⇒ seed may under-count) or
    # "maxflip_proven_complete". Empty string when not applicable.
    converged_by: str = ""


@dataclass
class SupersetContext:
    """Shared Stage-1–3 result for :func:`solve_certified_superset`.

    Stages 1–3 (min-cardinality → z*, max-in-subsystem → S_max,
    min-parsimonious-flux → P_floor) are deterministic and define the
    admissible polytope ``G``. Computing them ONCE via
    :func:`build_superset_context` and replaying them via ``precomputed_context``
    guarantees that every Stage-4 strategy is evaluated over the *identical*
    G — the precondition for an apples-to-apples scan / maxflip /
    expansion_kbest / kbest_no_layers comparison (Stage 3's P_floor is often a
    time-limited incumbent, so re-running it per strategy would let the slack
    window drift). Fully picklable (scalars + dict + sets) for checkpointing.
    """

    z_star: int
    s_max: int
    p_floor: float
    p_slack: float
    p_floor_certified: bool
    gap: float
    stage3_primals: dict[str, float]
    objective_reaction_ids: list[str]
    in_subsystem_rxn_ids: set[str]


def backbone_result_to_certified_superset(
    bb: BackboneResult, *, p_floor: float = 0.0,
) -> CertifiedSupersetResult:
    """Adapter (F4): view a :class:`BackboneResult` as a superset result.

    ``superset = positive_backbone ∪ flexible`` (reactions that can be
    active), ``certified_absent = negative_backbone``,
    ``undefined = unknown``.
    """
    return CertifiedSupersetResult(
        z_star=float(bb.z_star),
        p_floor=float(p_floor),
        superset=set(bb.positive_backbone) | set(bb.flexible),
        certified_absent=set(bb.negative_backbone),
        undefined=set(bb.unknown),
        proven_complete=bool(bb.proven_complete),
        n_solutions=int(bb.extras.get("n_solutions", 0)) if bb.extras else 0,
    )


def certified_superset_to_backbone_result(
    cs: CertifiedSupersetResult, *, strategy: str = "certified_superset",
) -> BackboneResult:
    """Adapter (F4): view a :class:`CertifiedSupersetResult` as a backbone.

    NOTE: the superset framing does not distinguish always-active
    (``positive_backbone``) from sometimes-active (``flexible``) without
    a symmetric scan — so the whole ``superset`` maps to ``flexible``
    and ``positive_backbone`` is left empty (the conservative, correct
    mapping for an active-superset-only certifier).
    """
    return BackboneResult(
        positive_backbone=set(),
        negative_backbone=set(cs.certified_absent),
        flexible=set(cs.superset),
        unknown=set(cs.undefined),
        z_star=int(cs.z_star),
        proven_complete=bool(cs.proven_complete),
        strategy=strategy,
        extras={"p_floor": cs.p_floor, "n_solutions": cs.n_solutions},
    )


# ---------------------------------------------------------------------------
# Certified residual scan — the exact Stage-4 backbone (audit Patches 7-9).
# ---------------------------------------------------------------------------


def certify_residual_active(
    *,
    remaining: set[str],
    nu_var_name: dict[str, str],
    in_subsystem_rxn_ids: set[str],
    pars_obj: dict[str, float],
    slack_rhs: float,
    build_locked_problem,
    apply_mipstart,
    warm_primals: dict,
    solver_prototype,
    base_iter_offset: int,
    clean_cfg,
    per_reaction_time_limit_sec: float | None = None,
    total_time_limit_sec: float | None = None,
) -> tuple[set[str], set[str], set[str], list[dict]]:
    """Certified residual scan over the CLEAN admissible polytope ``G``.

    For the exact active-superset target, the certification backbone must
    test reachability over

        G = base TFBA/task/witness constraints
            ∩ {Σ NU = z*}  (equality, from build_locked_problem)
            ∩ {Σ NU_in_sub ≤ |in_sub| − S_max}  (from build_locked_problem)
            ∩ {Σ (f + b) ≤ slack_rhs}  (added here)

    and NOTHING else — in particular NO accumulated K-best no-good cuts
    and NO ``Cutoff``. Two phases:

    Phase A (batch completeness check, cheap):
        Solve a pure-feasibility problem over ``G`` plus the cut
        ``Σ_{r∈remaining} NU_r ≤ |remaining| − 1`` (= at least one
        remaining reaction must be active). Solve to genuine
        optimality/infeasibility (no Cutoff, no BestObjStop).
          - status "infeasible"  ⇒ NO remaining reaction can be active
            ⇒ every remaining reaction is CERTIFIED ABSENT. Done in one
            solve.
          - feasible incumbent (complete primals) ⇒ harvest the newly-
            active remaining reactions into ``reachable``, shrink
            ``remaining``, repeat Phase A.
          - any other status (time_limit / cutoff / numeric /
            infeasible_or_unbounded) ⇒ Phase A cannot certify; fall
            through to Phase B for whatever remains.

    Phase B (per-reaction certifier, rigorous fallback):
        For each still-undecided ``r``, solve ``G ∩ {NU_r = 0}`` as a
        pure feasibility problem (no Cutoff).
          - feasible (complete primals) ⇒ ``reachable``
          - "infeasible"               ⇒ ``certified_absent``
          - anything else              ⇒ ``undefined``

    Returns ``(reachable, certified_absent, undefined, scan_entries)``.
    The guarantee is ``reachable ⊆ A* ⊆ reachable ∪ undefined`` over
    the residual; ``certified_absent`` are proven not in A*.

    This routine is solver- and workflow-agnostic: all model-specific
    behaviour (how to build ``G``, how to warm-start) is injected via the
    ``build_locked_problem`` and ``apply_mipstart`` callables, so it is
    shared by the model-reduction workflow MT/BBB/exchange Stage-4 certifiers.
    """
    from stoika.optim import (
        OptimizationConstraint, OptimizationObjective,
    )

    reachable: set[str] = set()
    certified_absent: set[str] = set()
    undefined: set[str] = set()
    scan_entries: list[dict] = []
    prev_primals = dict(warm_primals or {})
    _cert_start = time.time()

    def _cert_budget_exceeded() -> bool:
        return (
            total_time_limit_sec is not None
            and (time.time() - _cert_start) > total_time_limit_sec
        )

    remaining = {r for r in remaining if r in nu_var_name}

    def _clean_cfg_no_cutoff(*, time_limit: float | None = None):
        cfg = clean_cfg.model_copy(deep=True)
        cfg.solver_specific_params.setdefault("gurobi", {})
        # Certification solves must NOT carry Cutoff / BestObjStop — a
        # Cutoff-pruned "infeasible" is not a sound absence proof.
        cfg.solver_specific_params["gurobi"].pop("Cutoff", None)
        cfg.solver_specific_params["gurobi"].pop("BestObjStop", None)
        if time_limit is not None:
            cfg.time_limit_sec = float(time_limit)
        return cfg

    def _harvest_active(sol) -> tuple[set[str], float, int, int]:
        nu = decode_nu_solution(sol, nu_var_name, require_complete=True)
        active = {rid for rid, val in nu.items() if val == 0}
        flux = 0.0
        for fv_name in pars_obj:
            v = sol.primals.get(fv_name)
            if v is not None:
                flux += float(v)
        n_in = len(active & in_subsystem_rxn_ids)
        n_off = len(active - in_subsystem_rxn_ids)
        return active, flux, n_in, n_off

    # ---------- Phase A: batch completeness rounds ----------
    phase_a_rounds = 0
    while remaining:
        if _cert_budget_exceeded():
            logger.warning(
                "[cert] Phase A: total certification budget %.0fs exceeded after "
                "%d round(s); falling through to Phase B (which will mark the "
                "residual UNDEFINED). Superset = backbone (feasible, not "
                "proven-complete).",
                total_time_limit_sec, phase_a_rounds,
            )
            break
        prob = build_locked_problem()
        prob.constraints.add(
            OptimizationConstraint(
                name="CERT_SLACK",
                expression=dict(pars_obj),
                ub=slack_rhs,
            )
        )
        # Coverage cut: at least one remaining reaction must be active.
        prob.constraints.add(
            OptimizationConstraint(
                name=f"CERT_COVER_{phase_a_rounds}",
                expression={nu_var_name[r]: 1.0 for r in remaining},
                ub=float(len(remaining) - 1),
            )
        )
        # Maximise coverage of `remaining`: minimise Σ_{r∈remaining} NU_r.
        prob.objective = OptimizationObjective(
            expression={nu_var_name[r]: 1.0 for r in remaining},
            direction="min",
        )
        solver_a = type(solver_prototype)()
        solver_a.build_problem_from_abstract(
            prob, config=_clean_cfg_no_cutoff(),
        )
        apply_mipstart(solver_a, prev_primals)
        sol_a = solver_a.optimize()
        phase_a_rounds += 1

        if sol_a.status == "infeasible":
            # No feasible point activates ANY remaining reaction.
            certified_absent |= remaining
            logger.info(
                "[cert] Phase A round %d: coverage cut INFEASIBLE — "
                "%d remaining reactions CERTIFIED ABSENT (one solve).",
                phase_a_rounds, len(remaining),
            )
            remaining = set()
            break

        if sol_a.status not in ("optimal", "suboptimal", "time_limit_feasible"):
            # Cannot certify in batch (time_limit/cutoff/numeric/...).
            logger.info(
                "[cert] Phase A round %d: status=%s — batch certification "
                "inconclusive; %d reactions handed to per-reaction Phase B.",
                phase_a_rounds, sol_a.status, len(remaining),
            )
            break

        # Feasible: harvest newly-active remaining reactions.
        try:
            active, flux, n_in, n_off = _harvest_active(sol_a)
        except IncompletePrimalsError as exc:
            logger.warning(
                "[cert] Phase A round %d: incomplete primals (%s) — "
                "handing %d reactions to per-reaction Phase B.",
                phase_a_rounds, exc, len(remaining),
            )
            break
        newly = active & remaining
        if not newly:
            # Coverage cut said ≥1 active but decode found none in
            # `remaining` — numerically suspect; fall to Phase B.
            logger.warning(
                "[cert] Phase A round %d: feasible but 0 remaining "
                "reactions decoded active; handing %d to Phase B.",
                phase_a_rounds, len(remaining),
            )
            break
        reachable |= newly
        remaining -= newly
        prev_primals = dict(sol_a.primals)
        scan_entries.append({
            "rank": base_iter_offset + len(scan_entries),
            "active": active,
            "n_active": len(active),
            "n_in_subsystem": n_in,
            "n_off_subsystem": n_off,
            "flux_sum": flux,
            "cert_phase": "A",
        })
        logger.info(
            "[cert] Phase A round %d: +%d reachable (|reachable|=%d, "
            "|remaining|=%d, flux=%.4g).",
            phase_a_rounds, len(newly), len(reachable), len(remaining), flux,
        )

    # ---------- Phase B: per-reaction certifier ----------
    if remaining:
        logger.info(
            "[cert] Phase B: per-reaction certification of %d residual "
            "reactions (clean G, NU_r=0 pin, no Cutoff).",
            len(remaining),
        )
    _remaining_sorted = sorted(remaining)
    for _b_idx, rxn_id in enumerate(_remaining_sorted):
        # Total wall-clock budget: a walled maxflip leaves a huge residual
        # (thousands of reactions); per-reaction certification of all of them
        # can run for HOURS and CANNOT make a walled task proven-complete. Once
        # the budget is spent, dump the rest into ``undefined`` — they are kept
        # OUT of the superset, which stays = the maxflip backbone (a feasible,
        # by-construction-valid supporting set). proven_complete stays False
        # (already the case for a walled task), so nothing is over-claimed.
        if _cert_budget_exceeded():
            _unprocessed = set(_remaining_sorted[_b_idx:])
            undefined |= _unprocessed
            logger.warning(
                "[cert] Phase B: total certification budget %.0fs exceeded after "
                "%d/%d reactions — marking %d residual reactions UNDEFINED and "
                "stopping. Superset = backbone (feasible; not proven-complete).",
                total_time_limit_sec, _b_idx, len(_remaining_sorted),
                len(_unprocessed),
            )
            break
        prob = build_locked_problem()
        prob.constraints.add(
            OptimizationConstraint(
                name="CERT_SLACK_B",
                expression=dict(pars_obj),
                ub=slack_rhs,
            )
        )
        prob.constraints.add(
            OptimizationConstraint(
                name=f"CERT_PIN_{rxn_id}",
                expression={nu_var_name[rxn_id]: 1.0},
                lb=0.0, ub=0.0,
            )
        )
        # Pure feasibility — no Cutoff / BestObjStop. Objective is
        # minimise NU_r of the pinned reaction, which is fixed at 0 by
        # the pin constraint and therefore CONSTANT (= 0) on the feasible
        # region. This keeps a well-formed non-empty objective (some
        # builder/solver paths reject an empty objective) while making
        # the solve a genuine feasibility query: feasible ⇒ r reachable,
        # infeasible ⇒ r certified absent.
        prob.objective = OptimizationObjective(
            expression={nu_var_name[rxn_id]: 1.0}, direction="min",
        )
        solver_b = type(solver_prototype)()
        solver_b.build_problem_from_abstract(
            prob, config=_clean_cfg_no_cutoff(time_limit=per_reaction_time_limit_sec),
        )
        apply_mipstart(solver_b, prev_primals)
        sol_b = solver_b.optimize()

        if sol_b.status in ("optimal", "suboptimal", "time_limit_feasible"):
            try:
                active, flux, n_in, n_off = _harvest_active(sol_b)
            except IncompletePrimalsError:
                undefined.add(rxn_id)
                logger.info(
                    "[cert] Phase B %s: feasible but incomplete primals "
                    "→ UNDEFINED.", rxn_id,
                )
                continue
            reachable.add(rxn_id)
            prev_primals = dict(sol_b.primals)
            scan_entries.append({
                "rank": base_iter_offset + len(scan_entries),
                "active": active,
                "n_active": len(active),
                "n_in_subsystem": n_in,
                "n_off_subsystem": n_off,
                "flux_sum": flux,
                "cert_phase": "B",
                "scan_pinned": rxn_id,
            })
            logger.info(
                "[cert] Phase B %s: REACHABLE (status=%s).",
                rxn_id, sol_b.status,
            )
        elif sol_b.status == "infeasible":
            certified_absent.add(rxn_id)
            logger.info(
                "[cert] Phase B %s: CERTIFIED ABSENT (infeasible).", rxn_id,
            )
        else:
            undefined.add(rxn_id)
            logger.info(
                "[cert] Phase B %s: UNDEFINED (status=%s — not a sound "
                "absence proof).", rxn_id, sol_b.status,
            )

    return reachable, certified_absent, undefined, scan_entries


# ---------------------------------------------------------------------------
# Helper: merge preprocessing pre-classifications into a BackboneResult.
# ---------------------------------------------------------------------------


def _merge_preprocessing(
    pre: EnumerationPreprocessingResult,
    on_reduced: BackboneResult,
) -> BackboneResult:
    """Re-attach FVA / topology pre-classified reactions to a result built
    on the reduced pool.

    - FVA forward-only / reverse-only → flexible-active in the optimal-set
      sense (they MUST be active in every solution; classification at the
      NU level: ``positive_backbone`` because NU=0 in every optimum).
    - FVA always-absent + topology-blocked → ``negative_backbone``
      (NU=1 in every optimum, since they cannot carry flux).
    - Topology subset members inherit their representative's classification.
    """
    # Start from the reduced result.
    full_positive = set(on_reduced.positive_backbone)
    full_negative = set(on_reduced.negative_backbone)
    full_flexible = set(on_reduced.flexible)
    full_unknown = set(on_reduced.unknown)

    # FVA strict-sign: forward-only / reverse-only are always-active → positive backbone.
    full_positive |= pre.pre_classified_active_fwd
    full_positive |= pre.pre_classified_active_rev

    # FVA strict-zero + topology-blocked → always-inactive → negative backbone.
    full_negative |= pre.pre_classified_inactive

    # Propagate topology-subset representative classifications to all members.
    if pre.topology_result is not None:
        for rep, members in pre.topology_result.members_of.items():
            if rep in full_positive:
                full_positive.update(members)
            elif rep in full_negative:
                full_negative.update(members)
            elif rep in full_flexible:
                full_flexible.update(members)
            elif rep in full_unknown:
                full_unknown.update(members)

    return BackboneResult(
        positive_backbone=full_positive,
        negative_backbone=full_negative,
        flexible=full_flexible,
        unknown=full_unknown,
        # FIX-4: the all-pre-classified maxflip early-exit sets z_star=-1
        # ("fill in below" that never happened here). z_star = max Σ NU =
        # count of always-inactive (negative-backbone) reactions.
        z_star=(
            on_reduced.z_star if on_reduced.z_star >= 0 else len(full_negative)
        ),
        wall_time_sec=on_reduced.wall_time_sec,
        n_milp_solves=on_reduced.n_milp_solves,
        proven_complete=on_reduced.proven_complete,
        strategy=on_reduced.strategy,
        extras={
            **on_reduced.extras,
            "preprocessing": pre.summary_string(),
            "n_pre_classified_positive": len(
                pre.pre_classified_active_fwd | pre.pre_classified_active_rev
            ),
            "n_pre_classified_negative": len(pre.pre_classified_inactive),
        },
    )


# ---------------------------------------------------------------------------
# Cardinality slack (min+k) support, per strategy.
# ---------------------------------------------------------------------------
#
# The four runners do NOT share a cardinality relaxation story:
#
#   probing         — SUPPORTED. Delegates to `persistent_variable_scan`,
#                     whose `cardinality_optimality_gap` becomes the probe
#                     threshold T = z* − k in every worker
#                     (`persistent_scan_worker.py`: `T = z_star −
#                     optimality_slack`). The no-good cut on the master was
#                     explicitly repaired for k > 0 (`persistent_scan.py`
#                     ~:2467: the RHS is |S1| − 1 exactly, so Hamming-1
#                     alternatives — which are legal at k > 0 — survive).
#
#   hybrid_lprefix  — SUPPORTED. Its enumeration stage already had a min+p
#                     knob (`enumeration_min_plus_p` →
#                     `find_alternative_activity_states(min_plus_p=)`,
#                     which imposes Σ NU ≥ z* − p), and its probe stage is
#                     `backbone_by_probing`. Both stages must be given the
#                     SAME k or the run straddles two polytopes.
#
#   maxflip and hybrid_maxflip — NOT SUPPORTED, and not merely unwired.
#     `maxflip_enumerate` pins the cardinality row as an EQUALITY
#     (lb = ub = z*, `maxflip_enumeration.py` ~:242) and the default
#     sparse-Φ encoding is *algebraically derived from that equality*:
#     with Σ_all NU = z* one may substitute
#         Σ_{U1} NU = z* − Σ_{U0} NU − Σ_{flex} NU
#     into Φ ≥ 1 to obtain the sparse row
#         2 Σ_{U0} NU + Σ_{flex} NU ≥ 1 − |U1| + z*.
#     Relax the lock to Σ NU ≥ z* − k and that substitution becomes an
#     inequality: writing S = Σ_all NU ∈ [z* − k, z*],
#         Φ = 2 Σ_{U0} NU + Σ_{flex} NU + |U1| − S ≥ (sparse row LHS) + |U1| − z*,
#     so the sparse row is STRICTLY STRONGER than Φ ≥ 1 whenever S < z*. It
#     would cut off legal new-flip solutions, and — far worse — its
#     infeasibility would no longer prove Φ ≥ 1 infeasible, so the loop
#     would report `proven_complete=True` on an enumeration that is not
#     complete. Silently mislabelled backbone, exactly the failure this
#     parameter exists to avoid.
#
#     Note the sparsity is not incidental: eliminating Σ_{U1} is only
#     possible *because* of the equality, so there is no "sparse form for
#     the relaxed lock" to reach for — under an inequality the algebra
#     collapses back to the dense row Σ_{U0} NU − Σ_{U1} NU ≥ 1 − |U1|.
#     The dense encoding (`sparse_phi=False`) carries no z* and would be
#     valid at any k, but it is the encoding that was found to provoke
#     FALSE "infeasible" answers on genome-scale pools (an under-count on
#     a genome-scale task) — which lands in the same false-completeness hole from
#     the other side. Supporting k > 0 here therefore needs a numerically
#     sound relaxed-lock formulation and a re-proof, not a wire.
#
#     Until that exists, refuse loudly.


def _reject_cardinality_slack(strategy: str, k: int) -> None:
    """Raise if a caller asked a maxflip-based runner for min+k, k ≠ 0.

    Never silently ignore the parameter: a benchmark sweeping k would
    otherwise get four identical rows and read them as "degeneracy does
    not affect this strategy".
    """
    if int(k) == 0:
        return
    msg = (
        f"[strategy={strategy}] cardinality_slack_k={k} is not supported. "
        f"maxflip_enumerate pins the cardinality row as an EQUALITY "
        f"(Σ NU = z*) and its default sparse-Φ constraint is derived by "
        f"substituting that equality; under a relaxed lock (Σ NU ≥ z* − k) "
        f"the sparse row becomes strictly stronger than Φ ≥ 1, so its "
        f"infeasibility would falsely certify proven_complete. Use "
        f"strategy='probing' (or 'hybrid_lprefix_probe') for the min+k "
        f"sweep; both honour k end-to-end."
    )
    raise ValueError(msg)


# ---------------------------------------------------------------------------
# Strategy 1: per-reaction probing.
# ---------------------------------------------------------------------------


def backbone_by_probing(
    thermo_model: "ThermoModel",
    objective_reaction_ids: list[str],
    solver_prototype: "SolverInterface",
    *,
    solver_config: "SolverConfig | None" = None,
    time_limit_sec: float = 300.0,
    per_probe_time_limit_sec: float | None = None,
    processes: int | None = None,
    max_threads: int | None = None,
    worker_count: int = 1,
    chunk_size: int = 16,
    use_topology_preprocessing: bool = True,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
    cancellation_event: Event | None = None,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    min_scan_strategy: str = "two_pass",
    proof_phase_time_limit_sec: float = 180.0,
    incumbent_phase_time_limit_sec: float = 300.0,
    worker_log_file_template: str | None = None,
    max_scan_reactions: int | None = None,
    sampling_seed: int = 42,
    concurrent_mip_count: int = 4,
    skip_directionality_scan: bool = True,
    cardinality_slack_k: int = 0,
) -> BackboneResult:
    """Strategy 1 — per-reaction NU-fix-and-resolve probing.

    Wraps :func:`persistent_variable_scan` and reformats its output as a
    uniform :class:`BackboneResult`.

    Threading model
    ---------------
    Two regimes, controlled by ``worker_count``:

    - **``worker_count = 1`` (default, sequential probes).** One worker
      process; each probe gets ``Threads = max_threads`` of its own.
      This is the historic default — Gurobi gets the full thread budget
      per MILP, at the cost of running one probe at a time. Empirically
      the safest mode: ``Threads=1`` per worker (the extreme opposite)
      previously caused ``undefined`` status on hard probes.
    - **``worker_count > 1`` (parallel probes).** ``worker_count``
      worker processes run in parallel via ProcessPoolExecutor, each
      with its own Gurobi env at ``Threads = max_threads // worker_count``.
      Throughput scales near-linearly when per-probe wall doesn't
      degrade much from the smaller per-worker thread count (typical
      on iML1515-witness, where Gurobi is already in diminishing returns
      past ~32 threads). Recommended config for production:
      ``worker_count=2, max_threads=72`` → 2 workers × 36 threads each.

    Parameters
    ----------
    thermo_model, objective_reaction_ids, solver_prototype : as usual.
    solver_config : SolverConfig, optional
        Override the default sequential-witness config. ``None`` (default)
        uses ``_build_witness_sequential_config(max_threads)`` — Big-M
        witness, ``NumericFocus = 1``, ``IntegralityFocus = 1``,
        ``Threads = max_threads``.
    time_limit_sec : float, default 300.0
        Per-probe TimeLimit (5 min per the spec).
    per_probe_time_limit_sec : float, optional
        Override the per-probe TimeLimit. Default = ``time_limit_sec``.
    processes : int, optional
        **Ignored.** Kept for API compatibility. Use ``worker_count``
        instead (semantically explicit).
    max_threads : int, optional
        Total thread budget. Split across workers when
        ``worker_count > 1``: each worker's Gurobi env gets
        ``max_threads // worker_count`` threads. Defaults to
        :func:`detect_available_threads`.
    worker_count : int, default 1
        Number of parallel worker processes. ``1`` keeps the historic
        sequential-probe behavior (each probe gets all
        ``max_threads``). ``> 1`` enables parallel probing with
        ``max_threads // worker_count`` threads per worker. The
        per-worker Gurobi env is built with the reduced thread budget,
        so total CPU usage is ~``max_threads`` regardless of
        ``worker_count``.
    use_topology_preprocessing : bool, default True
        Enable null-space + FVA pre-classification.
    min_scan_strategy : {"two_pass", "single_pass", "proof_first"}, default "two_pass"
        Per-probe MILP strategy.

        ``"two_pass"`` (legacy):
          - Pass 1: BestObjStop=T, no Cutoff, MIPFocus=1, Heuristics=0.5.
            Existence search; exits early on incumbent ≥ T (optional).
          - Pass 2: Cutoff=T, MIPFocus=3, Heuristics=0.1. Proof attempt;
            runs only when Pass 1 was inconclusive. Discards Pass 1's
            B&B tree.

        ``"single_pass"``:
          One solve with BestObjStop=T AND Cutoff=T-0.5, MIPFocus=1,
          Heuristics=0.5. The half-integer cutoff buffer is robust to
          LP-relaxation noise without losing pruning power on integer
          Σ NU. Doesn't throw away B&B work between passes; uses
          existence-tuned params for both outcomes (slightly suboptimal
          for hard backbones).

        ``"proof_first"``:
          Two-pass with REVERSED order — proof first, then incumbent
          search. Best when most probes are backbone (most common in
          production: per-yield-gate-tightened iML1515 has many rigid
          reactions). Phase 1 (default 180s, ``proof_phase_time_limit_sec``)
          uses MIPFocus=3 / Heuristics=0.1 / Cutoff=T-0.5 / BestObjStop=T
          and exits on cutoff/infeasible/bb<T. Phase 2 (default 300s,
          ``incumbent_phase_time_limit_sec``) runs only when Phase 1
          times out, switches to MIPFocus=1 / Heuristics=0.5 / Cutoff=-1
          to find the witness.

          Pessimistic case (mostly optional probes): each probe pays
          the full Phase-1 budget before falling through to Phase 2.
          Use ``"two_pass"`` instead in that regime.

        Empirical net win is workload-dependent. A/B on a representative
        subset to pick. The chosen strategy is recorded in
        ``BackboneResult.extras["min_scan_strategy"]`` for audit.

    proof_phase_time_limit_sec : float, default 180.0
        TimeLimit for Phase 1 of ``"proof_first"`` (ignored otherwise).
    incumbent_phase_time_limit_sec : float, default 300.0
        TimeLimit for Phase 2 of ``"proof_first"`` (ignored otherwise).
    worker_log_file_template : str, optional
        Path template for per-worker log files. Workers run in their
        own processes; their stdout is captured by ipykernel → IOPub →
        VS Code, and silently dropped when the client disconnects.
        Pass a path containing ``{pid}`` (e.g.
        ``"logs/.../worker_{pid}.log"``) and the worker will attach a
        flushed ``FileHandler`` so progress survives disconnects. Tail
        with ``tail -F`` from any other shell. ``None`` disables.
    max_scan_reactions : int, optional
        Diagnostic cap. When set, after topology + FVA pre-classification
        reduce the *residual* probing pool to at most this many
        reactions by random sampling (seeded by ``sampling_seed``).
        The non-sampled reactions are NOT probed and won't appear in
        ``positive_backbone`` / ``negative_backbone`` / ``flexible`` /
        ``unknown``; ``proven_complete`` will still be ``True`` if
        every sampled reaction was conclusively classified.

        Use this for fast iteration on a new instance — pick e.g. 50
        or 100 to bound wall-clock to roughly minutes instead of hours.
        For a fair cross-strategy comparison **uniform across all four
        strategies**, slice ``objective_reaction_ids`` at the call site
        instead (this kwarg only affects the probing path inside
        ``persistent_variable_scan``).
    sampling_seed : int, default 42
        Seed for the ``max_scan_reactions`` sampler. Pass the same seed
        across runs for reproducible diagnostic samples.
    concurrent_mip_count : int, default 4
        Number of seeded concurrent MIP races per phase, only used
        when ``min_scan_strategy == "proof_first_concurrent"``.
        Threads are split ~evenly across the N races (e.g. 4 races
        on a 72-thread worker → ~18 threads each). Higher N gives
        more seed diversity at the cost of weaker per-race threads;
        4 is a reasonable default. Ignored for other strategies.
    skip_directionality_scan : bool, default True
        Skip the FU/BU directionality scan (Phase 2 of
        ``persistent_variable_scan``). Backbone classification only
        uses Phase-1 NU outcomes (always_present → positive_backbone,
        always_absent → negative_backbone, optional → flexible), so
        Phase 2 — which runs 2 MILPs per active reaction at up to
        7200s each — is wasted work for this strategy.

        Default is ``True`` (skip) because that's the only behavior
        ``backbone_by_probing`` actually uses. Set ``False`` only if
        you want the BackboneResult to reflect a directionality-scanned
        run (e.g. when running this strategy as a sanity check against
        a production workflow that DOES use FU/BU).
    cardinality_slack_k : int, default 0
        Cardinality slack ``k`` for the min+k sweep. The probe asks
        "can NU_i be forced to 0/1 while Σ NU ≥ z* − k?", i.e. it
        classifies over every solution whose ACTIVE set has cardinality
        ≤ ℓ_min + k (with ℓ_min = |E| − z*). ``0`` (default) is the
        optimal face and reproduces the previous hard-coded behaviour
        exactly.

        Raising ``k`` monotonically widens the feasible set, so it can
        only move reactions OUT of ``positive_backbone`` /
        ``negative_backbone`` and INTO ``flexible`` — never the reverse.
        ``z_star`` itself is unchanged (it is still the strict optimum);
        only the threshold ``T = z* − k`` used by the probes moves.

        Forwarded verbatim as ``persistent_variable_scan``'s
        ``cardinality_optimality_gap``. Note that the topology / FVA
        pre-classification is computed over the *unrestricted* flux
        space and is therefore valid at every ``k`` — no pre-classified
        reaction needs re-probing when ``k`` grows.
    """
    start = time.time()
    n_threads = max_threads or detect_available_threads()
    if int(cardinality_slack_k) < 0:
        msg = (
            f"[strategy=probing] cardinality_slack_k must be ≥ 0, "
            f"got {cardinality_slack_k}."
        )
        raise ValueError(msg)
    cardinality_slack_k = int(cardinality_slack_k)

    # Deprecation: `processes` is kept for API compat but silently
    # ignored — `worker_count` is the new explicit name.
    if processes is not None and processes != 1:
        logger.warning(
            "[strategy=probing] processes=%d is deprecated; use "
            "worker_count=%d instead. Falling back to worker_count=%d "
            "for this run.",
            processes, processes, worker_count,
        )

    # Compute per-worker thread budget. With worker_count=1 (default),
    # this is the same as the historic n_threads-per-probe. With
    # worker_count>1, threads are split evenly across workers.
    if worker_count < 1:
        msg = f"[strategy=probing] worker_count must be ≥ 1, got {worker_count}"
        raise ValueError(msg)
    threads_per_worker = max(1, n_threads // worker_count)
    if threads_per_worker * worker_count != n_threads:
        logger.warning(
            "[strategy=probing] max_threads=%d not evenly divisible by "
            "worker_count=%d; using threads_per_worker=%d "
            "(total in use: %d, %d threads idle).",
            n_threads, worker_count, threads_per_worker,
            threads_per_worker * worker_count,
            n_threads - threads_per_worker * worker_count,
        )

    cfg = solver_config or _build_witness_sequential_config(threads_per_worker)
    per_probe = per_probe_time_limit_sec or time_limit_sec
    parallelism_label = (
        "SEQUENTIAL" if worker_count == 1 else f"PARALLEL ({worker_count} workers)"
    )
    if min_scan_strategy == "proof_first":
        logger.info(
            "[strategy=probing] %s probes, Threads=%d per probe, "
            "min_scan_strategy=proof_first "
            "(proof_phase=%.0fs, incumbent_phase=%.0fs).",
            parallelism_label, threads_per_worker,
            proof_phase_time_limit_sec, incumbent_phase_time_limit_sec,
        )
    elif min_scan_strategy == "concurrent":
        logger.info(
            "[strategy=probing] %s probes, Threads=%d per probe "
            "(~%d per concurrent env), per-probe TimeLimit=%.0fs, "
            "min_scan_strategy=concurrent (2 envs: proof + incumbent).",
            parallelism_label, threads_per_worker,
            max(1, threads_per_worker // 2), per_probe,
        )
    elif min_scan_strategy == "proof_first_concurrent":
        logger.info(
            "[strategy=probing] %s probes, Threads=%d per probe "
            "(~%d per seeded race × %d races per phase), "
            "min_scan_strategy=proof_first_concurrent "
            "(proof_phase=%.0fs, incumbent_phase=%.0fs).",
            parallelism_label, threads_per_worker,
            max(1, threads_per_worker // max(1, concurrent_mip_count)),
            concurrent_mip_count,
            proof_phase_time_limit_sec, incumbent_phase_time_limit_sec,
        )
    else:
        logger.info(
            "[strategy=probing] %s probes, Threads=%d per probe, "
            "per-probe TimeLimit=%.0fs, min_scan_strategy=%s.",
            parallelism_label, threads_per_worker, per_probe,
            min_scan_strategy,
        )

    (
        always_present,
        always_absent,
        optional,
        undefined,
        z_star,
    ) = persistent_variable_scan(
        thermo_model=thermo_model,
        objective_reaction_ids=objective_reaction_ids,
        solver_prototype=solver_prototype,
        base_problem=None,
        solver_config=cfg,
        processes=worker_count,
        chunk_size=chunk_size,
        progress_callback=progress_callback,
        cancellation_event=cancellation_event,
        # min+k slack. Was hard-coded 0 until 2026-08-06; k=0 is byte-identical.
        cardinality_optimality_gap=cardinality_slack_k,
        cache_dir=None,
        use_topology_preprocessing=use_topology_preprocessing,
        use_dorfman_group_testing=False,  # explicitly disabled per user feedback
        use_activity_witness_in_scan=True,
        per_probe_time_limit_sec=per_probe,
        max_scan_reactions=max_scan_reactions,
        sampling_seed=sampling_seed,
        min_scan_strategy=min_scan_strategy,
        proof_phase_time_limit_sec=proof_phase_time_limit_sec,
        incumbent_phase_time_limit_sec=incumbent_phase_time_limit_sec,
        worker_log_file_template=worker_log_file_template,
        concurrent_mip_count=concurrent_mip_count,
        skip_directionality_scan=skip_directionality_scan,
    )

    pos_backbone = set(always_present.keys())
    neg_backbone = set(always_absent.keys())
    flexible = set(optional.keys())
    unknown = set(undefined.keys())

    proven = len(unknown) == 0
    n_milp = 1 + sum(
        len(d) for d in (always_present, always_absent, optional, undefined)
    )

    # z_star from persistent_variable_scan is float; round defensively.
    try:
        z_star_int = int(round(float(z_star)))
    except (TypeError, ValueError):
        z_star_int = 0

    wall = time.time() - start
    return BackboneResult(
        positive_backbone=pos_backbone,
        negative_backbone=neg_backbone,
        flexible=flexible,
        unknown=unknown,
        z_star=z_star_int,
        wall_time_sec=wall,
        n_milp_solves=n_milp,
        proven_complete=proven,
        strategy="probing",
        extras={
            "per_probe_time_limit_sec": per_probe,
            "use_topology_preprocessing": use_topology_preprocessing,
            "min_scan_strategy": min_scan_strategy,
            "proof_phase_time_limit_sec": (
                proof_phase_time_limit_sec
                if min_scan_strategy == "proof_first" else None
            ),
            "incumbent_phase_time_limit_sec": (
                incumbent_phase_time_limit_sec
                if min_scan_strategy == "proof_first" else None
            ),
            "max_scan_reactions": max_scan_reactions,
            "sampling_seed": sampling_seed if max_scan_reactions else None,
            "concurrent_mip_count": (
                concurrent_mip_count
                if min_scan_strategy == "proof_first_concurrent" else None
            ),
            "skip_directionality_scan": skip_directionality_scan,
            "cardinality_slack_k": cardinality_slack_k,
            "worker_count": int(worker_count),
            "threads_per_worker": int(threads_per_worker),
            "n_optional": len(flexible),
            "n_undefined": len(unknown),
        },
    )


# ---------------------------------------------------------------------------
# Strategy 2: pure MaxFlip enumeration.
# ---------------------------------------------------------------------------


def backbone_by_maxflip_enumeration(
    thermo_model: "ThermoModel",
    objective_reaction_ids: list[str],
    solver_prototype: "SolverInterface",
    *,
    master_solver_config: "SolverConfig | None" = None,
    enumeration_solver_config: "SolverConfig | None" = None,
    time_limit_sec: float = 2700.0,
    global_time_limit_sec: float = float("inf"),
    add_no_good_cuts: bool = False,
    use_topology_preprocessing: bool = True,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    max_threads: int | None = None,
    concurrent_mip_count: int = 1,
    maxflip_early_stop_phi: int | None = 1,
    cardinality_slack_k: int = 0,
) -> BackboneResult:
    """Strategy 2 — pure MaxFlip enumeration with new-flip objective.

    1. Run :func:`preprocess_for_enumeration` (FVA + topology) on the input.
    2. Solve the master parsimony MILP on the reduced pool.
    3. Run :func:`maxflip_enumerate` until proven complete or time-limit.
    4. Merge pre-classifications back into the full reaction set.

    Parameters
    ----------
    time_limit_sec : float, default 2700.0
        Per-iteration MILP TimeLimit (45 min) forwarded to
        ``maxflip_enumerate`` (each ``solver.optimize()`` call capped
        at this value).
    global_time_limit_sec : float, default ``float('inf')``
        Cumulative wall-clock cap on the entire MaxFlip enumeration
        loop. Default ``inf`` means: keep iterating until the algorithm
        proves completeness or hits ``max_iterations``. Set to a finite
        value (e.g. 7200.0) for a hard total budget.
    add_no_good_cuts : bool, default False
        Diagnostic flag passed through to ``maxflip_enumerate``.
    concurrent_mip_count : int, default 1
        When > 1, set Gurobi ``ConcurrentMIP = N`` on the master and
        every MaxFlip enumeration solve. Each MILP then runs N seeded
        races on Threads/N cores each (see
        ``_build_witness_sequential_config``). Bounds per-MILP variance
        on hard instances at the cost of weaker per-race threads.
        Default 1 = no concurrent (legacy behavior).
    maxflip_early_stop_phi : int, optional, default 1
        Per-MaxFlip-iteration early-stop threshold. The MILP solve
        terminates as soon as an incumbent with Φ ≥
        ``maxflip_early_stop_phi`` is found, instead of running to
        optimum. Default 1 = stop on the FIRST qualifying flip
        pattern. Set ``None`` to disable early stop (legacy: solve to
        optimum every iteration; one iteration on iML1515-scale can
        take >40 min). The completeness proof is unaffected.
    cardinality_slack_k : int, default 0
        Accepted only as ``0``. **This strategy cannot honour a min+k
        relaxation** — see ``_reject_cardinality_slack`` above for the
        algebra. Any non-zero value raises ``ValueError`` rather than
        being silently dropped. Run the k-sweep with
        :func:`backbone_by_probing`.
    """
    start = time.time()
    _reject_cardinality_slack("maxflip", cardinality_slack_k)
    n_threads = max_threads or detect_available_threads()
    seq_cfg = _build_witness_sequential_config(n_threads, concurrent_mip_count)
    if concurrent_mip_count and int(concurrent_mip_count) > 1:
        logger.info(
            "[strategy=maxflip] threads=%d (Gurobi sequential, witness-equipped, "
            "ConcurrentMIP=%d → ~%d threads per seeded race).",
            n_threads, concurrent_mip_count,
            max(1, n_threads // int(concurrent_mip_count)),
        )
    else:
        logger.info(
            "[strategy=maxflip] threads=%d (Gurobi sequential, witness-equipped).",
            n_threads,
        )

    # 1) Preprocessing.
    pre = preprocess_for_enumeration(
        thermo_model=thermo_model,
        objective_reaction_ids=objective_reaction_ids,
        use_topology=use_topology_preprocessing,
        use_fva_pre=True,
    )
    logger.info("[strategy=maxflip] %s", pre.summary_string())

    if not pre.reduced_objective_ids:
        # Everything pre-classified — no MILP needed.
        on_reduced = BackboneResult(
            z_star=-1,  # unknown without a master solve; fill in below
            wall_time_sec=time.time() - start,
            n_milp_solves=0,
            proven_complete=True,
            strategy="maxflip_enumeration",
            extras={"early_exit": "all_pre_classified"},
        )
        return _merge_preprocessing(pre, on_reduced)

    # 2) Master.
    master = solve_master_z_star(
        thermo_model=thermo_model,
        objective_reaction_ids=pre.reduced_objective_ids,
        solver_prototype=solver_prototype,
        solver_config=master_solver_config or seq_cfg,
        activity_witness_epsilon=activity_witness_epsilon,
    )

    # 3) MaxFlip enumeration.
    mf = maxflip_enumerate(
        thermo_model=thermo_model,
        objective_reaction_ids=pre.reduced_objective_ids,
        master_problem=master.master_problem,
        z_star=master.z_star,
        witness_nu=master.witness_nu,
        solver_prototype=solver_prototype,
        solver_config=enumeration_solver_config or seq_cfg,
        time_limit_sec=time_limit_sec,
        global_time_limit_sec=global_time_limit_sec,
        add_no_good_cuts=add_no_good_cuts,
        early_stop_phi=maxflip_early_stop_phi,
    )

    # 4) Wrap.
    n_milp = 1 + mf.n_iterations  # master + each MaxFlip solve
    on_reduced = BackboneResult(
        positive_backbone=set(mf.positive_backbone),
        negative_backbone=set(mf.negative_backbone),
        flexible=set(mf.flexible),
        unknown=set(),  # MaxFlip never produces "unknown"; tentative_backbone is in pos/neg
        z_star=master.z_star,
        wall_time_sec=time.time() - start,
        n_milp_solves=n_milp,
        proven_complete=mf.proven_complete,
        strategy="maxflip_enumeration",
        extras={
            "stopping_reason": mf.stopping_reason,
            "n_iterations": mf.n_iterations,
            "n_solutions_collected": mf.n_solutions_collected,
            "tentative_backbone_count": len(mf.unresolved),
            "master_wall_time_sec": master.wall_time_sec,
            "preprocessing_pool_size": len(pre.reduced_objective_ids),
            "concurrent_mip_count": (
                int(concurrent_mip_count)
                if concurrent_mip_count and int(concurrent_mip_count) > 1
                else None
            ),
            "maxflip_early_stop_phi": maxflip_early_stop_phi,
            "maxflip_per_iteration_time_limit_sec": float(time_limit_sec),
            "maxflip_global_time_limit_sec": (
                float(global_time_limit_sec)
                if global_time_limit_sec != float("inf")
                else None
            ),
        },
    )
    return _merge_preprocessing(pre, on_reduced)


# ---------------------------------------------------------------------------
# Strategy 3: L-prefix enumeration (no-good cuts) + probing.
# ---------------------------------------------------------------------------


def backbone_hybrid_lprefix_probe(
    thermo_model: "ThermoModel",
    objective_reaction_ids: list[str],
    solver_prototype: "SolverInterface",
    *,
    L: int = 20,
    enumeration_solver_config: "SolverConfig | None" = None,
    probe_solver_config: "SolverConfig | None" = None,
    probe_time_limit_sec: float = 300.0,
    enumeration_min_plus_p: int = 0,
    use_topology_preprocessing: bool = True,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    processes: int | None = None,
    max_threads: int | None = None,
    concurrent_mip_count: int = 1,
    lprefix_per_iteration_time_limit_sec: float | None = 1800.0,
    cardinality_slack_k: int = 0,
) -> BackboneResult:
    """Strategy 3 — L-prefix enumeration (no-good cuts) + per-reaction probing.

    1. Preprocess.
    2. Run :func:`find_alternative_activity_states` with ``max_attempts=L``
       to collect up to L parsimony-optimal NU patterns.
    3. From the union of those patterns, derive seen0/seen1 → unresolved.
    4. Run :func:`backbone_by_probing` on the unresolved subset to
       certify.

    The result's ``proven_complete`` is True iff the probing pass
    certifies every unresolved reaction without timeout.

    When ``concurrent_mip_count > 1`` Gurobi's ``ConcurrentMIP = N`` is
    enabled on the L-prefix enumeration solves (each MILP runs N seeded
    races on Threads/N cores). The downstream probing pass is left at
    its default behavior; pass an explicit
    ``probe_solver_config`` if you want to control its concurrency too.

    Parameters
    ----------
    lprefix_per_iteration_time_limit_sec : float, optional, default 1800.0
        Per-iteration TimeLimit applied to each L-prefix MILP solve
        (both the first call and every subsequent iteration of
        :func:`find_alternative_activity_states`). The enum config is
        deep-copied and ``time_limit_sec`` is overridden to this value
        before it's handed to the enumeration loop. This is the lprefix
        analogue of ``time_limit_sec`` in
        :func:`backbone_by_maxflip_enumeration` — without it, each
        iteration inherits ``DEFAULT_MILP_CONFIG.time_limit_sec`` (default
        7200s = 2 hours per iteration). Pass ``None`` to disable the
        cap and use whatever ``enumeration_solver_config.time_limit_sec``
        carries.
    cardinality_slack_k : int, default 0
        Cardinality slack ``k`` for the min+k sweep, applied to **both**
        stages so they share one polytope: the L-prefix enumeration gets
        ``min_plus_p = k`` (Σ NU ≥ z* − k) and the probing pass gets
        ``cardinality_slack_k = k``. ``0`` reproduces the previous
        behaviour exactly.

        Interaction with the older ``enumeration_min_plus_p``, which
        relaxes the enumeration stage ONLY:

        - ``k > 0`` and ``enumeration_min_plus_p == 0`` (its default) →
          ``k`` drives both stages. This is the intended usage.
        - ``k > 0`` and ``enumeration_min_plus_p`` set to a *different*
          value → ``ValueError``. The two would put the prefix and the
          probe on different polytopes, producing a partition that is
          neither min+k nor min+p.
        - ``k == 0`` and ``enumeration_min_plus_p > 0`` → the historical
          (mismatched) behaviour is preserved bit-for-bit, but a WARNING
          is logged. That combination has never been used by any caller
          in this repo; if you want a coherent min+p run, pass
          ``cardinality_slack_k=p`` instead.
    """
    start = time.time()
    if int(cardinality_slack_k) < 0:
        msg = (
            f"[strategy=hybrid_lprefix] cardinality_slack_k must be ≥ 0, "
            f"got {cardinality_slack_k}."
        )
        raise ValueError(msg)
    cardinality_slack_k = int(cardinality_slack_k)
    enumeration_min_plus_p = int(enumeration_min_plus_p)

    # Reconcile the new whole-runner knob with the older enumeration-only one.
    if cardinality_slack_k > 0:
        if enumeration_min_plus_p not in (0, cardinality_slack_k):
            msg = (
                f"[strategy=hybrid_lprefix] cardinality_slack_k="
                f"{cardinality_slack_k} conflicts with "
                f"enumeration_min_plus_p={enumeration_min_plus_p}. "
                f"cardinality_slack_k governs BOTH the L-prefix enumeration "
                f"and the probing pass; setting enumeration_min_plus_p to a "
                f"different value would run the two stages on different "
                f"polytopes. Pass only cardinality_slack_k."
            )
            raise ValueError(msg)
        enumeration_min_plus_p = cardinality_slack_k
    elif enumeration_min_plus_p > 0:
        logger.warning(
            "[strategy=hybrid_lprefix] enumeration_min_plus_p=%d with "
            "cardinality_slack_k=0: the L-prefix stage enumerates over "
            "min+%d while the probing pass certifies over min+0, so the "
            "returned partition mixes two polytopes (prefix-flexible is "
            "min+%d-flexible; probe-certified backbone is min+0-backbone). "
            "Preserved for backwards compatibility — pass "
            "cardinality_slack_k=%d instead for a coherent min+%d run.",
            enumeration_min_plus_p, enumeration_min_plus_p,
            enumeration_min_plus_p, enumeration_min_plus_p,
            enumeration_min_plus_p,
        )

    n_threads = max_threads or detect_available_threads()
    seq_cfg = _build_witness_sequential_config(n_threads, concurrent_mip_count)
    if processes is not None and processes != 1:
        logger.warning(
            "[strategy=hybrid_lprefix] processes=%d ignored — both the "
            "L-prefix enumeration and the probing pass run sequentially "
            "with Threads=%d.",
            processes, n_threads,
        )
    if concurrent_mip_count and int(concurrent_mip_count) > 1:
        logger.info(
            "[strategy=hybrid_lprefix] SEQUENTIAL throughout: L-prefix enumeration "
            "uses Threads=%d total with ConcurrentMIP=%d (~%d threads per seeded race); "
            "probing pass uses its own config.",
            n_threads, concurrent_mip_count,
            max(1, n_threads // int(concurrent_mip_count)),
        )
    else:
        logger.info(
            "[strategy=hybrid_lprefix] SEQUENTIAL throughout: L-prefix enumeration "
            "and probing pass each use Threads=%d.",
            n_threads,
        )

    pre = preprocess_for_enumeration(
        thermo_model=thermo_model,
        objective_reaction_ids=objective_reaction_ids,
        use_topology=use_topology_preprocessing,
        use_fva_pre=True,
    )
    logger.info("[strategy=hybrid_lprefix] %s", pre.summary_string())

    if not pre.reduced_objective_ids:
        return _merge_preprocessing(
            pre,
            BackboneResult(
                wall_time_sec=time.time() - start,
                n_milp_solves=0,
                proven_complete=True,
                strategy="hybrid_lprefix_probe",
                extras={"early_exit": "all_pre_classified"},
            ),
        )

    # 2) L-prefix enumeration (existing function, max Σ NU + no-good cuts).
    # Both first and subsequent calls are sequential, so use seq_cfg for both
    # — this used to default to BINARY_MILP_CONFIG (Threads=1) for subsequent
    # calls, which silently single-threaded the enumeration.
    enum_cfg = enumeration_solver_config or seq_cfg
    enum_subsequent_cfg = enumeration_solver_config or seq_cfg

    # Apply the per-iteration TimeLimit cap by deep-copying both configs
    # and overriding `time_limit_sec`. This is the lprefix analogue of
    # the per-iteration cap inside `maxflip_enumerate`. Without this each
    # iteration inherits DEFAULT_MILP_CONFIG's 7200s default — the same
    # hazard that hung Strategy 5 before the maxflip fix.
    if lprefix_per_iteration_time_limit_sec is not None:
        enum_cfg = enum_cfg.model_copy(deep=True)
        enum_cfg.time_limit_sec = float(lprefix_per_iteration_time_limit_sec)
        # Use a separate copy for subsequent calls in case the same object
        # was passed in via `enumeration_solver_config` — avoids one copy
        # mutating both references.
        enum_subsequent_cfg = enum_subsequent_cfg.model_copy(deep=True)
        enum_subsequent_cfg.time_limit_sec = float(
            lprefix_per_iteration_time_limit_sec
        )
        logger.info(
            "[strategy=hybrid_lprefix] Per-iteration TimeLimit capped at "
            "%.1fs (applied to both first_call_solver_config and "
            "subsequent_call_solver_config).",
            float(lprefix_per_iteration_time_limit_sec),
        )
    else:
        logger.info(
            "[strategy=hybrid_lprefix] lprefix_per_iteration_time_limit_sec=None — "
            "per-iteration TimeLimit comes from enumeration_solver_config "
            "(default DEFAULT_MILP_CONFIG = 7200s).",
        )

    enum_result = find_alternative_activity_states(
        thermo_model=thermo_model,
        solver_prototype=solver_prototype,
        reaction_focus=pre.reduced_objective_ids,
        activity_variable_type="NU",
        max_attempts=L,
        first_call_solver_config=enum_cfg,
        subsequent_call_solver_config=enum_subsequent_cfg,
        min_plus_p=enumeration_min_plus_p,
        activity_witness_epsilon=activity_witness_epsilon,
    )

    valid = enum_result.get("valid_alternatives", [])
    n_alts = len(valid)

    # 3) Build seen0/seen1 from the L collected patterns.
    seen0: dict[str, bool] = {rid: False for rid in pre.reduced_objective_ids}
    seen1: dict[str, bool] = {rid: False for rid in pre.reduced_objective_ids}

    for alt in valid:
        # Each alternative carries reactions_with_target_var_off (NU=0)
        # and reactions_with_target_var_on (NU=1).
        for rid in alt.get("reactions_with_target_var_off", []):
            if rid in seen0:
                seen0[rid] = True
        for rid in alt.get("reactions_with_target_var_on", []):
            if rid in seen1:
                seen1[rid] = True

    flexible_from_prefix = {
        rid for rid in pre.reduced_objective_ids if seen0[rid] and seen1[rid]
    }
    tentative_pos = {
        rid for rid in pre.reduced_objective_ids if seen0[rid] and not seen1[rid]
    }
    tentative_neg = {
        rid for rid in pre.reduced_objective_ids if seen1[rid] and not seen0[rid]
    }

    logger.info(
        "[strategy=hybrid_lprefix] After L=%d alternatives: "
        "%d certified flexible, %d tentative-positive, %d tentative-negative.",
        n_alts,
        len(flexible_from_prefix),
        len(tentative_pos),
        len(tentative_neg),
    )

    unresolved = sorted(tentative_pos | tentative_neg)
    n_milp_prefix = max(1, n_alts)

    # 4) Probing pass on the unresolved subset (sequential, Threads=N).
    if unresolved:
        probe_result = backbone_by_probing(
            thermo_model=thermo_model,
            objective_reaction_ids=unresolved,
            solver_prototype=solver_prototype,
            solver_config=probe_solver_config,  # None → witness_sequential default inside
            time_limit_sec=probe_time_limit_sec,
            per_probe_time_limit_sec=probe_time_limit_sec,
            processes=1,
            max_threads=n_threads,
            use_topology_preprocessing=False,  # already preprocessed
            activity_witness_epsilon=activity_witness_epsilon,
            # Same polytope as the L-prefix stage above (which received
            # min_plus_p=enumeration_min_plus_p). Keep these two in step.
            cardinality_slack_k=cardinality_slack_k,
        )
        # Merge prefix-flexible into probe-flexible. probe_result classifies
        # the unresolved set as positive_backbone / negative_backbone /
        # flexible / unknown.
        full_positive = probe_result.positive_backbone
        full_negative = probe_result.negative_backbone
        full_flexible = flexible_from_prefix | probe_result.flexible
        full_unknown = probe_result.unknown

        proven = probe_result.proven_complete
        n_milp = n_milp_prefix + probe_result.n_milp_solves
        master_z = probe_result.z_star
        probe_extras = {
            "probe_wall_time_sec": probe_result.wall_time_sec,
            "probe_n_milp": probe_result.n_milp_solves,
            "probe_n_unknown": len(full_unknown),
        }
    else:
        # Nothing to probe — all reactions resolved by the L-prefix.
        full_positive = set()
        full_negative = set()
        full_flexible = flexible_from_prefix
        full_unknown = set()
        proven = True
        n_milp = n_milp_prefix
        master_z = -1  # unknown without a master solve
        probe_extras = {"probe_skipped": True}

    on_reduced = BackboneResult(
        positive_backbone=full_positive,
        negative_backbone=full_negative,
        flexible=full_flexible,
        unknown=full_unknown,
        z_star=master_z,
        wall_time_sec=time.time() - start,
        n_milp_solves=n_milp,
        proven_complete=proven,
        strategy="hybrid_lprefix_probe",
        extras={
            "L": L,
            "cardinality_slack_k": cardinality_slack_k,
            "enumeration_min_plus_p": enumeration_min_plus_p,
            "n_alternatives_collected": n_alts,
            "n_unresolved_after_prefix": len(unresolved),
            "n_certified_flexible_in_prefix": len(flexible_from_prefix),
            "concurrent_mip_count": (
                int(concurrent_mip_count)
                if concurrent_mip_count and int(concurrent_mip_count) > 1
                else None
            ),
            "lprefix_per_iteration_time_limit_sec": (
                float(lprefix_per_iteration_time_limit_sec)
                if lprefix_per_iteration_time_limit_sec is not None
                else None
            ),
            **probe_extras,
        },
    )
    return _merge_preprocessing(pre, on_reduced)


# ---------------------------------------------------------------------------
# Strategy 4: MaxFlip prefix + probing.
# ---------------------------------------------------------------------------


def backbone_hybrid_maxflip_probe(
    thermo_model: "ThermoModel",
    objective_reaction_ids: list[str],
    solver_prototype: "SolverInterface",
    *,
    master_solver_config: "SolverConfig | None" = None,
    enumeration_solver_config: "SolverConfig | None" = None,
    probe_solver_config: "SolverConfig | None" = None,
    maxflip_time_limit_sec: float = 2700.0,
    maxflip_global_time_limit_sec: float = float("inf"),
    probe_time_limit_sec: float = 300.0,
    add_no_good_cuts: bool = False,
    use_topology_preprocessing: bool = True,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    processes: int | None = None,
    max_threads: int | None = None,
    maxflip_early_stop_phi: int | None = 1,
    probe_min_scan_strategy: str = "two_pass",
    probe_proof_phase_time_limit_sec: float = 180.0,
    probe_incumbent_phase_time_limit_sec: float = 300.0,
    probe_concurrent_mip_count: int = 4,
    cardinality_slack_k: int = 0,
) -> BackboneResult:
    """Strategy 4 — MaxFlip prefix + per-reaction probing.

    Time-limited :func:`maxflip_enumerate` (default per-iteration cap
    30 min, no global cap) followed by a probing pass on the tentative
    backbone (default 5 min per probe).

    If MaxFlip terminates with ``proven_complete = True`` (Φ ≥ 1 became
    infeasible), no probing is needed — the strategy collapses to
    Strategy 2. Otherwise:

    - ``mf.flexible`` (saw NU=0 AND NU=1 in the prefix) is CERTIFIED
      flexible — no probing needed for those reactions.
    - ``mf.unresolved = mf.positive_backbone ∪ mf.negative_backbone``
      (only one NU value seen) is TENTATIVE — probed individually.

    Parameters
    ----------
    probe_min_scan_strategy : {"two_pass", "single_pass", "proof_first", "proof_first_concurrent", "concurrent"}, default "two_pass"
        Per-probe MILP strategy passed through to
        :func:`backbone_by_probing` for the probing phase. Use
        ``"proof_first_concurrent"`` for the recommended
        proof-first/incumbent-search split with N seeded races per
        phase (controlled by ``probe_concurrent_mip_count``). See
        :func:`backbone_by_probing` for full semantics.
    probe_proof_phase_time_limit_sec : float, default 180.0
        Phase-1 (proof-search) per-probe TimeLimit. Used by
        ``"proof_first"`` and ``"proof_first_concurrent"``.
    probe_incumbent_phase_time_limit_sec : float, default 300.0
        Phase-2 (incumbent-search) per-probe TimeLimit. Used by
        ``"proof_first"`` and ``"proof_first_concurrent"``.
    probe_concurrent_mip_count : int, default 4
        Number of seeded concurrent MIP races per phase. Only used
        when ``probe_min_scan_strategy="proof_first_concurrent"``.
        Threads are split ~evenly across races (e.g. 4 races on a
        72-thread worker → ~18 threads each).
    cardinality_slack_k : int, default 0
        Accepted only as ``0``. The MaxFlip *prefix* stage inherits
        ``maxflip_enumerate``'s equality lock, so this runner cannot
        honour a min+k relaxation even though its probe stage could —
        running the two stages on different polytopes would be worse
        than refusing. See ``_reject_cardinality_slack`` for the algebra.
        Any non-zero value raises ``ValueError``.
    """
    start = time.time()
    _reject_cardinality_slack("hybrid_maxflip", cardinality_slack_k)
    n_threads = max_threads or detect_available_threads()
    seq_cfg = _build_witness_sequential_config(n_threads)
    if processes is not None and processes != 1:
        logger.warning(
            "[strategy=hybrid_maxflip] processes=%d ignored — both the "
            "MaxFlip prefix and the probing pass run sequentially with "
            "Threads=%d.",
            processes, n_threads,
        )
    logger.info(
        "[strategy=hybrid_maxflip] SEQUENTIAL throughout: MaxFlip prefix "
        "and probing pass each use Threads=%d.",
        n_threads,
    )

    pre = preprocess_for_enumeration(
        thermo_model=thermo_model,
        objective_reaction_ids=objective_reaction_ids,
        use_topology=use_topology_preprocessing,
        use_fva_pre=True,
    )
    logger.info("[strategy=hybrid_maxflip] %s", pre.summary_string())

    if not pre.reduced_objective_ids:
        return _merge_preprocessing(
            pre,
            BackboneResult(
                wall_time_sec=time.time() - start,
                n_milp_solves=0,
                proven_complete=True,
                strategy="hybrid_maxflip_probe",
                extras={"early_exit": "all_pre_classified"},
            ),
        )

    # 1) Master.
    master = solve_master_z_star(
        thermo_model=thermo_model,
        objective_reaction_ids=pre.reduced_objective_ids,
        solver_prototype=solver_prototype,
        solver_config=master_solver_config or seq_cfg,
        activity_witness_epsilon=activity_witness_epsilon,
    )

    # 2) MaxFlip prefix.
    mf = maxflip_enumerate(
        thermo_model=thermo_model,
        objective_reaction_ids=pre.reduced_objective_ids,
        master_problem=master.master_problem,
        z_star=master.z_star,
        witness_nu=master.witness_nu,
        solver_prototype=solver_prototype,
        solver_config=enumeration_solver_config or seq_cfg,
        time_limit_sec=maxflip_time_limit_sec,
        global_time_limit_sec=maxflip_global_time_limit_sec,
        add_no_good_cuts=add_no_good_cuts,
        early_stop_phi=maxflip_early_stop_phi,
    )

    if mf.proven_complete:
        # Strategy 4 collapses to Strategy 2 — no probing pass needed.
        on_reduced = BackboneResult(
            positive_backbone=set(mf.positive_backbone),
            negative_backbone=set(mf.negative_backbone),
            flexible=set(mf.flexible),
            unknown=set(),
            z_star=master.z_star,
            wall_time_sec=time.time() - start,
            n_milp_solves=1 + mf.n_iterations,
            proven_complete=True,
            strategy="hybrid_maxflip_probe",
            extras={
                "stopping_reason": mf.stopping_reason,
                "n_maxflip_iterations": mf.n_iterations,
                "probe_skipped": True,
            },
        )
        return _merge_preprocessing(pre, on_reduced)

    # 3) Probing pass on tentative backbone.
    unresolved = sorted(mf.unresolved)
    logger.info(
        "[strategy=hybrid_maxflip] MaxFlip prefix done: "
        "%d certified flexible (no probe needed), %d tentative "
        "(positive=%d, negative=%d) → probe with strategy=%s, "
        "concurrent_mip_count=%d.",
        len(mf.flexible),
        len(unresolved),
        len(mf.positive_backbone),
        len(mf.negative_backbone),
        probe_min_scan_strategy,
        probe_concurrent_mip_count
        if probe_min_scan_strategy == "proof_first_concurrent"
        else 1,
    )
    if not unresolved:
        # mf says incomplete but unresolved is empty — defensive case.
        on_reduced = BackboneResult(
            positive_backbone=set(mf.positive_backbone),
            negative_backbone=set(mf.negative_backbone),
            flexible=set(mf.flexible),
            unknown=set(),
            z_star=master.z_star,
            wall_time_sec=time.time() - start,
            n_milp_solves=1 + mf.n_iterations,
            proven_complete=False,
            strategy="hybrid_maxflip_probe",
            extras={
                "stopping_reason": mf.stopping_reason,
                "n_maxflip_iterations": mf.n_iterations,
                "probe_skipped": True,
                "note": "incomplete_with_empty_unresolved",
            },
        )
        return _merge_preprocessing(pre, on_reduced)

    probe_result = backbone_by_probing(
        thermo_model=thermo_model,
        objective_reaction_ids=unresolved,
        solver_prototype=solver_prototype,
        solver_config=probe_solver_config,  # None → witness_sequential default inside
        time_limit_sec=probe_time_limit_sec,
        per_probe_time_limit_sec=probe_time_limit_sec,
        processes=1,
        max_threads=n_threads,
        use_topology_preprocessing=False,  # already preprocessed
        activity_witness_epsilon=activity_witness_epsilon,
        min_scan_strategy=probe_min_scan_strategy,
        proof_phase_time_limit_sec=probe_proof_phase_time_limit_sec,
        incumbent_phase_time_limit_sec=probe_incumbent_phase_time_limit_sec,
        concurrent_mip_count=probe_concurrent_mip_count,
    )

    # Merge: probe_result classifies the unresolved set into pos/neg/flex/unknown.
    # MaxFlip already certified `flexible` from the prefix.
    full_positive = probe_result.positive_backbone
    full_negative = probe_result.negative_backbone
    full_flexible = set(mf.flexible) | probe_result.flexible
    full_unknown = probe_result.unknown

    on_reduced = BackboneResult(
        positive_backbone=full_positive,
        negative_backbone=full_negative,
        flexible=full_flexible,
        unknown=full_unknown,
        z_star=master.z_star,
        wall_time_sec=time.time() - start,
        n_milp_solves=1 + mf.n_iterations + probe_result.n_milp_solves,
        proven_complete=probe_result.proven_complete and len(full_unknown) == 0,
        strategy="hybrid_maxflip_probe",
        extras={
            "maxflip_stopping_reason": mf.stopping_reason,
            "n_maxflip_iterations": mf.n_iterations,
            "n_unresolved_after_maxflip": len(unresolved),
            "n_certified_flexible_in_maxflip": len(mf.flexible),
            "maxflip_per_iteration_time_limit_sec": float(maxflip_time_limit_sec),
            "maxflip_global_time_limit_sec": (
                float(maxflip_global_time_limit_sec)
                if maxflip_global_time_limit_sec != float("inf")
                else None
            ),
            "probe_wall_time_sec": probe_result.wall_time_sec,
            "probe_n_milp": probe_result.n_milp_solves,
            "probe_n_unknown": len(full_unknown),
            "probe_min_scan_strategy": probe_min_scan_strategy,
            "probe_concurrent_mip_count": (
                int(probe_concurrent_mip_count)
                if probe_min_scan_strategy == "proof_first_concurrent"
                else None
            ),
            "probe_proof_phase_time_limit_sec": (
                float(probe_proof_phase_time_limit_sec)
                if probe_min_scan_strategy in (
                    "proof_first", "proof_first_concurrent"
                )
                else None
            ),
            "probe_incumbent_phase_time_limit_sec": (
                float(probe_incumbent_phase_time_limit_sec)
                if probe_min_scan_strategy in (
                    "proof_first", "proof_first_concurrent"
                )
                else None
            ),
        },
    )
    return _merge_preprocessing(pre, on_reduced)


# ---------------------------------------------------------------------------
# Certified-superset driver: the model-reduction workflow MT-lumper Stage-4 algorithm (5 stages:
# cardinality min -> in-subsystem max -> parsimonious-flux floor -> K-best
# enumeration -> certified residual scan), promoted to the shared analysis
# layer (Stage 3, 2026-05-28). Strategy + certified flag are parameters;
# workflow env-var policy stays in the caller.
# ---------------------------------------------------------------------------


# Public Stage-4 strategy names (2026-05-29 rename, anchored to the OR/SAT
# literature in papers/mongoose). Old keys are accepted as deprecated aliases
# for one release and normalized to the new names at entry:
#   exhaustive_enumeration ← kbest_no_layers   (no-good / canonical cuts)
#   expansion              ← expansion_kbest   (MGA / Hop-Skip-Jump)
#   per_reaction_scan      ← scan              (per-reaction = binary FVA)
#   maxflip, max_coverage, convergence_kbest   (unchanged)
_STRATEGY_ALIASES = {
    "kbest_no_layers": "exhaustive_enumeration",
    "expansion_kbest": "expansion",
    "scan": "per_reaction_scan",
}


def solve_certified_superset(
    thermo_model: "ThermoModel | BaseMetabolicModel",
    objective_reaction_ids: list[str],
    in_subsystem_rxn_ids: set[str],
    *,
    solver_prototype: "SolverInterface",
    solver_config,
    K: int,
    M: int,
    gap: float,
    strategy: str = "expansion",
    certified: bool = True,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    k_hard_cap: int = 200,
    sparse_phi: bool = True,
    precomputed_context: "SupersetContext | None" = None,
    context_only: bool = False,
    undefined_as_optional: bool = False,
    # ---- strategy="maxflip" budget knobs (2026-08-06) --------------------- #
    # Previously hard-coded literals in the maxflip branch below. Exposed so a
    # benchmark can run maxflip uncapped (or on a stated budget) instead of
    # silently reporting a 600 s time-limited prefix as if it were a converged
    # result. ``None`` reproduces the historical literals exactly.
    maxflip_time_limit_sec: float | None = None,
    maxflip_global_time_limit_sec: float | None = None,
    # NB different convention, inherited from ``maxflip_enumerate``: here
    # ``None`` means "disable the early stop" (solve every iteration to
    # optimality), NOT "use the default". The default is therefore the literal
    # 1 that this branch previously passed.
    maxflip_early_stop_phi: int | None = 1,
    # ---- strategy="per_reaction_scan" pool knobs (2026-08-06) ------------- #
    # ``None`` = the historical behaviour: persistent_variable_scan auto-sizes
    # its pool via compute_scan_worker_layout() and applies no per-probe cap.
    scan_processes: int | None = None,
    scan_per_probe_time_limit_sec: float | None = None,
) -> "CertifiedSupersetResult | SupersetContext":
    """Five-stage solve: cardinality min → in-subsystem max →
    parsimonious flux → K-best enumeration → rank + union.

    (Docstring updated 2026-05-24 to match the canonical 5-stage
    naming; previously this function's docstring used a different,
    older 4-stage numbering that obscured the linear progression.
    Each stage warm-starts from the prior stage's primal solution
    via MIPStart for fast convergence at our model scale.)

    Stage 1 — Cardinality min → z*:
              ``max Σ NU_r``. Solved with tightened MIPGap (1e-9) so
              the cardinality optimum is genuinely tight; using
              ``MIPGap = 1e-4`` lets Gurobi terminate early with a
              suboptimal cardinality on objectives ~10⁴.
    Stage 2 — In-subsystem max at z* lock → s_max:
              Lock ``Σ NU_r ≥ z*``; minimize ``Σ NU_r`` over
              in-subsystem reactions. Equivalently: maximize the
              number of biology-canonical reactions in any
              z*-cardinality solution. Skipped when no in-subsystem
              reactions overlap with the scan objective.
              Warm-started with Stage 1's primal solution.
    Stage 3 — Parsimonious flux at z* + s* locks → P_floor:
              Lock cardinality (Σ NU = z*) AND in-subsystem
              (Σ NU(in_sub) ≤ |in_sub| − s_max). Minimize
              ``Σ (v_forward + v_reverse)`` over every reaction
              (= ``Σ |v_r|`` via TFBA split-flux). Defines the
              parsimonious-flux floor for Stage 4's slack window.
              Warm-started with Stage 2's primal solution
              (or Stage 1's if Stage 2 skipped).
    Stage 4 — Hybrid enumeration (2026-05-27 redesign, 3 layers):
              for k = 1, …, K_EFFECTIVE (= ``min(K, 2 × |candidates|, k_hard_cap)``;
              ``k_hard_cap`` defaults to 200, raise it to uncap the loop):
                  if ``always_inactive`` is empty:
                      break  (superset is provably complete)
                  add no-good cut: ``Σ_{r ∈ A_{k-1}} NU_r ≥ 1``
                  add Layer-1 SUPERSET-EXPANSION cut:
                      ``Σ_{r ∈ always_inactive} NU_r ≤ |always_inactive| − 1``
                      (force at least one previously-always-inactive
                      reaction to flip active this iteration — strictly
                      grows the superset by ≥ 1 reaction per iteration)
                  add hard slack constraint:
                      ``Σ_r (f_r + b_r) ≤ p_slack`` (the exact parsimony
                      window; no buffer)
                  solve ``max Σ NU_scan`` with BestObjStop = Cutoff =
                      z* − 0.5 (constant on the feasible region under
                      the cardinality lock; first incumbent at z*
                      terminates immediately)
                  if infeasible / cutoff: break (polytope exhausted)
                  record A_k; update superset_union and always_inactive
                  Layer-2 EARLY-EXIT: if the last M_CONVERGE=5 iterations
                      added 0 new reactions to the superset, break
              Layer-3 PER-REACTION SCAN FALLBACK (the pattern of another workflow):
                  if k = K_EFFECTIVE and always_inactive is non-empty,
                  probe each remaining candidate r by solving with
                  ``NU_r = 0`` pinned; r is reachable iff the MILP is
                  feasible. Bounded by ``|always_inactive|`` MILPs.
              Each iteration warm-starts from the prior iteration's
              primals (Gurobi's MIPStart repair handles the new cuts
              by flipping violating NU variables).
    Stage 5 — Top-M ranking + union → per-task superset:
              Sort solutions by ``|active ∩ in_subsystem|`` desc,
              flux ascending. Keep the top M. Union their active sets
              → per-task superset.

    Returns
    -------
    (z_primary, P_floor, n_solutions, superset_union, per_entry_info)
      - ``z_primary`` = Σ NU_r at the lock (= |R_scan| − cardinality)
      - ``P_floor`` = first iteration's parsimonious flux total
      - ``n_solutions`` = number of distinct alternatives enumerated
        (≤ K; may be 1 if Stage 2's optimum has no near-parsimonious
        alternatives)
      - ``superset_union`` = union of the top-M alternatives' active
        sets (= the per-task superset)
      - ``per_entry_info`` = list of dicts, one per alternative, each
        with ``{rank, n_active, n_in_subsystem, n_off_subsystem,
        flux_sum, kept}``. Used by the caller for diagnostics.
    """
    from stoika.analysis.parsimony.reaction_activity.alternative_states import (
        create_activity_witness_constraints,
    )
    from stoika.optim import (
        OptimizationConstraint, OptimizationObjective, ProblemBuilder,
    )

    n = len(objective_reaction_ids)

    # Helper: apply a MIPStart to a solver from a prior stage's
    # full primal solution. Binary / integer variables are rounded
    # explicitly to {0, 1} so Gurobi accepts them as integer-feasible
    # without an internal repair pass.
    #
    # Phase 1.6 (BLD) 2026-05-24 diagnostic finding: the per-stage
    # MILPs cold-solve to time-limit-no-incumbent at our model scale
    # (5,900 mets × ~9,000 scan-pool reactions × 1e4 binaries).
    # Passing the prior stage's full primal solution makes each next
    # stage near-instant (Gurobi accepts the warm point + only refines
    # the objective). Without warm-start, Stage 2 and Stage 3
    # routinely time out even though the polytope contains
    # Stage 1's known-valid integer point.
    def _apply_mipstart(solver, primals: dict) -> int:
        gm = solver._solver_problem  # noqa: SLF001 — Gurobi internal
        gm.NumStart = 1
        n_set = 0
        for var in gm.getVars():
            if var.VarName not in primals:
                continue
            v = primals[var.VarName]
            if var.VType in ("B", "I"):
                var.Start = 1.0 if float(v) > 0.5 else 0.0
            else:
                var.Start = float(v)
            n_set += 1
        return n_set

    # ---------------------------------------------------------------- #
    # Stage 1: cardinality min → z*                                     #
    # ---------------------------------------------------------------- #
    # Tighten MIPGap to 1e-9 for Stage 1 only. DEFAULT_MILP_CONFIG's
    # default MIPGap = 1e-4 is fine for huge weighted objectives, but
    # for the pure-cardinality objective (~10⁴), 1e-4 gap = 1 → Gurobi
    # may terminate with a 4-vs-5 cardinality discrepancy. We need
    # exact integer optimum here.
    # ============================================================== #
    # SOLVER CONFIGS — ONE PER OBJECTIVE-TYPE.
    #
    # The MT-lumper k-best driver solves master MILPs at five stages
    # in sequence. The OBJECTIVE TYPE differs across stages, and the
    # correct MIP-gap termination criterion differs with it. Mixing
    # them up has caused real bugs (the post-biomass-refactor smoke
    # surfaced a Stage 3 wall-clock bottleneck that traced exactly to
    # a stage-3 solve using a stage-1 absolute-gap tolerance). Hence
    # two SEPARATE configs with semantically loud names so that the
    # next reader (likely future-me) cannot mix them up.
    #
    # Stages 1 and 2 — SUM-OF-INTEGERS objective.
    # ------------------------------------------------------------
    #   Stage 1: max Σ NU_r over the scan-objective reactions
    #            (cardinality min on the active reactions).
    #   Stage 2: min Σ NU_r over the in-subsystem reactions
    #            (in-subsystem max active count at the cardinality
    #            optimum).
    #   Both objectives are sums of binary (or integer) variables, so
    #   the OPTIMUM IS AN INTEGER. The classical termination criterion
    #   is "best - best_bound < 1" — i.e., ``MIPGapAbs < 1.0``. The
    #   BINARY_MILP_CONFIG default (``milp_gap_absolute = 0.99``) is
    #   exactly this. Relative gap is irrelevant when the optimum is
    #   in the tens-to-thousands range; the absolute gap of 0.99
    #   is the meaningful termination criterion. We also tighten the
    #   relative gap to 1e-9 as a belt-and-braces guard against
    #   premature termination on huge weighted objectives.
    #
    # Stages 3 and 4 — SUM-OF-CONTINUOUS-FLUXES objective.
    # ------------------------------------------------------------
    #   Stage 3: min Σ_r (f_r + b_r) — the parsimonious flux total
    #            (sum of forward + reverse split flux variables, all
    #            continuous, non-negative).
    #   Stage 4: same objective, with integer cuts excluding each
    #            previous iteration's active set.
    #   The objective is CONTINUOUS, and on Recon3D-scale models it
    #   can reach hundreds-to-thousands of mmol/gDW/h. An absolute
    #   gap of 0.99 on a total of 1000 mmol = 0.1 % relative, a
    #   tolerance that turns every per-task Stage 3 into the
    #   wall-clock bottleneck. The right criterion here is a
    #   RELATIVE gap (a fixed fraction of the objective value), not
    #   an absolute gap. We use 1e-4 (0.01 % relative — appropriate
    #   for the continuous scale) and disable the absolute gap by
    #   setting it to a value far above any plausible objective.
    # ============================================================== #
    # ----------------------------------------------------------------
    # Stages 1 / 2 / 4 — SUM-OF-BINARIES OBJECTIVE  (cfg_sum_of_binaries)
    # ----------------------------------------------------------------
    # The objectives here are sums of BINARY variables (Σ NU_r, Σ NU_in_sub).
    # The optimum is an INTEGER. The classical termination criterion is
    # "best - best_bound < 1.0" — i.e., MIPGapAbs = 0.99 — which is the
    # tightest non-trivial proof of integer optimality.
    # Relative gap is irrelevant for integer optima (a 1e-9 relative gap on
    # an objective ≈ 7000 would demand a 7e-6 absolute gap, which is much
    # tighter than the integer-classical 0.99). We pin MIPGap = 1e-9 as a
    # belt-and-braces guard but the binding criterion is MIPGapAbs = 0.99.
    cfg_sum_of_binaries = solver_config.model_copy(deep=True)
    cfg_sum_of_binaries.milp_gap_absolute = 0.99
    cfg_sum_of_binaries.milp_gap_relative = 1e-9
    cfg_sum_of_binaries.solver_specific_params.setdefault(
        "gurobi", {},
    )
    # Disable presolve AGGREGATION (2026-05-29). On the TFBA Big-M + cardinality-
    # equality (Σ NU = z*) + parsimony-slack (Σ|v| ≤ p_slack) + activity-witness
    # system at genome scale, Gurobi's presolve aggregation step (folding those
    # dense rows together to eliminate variables) makes a numerical reduction
    # error that FALSELY proves the Stage-4 "find another active alternative"
    # search infeasible — so enumeration reports "exhausted" prematurely and
    # UNDER-COUNTS the superset (a genome-scale task dropped the near-parsimony-boundary
    # routes URIt/URIt2 that are provably reachable). It is config- and
    # objective-independent, and scale-dependent: it fires once fluxes are
    # well-scaled (demand floor ≳ 1e-3), which is exactly why raising the floor
    # for speed exposed it. PINNING a reaction's NU=0 (per-reaction probing)
    # sidesteps it — that's why scan/certify are reliable and the search
    # heuristics weren't. Bisection: Aggregate=0 (or Presolve=0) recovers the
    # full superset; NumericFocus does not. Aggregate=0 keeps the rest of
    # presolve (most of its speedup) while removing only the faulty step.
    # setdefault so an explicit caller override is respected.
    cfg_sum_of_binaries.solver_specific_params["gurobi"].setdefault("Aggregate", 0)

    # ----------------------------------------------------------------
    # Stage 3 — SUM-OF-FLUXES OBJECTIVE  (cfg_sum_of_fluxes)
    # ----------------------------------------------------------------
    # The objective here is Σ_r (f_r + b_r), the parsimonious flux total —
    # a sum of continuous (non-negative real-valued) flux variables. The
    # optimum is a CONTINUOUS value, typically in the hundreds-to-thousands.
    # For continuous optima the correct termination criterion is a tight
    # RELATIVE gap (a fixed fraction of the objective value).
    #
    # The classical absolute-gap criterion ``MIPGapAbs < 1.0`` (= 0.99) is
    # WRONG here: for an objective of ~300, MIPGapAbs = 0.99 means stopping
    # within 1 unit of the optimum, which is only 0.3% relative — far
    # looser than the 1e-4 relative tolerance we want. The relative gap of
    # 1e-4 (= 0.01%) is the essential criterion; the absolute gap is
    # set to 1e-10 (= effectively disabled) so the relative criterion is
    # what actually fires.
    #
    # 2026-05-27 history. The original implementation used
    # MIPGapAbs = 1e30, intending to disable the absolute gap. That was
    # wrong about Gurobi semantics: Gurobi terminates when EITHER MIPGap
    # OR MIPGapAbs is satisfied; a 1e30 absolute is trivially satisfied
    # by ANY feasible incumbent (best_obj − best_bound < 1e30 by
    # definition of finite floats), so the solver terminated at the
    # first feasible incumbent. Observable symptom: P_floor varied from
    # 301 to 316 across two runs on the same model + task. Fix is to set
    # MIPGapAbs = 1e-10 (the disable-absolute idiom in Gurobi: tight
    # enough that the relative gap fires first on any meaningful
    # objective; an absolute gap of 1e-10 is unreachable on a continuous
    # objective in the hundreds).
    cfg_sum_of_fluxes = solver_config.model_copy(deep=True)
    cfg_sum_of_fluxes.milp_gap_absolute = 1e-10
    cfg_sum_of_fluxes.milp_gap_relative = 1e-4
    cfg_sum_of_fluxes.solver_specific_params.setdefault(
        "gurobi", {},
    )
    # Same presolve-aggregation guard as cfg_sum_of_binaries (see the long
    # comment above): any min-Σ|v| search with a forbid/no-good cut over this
    # constraint system hits the identical false-infeasible. Aggregate=0.
    cfg_sum_of_fluxes.solver_specific_params["gurobi"].setdefault("Aggregate", 0)

    # ---- Certified-mode flag (Patches 2/3) -------------------------- #
    # In certified mode (default ON) the Stage-4 target is the EXACT
    # active superset A* over the admissible polytope G; Stages 1-3 must
    # be solved to genuine optimality (else z*/S_max/P* are not
    # certified and the result cannot be called exact), and a certified
    # residual scan certifies every not-seen-active reaction as either
    # reachable, certified-absent, or undefined. Set
    # STAGE4_CERTIFIED=0 for the legacy fast/heuristic behaviour
    # (suboptimal-tolerant locks, no residual certification). The Stage-4
    # slack RHS is always the exact p_slack = P_floor·(1+gap) regardless.
    _CERTIFIED = certified
    # strategy="scan" runs the full per-reaction MIN scan
    # (persistent_variable_scan) over the SAME structural polytope G as the
    # maxflip / expansion_kbest seeders, using its native per-probe witness.
    # It is self-certifying (it classifies every reaction present/optional/
    # absent/undefined directly), so it bypasses the residual certify pass
    # and always uses the exact (buffer=1.0) slack window.
    # Accept deprecated strategy keys; normalize to the canonical names so
    # every downstream comparison (_STRATEGY, the dispatch below) sees them.
    strategy = _STRATEGY_ALIASES.get(strategy, strategy)
    _is_scan = strategy == "per_reaction_scan"
    # Tracks whether the slack window is anchored on a CERTIFIED P*.
    # Flipped to False if Stage 3 returns a non-optimal incumbent.
    p_floor_certified = True

    builder = ProblemBuilder()
    stage1 = builder.build_tfba_problem(thermo_model)
    witness = create_activity_witness_constraints(
        thermo_model,
        objective_reaction_ids,
        activity_witness_epsilon=activity_witness_epsilon,
    )
    stage1.constraints.extend(witness)
    stage1_obj: dict[str, float] = {}
    for rxn_id in objective_reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
            stage1_obj[rxn.not_use_variable_name] = 1.0
        except KeyError:
            continue
    stage1.objective = OptimizationObjective(
        expression=stage1_obj, direction="max",
    )
    if precomputed_context is not None:
        # Replay a shared Stage-1–3 context (build_superset_context): skip the
        # cardinality MILP and restore z*. Guarantees every strategy evaluated
        # against this context shares the identical polytope G.
        z_star = int(precomputed_context.z_star)
        n_active_at_min = n - z_star
        stage1_primals = {}
        logger.info(
            "[k-best] Stage 1: restored cardinality optimum z*=%d from "
            "precomputed context (Stage-1 MILP skipped).", z_star,
        )
    else:
        solver1 = type(solver_prototype)()
        solver1.build_problem_from_abstract(stage1, config=cfg_sum_of_binaries)
        sol1 = solver1.optimize()
        # Stage 1 defines z*. In certified mode z* MUST be proven optimal —
        # a suboptimal cardinality would make every downstream lock wrong.
        _stage1_ok = ("optimal",) if _CERTIFIED else ("optimal", "suboptimal")
        if sol1.status not in _stage1_ok:
            msg = (
                f"[k-best] Stage 1 (cardinality) did not reach certified "
                f"optimality (status={sol1.status!r}, certified={_CERTIFIED}). "
                f"z* is the foundation of the Stage-4 polytope; refusing to "
                f"proceed on an uncertified cardinality optimum."
            )
            raise RuntimeError(msg)
        z_star = int(round(float(sol1.objective_value or 0.0)))
        n_active_at_min = n - z_star
        logger.info(
            "[k-best] Stage 1: cardinality optimum z*=%d (= %d active "
            "reactions); enumerating up to K=%d alternatives by integer "
            "cuts, slack=%.0f%% on parsimonious flux.",
            z_star, n_active_at_min, K, 100 * gap,
        )
        # Capture Stage 1's full primal solution for warm-starting Stage 2.
        stage1_primals = dict(sol1.primals)

    # ---------------------------------------------------------------- #
    # Stage 2: max in-subsystem active count at cardinality optimum    #
    # ---------------------------------------------------------------- #
    # (Was previously called "Stage 1.5" — renamed 2026-05-24 for
    # clarity; the 1.5 numbering was a vestige of an earlier 4-stage
    # design and obscured the linear stage progression.)
    #
    # Among all solutions at z* = optimal cardinality, find the one
    # that maximizes the number of in-subsystem reactions active.
    # Equivalently: minimize the number of in-subsystem reactions
    # whose NU_r = 1 (= inactive), subject to the cardinality lock.
    #
    # Lock the resulting S_max as a hard constraint in Stage 3:
    #
    #     Σ_{r ∈ in_subsystem ∩ R_scan} NU_r ≤ |in_sub| − S_max
    #
    # which forces every alternative to keep at least S_max
    # in-subsystem reactions active. This prunes biology-non-canonical
    # alternatives from the polytope, drastically reducing the number
    # of distinct subsets we have to enumerate in Stage 4.
    #
    # Skipped (S_max = 0, no constraint added) when no in-subsystem
    # reactions overlap with the scan objective — graceful
    # degradation for tasks with sparse subsystem hints (e.g., a
    # ROS-detoxification task if the alias map doesn't cover ROS-specific
    # subsystems).
    #
    # Stage 1 → Stage 2 warm-start: Stage 1's primal solution IS a
    # feasible point for Stage 2 (Stage 2 = Stage 1 + cardinality lock
    # at Σ NU = z*; Stage 1's optimum trivially satisfies this lock).
    # Without warm-start, Gurobi cold-solves and routinely fails to
    # find any integer-feasible incumbent in 5-10 minutes at our
    # model scale.
    in_subsystem_in_scan = [
        rxn_id for rxn_id in objective_reaction_ids
        if rxn_id in in_subsystem_rxn_ids
    ]
    from stoika.analysis.parsimony.subsystem_coverage import (
        solve_subsystem_coverage,
    )
    s_max: int = 0
    stage2_primals: dict | None = None  # populated if Stage 2 succeeds
    if precomputed_context is not None:
        s_max = int(precomputed_context.s_max)
        logger.info(
            "[k-best] Stage 2: restored S_max=%d from precomputed context "
            "(Stage-2 MILP skipped).", s_max,
        )
    else:
        s_max, stage2_primals = solve_subsystem_coverage(
            thermo_model,
            builder=builder,
            witness=witness,
            cardinality_lock_expr=stage1_obj,
            z_star=z_star,
            in_subsystem_in_scan=in_subsystem_in_scan,
            solver_config=cfg_sum_of_binaries,
            solver_prototype=solver_prototype,
            stage1_primals=stage1_primals,
            apply_mipstart=_apply_mipstart,
            certified=_CERTIFIED,
        )

    # ---------------------------------------------------------------- #
    # Build parsimonious objective + cardinality lock (reused per iter)#
    # ---------------------------------------------------------------- #
    # Parsimonious objective: min Σ (v_f,r + v_r,r) over all reactions.
    # Cardinality lock: Σ NU_r over R_scan ≥ z*. Re-built each
    # iteration with accumulated integer cuts.
    pars_obj: dict[str, float] = {}
    for rxn in thermo_model.reactions:
        pars_obj[rxn.forward_variable_name] = 1.0
        pars_obj[rxn.reverse_variable_name] = 1.0

    # Cache the NU variable name per scan-objective reaction for
    # integer-cut construction.
    nu_var_name: dict[str, str] = {}
    for rxn_id in objective_reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
            nu_var_name[rxn_id] = rxn.not_use_variable_name
        except KeyError:
            continue

    # Helper that builds the base stage2/4 problem (without the
    # objective or integer cuts). Reused for Stage 3 (compute
    # P_floor) and Stage 4 (enumerate alternatives).
    def _build_locked_problem(include_witness: bool = True,
                              include_cardinality: bool = True):
        # ``include_witness`` / ``include_cardinality`` let the scan strategy
        # request the structural locks (in-subsystem + caller-added slack)
        # WITHOUT the global witness or the exact cardinality lock, so
        # persistent_variable_scan can apply its own per-probe witness and
        # discover z* itself (max Σ NU over the locks = z*).
        prob = builder.build_tfba_problem(thermo_model)
        if include_witness:
            prob.constraints.extend(witness)
        if include_cardinality:
            prob.constraints.add(
                OptimizationConstraint(
                    name="MT_LUMP_CARDINALITY_LOCK",
                    expression=dict(stage1_obj),  # = Σ NU_r over R_scan
                    lb=float(z_star),
                    ub=float(z_star),  # exact equality (Patch 1): Σ NU = z*
                )
            )
        # S* lock. Force every alternative to use at least s_max
        # in-subsystem reactions active (= equivalently, at most
        # |in_sub| − s_max in-subsystem NU=1). Skipped when s_max=0.
        if in_subsystem_in_scan and s_max > 0:
            n_in_sub_local = len(in_subsystem_in_scan)
            s_lock_expr_local: dict[str, float] = {}
            for rxn_id in in_subsystem_in_scan:
                try:
                    rxn = thermo_model.reactions.get_by_id(rxn_id)
                except KeyError:
                    continue
                s_lock_expr_local[rxn.not_use_variable_name] = 1.0
            prob.constraints.add(
                OptimizationConstraint(
                    name="MT_LUMP_SUBSYSTEM_LOCK",
                    expression=s_lock_expr_local,
                    ub=float(n_in_sub_local - s_max),
                )
            )
        return prob

    # ---------------------------------------------------------------- #
    # Stage 3: compute P_floor (parsimonious flux at z* + S*)            #
    # ---------------------------------------------------------------- #
    # ONE MILP solve with min Σ |v_r| objective and the two locks. The
    # objective is continuous (sum of forward + reverse split flux
    # variables), so we use ``cfg_sum_of_fluxes`` with relative-only
    # MIP gap (1e-4) and the absolute gap effectively disabled. Using
    # ``cfg_sum_of_binaries`` (with the integer-stage MIPGapAbs = 0.99) would
    # demand 0.1 % relative tolerance on a Recon3D-scale parsimonious
    # total and turn this stage into a per-task bottleneck.
    if precomputed_context is not None:
        # Replay the shared Stage-3 outputs (P_floor / slack window) — the
        # Stage-3 parsimonious-flux MILP is the most expensive of the three
        # and is often a time-limited incumbent, so reusing it (rather than
        # re-solving per strategy) is what keeps the slack window — and thus
        # the polytope G — identical across strategies.
        p_floor = float(precomputed_context.p_floor)
        p_slack = float(precomputed_context.p_slack)
        p_floor_certified = bool(precomputed_context.p_floor_certified)
        stage3_primals = dict(precomputed_context.stage3_primals)
        # Stand-in for the Stage-3 SolverResult so the maxflip branch's
        # decode_nu_solution(sol3, ...) works when Stage 3 was replayed
        # (it reads only ``sol3.primals``).
        from types import SimpleNamespace
        sol3 = SimpleNamespace(primals=stage3_primals)
        logger.info(
            "[k-best] Stage 3: restored P_floor=%.6g (slack Σ|v| ≤ %.6g) from "
            "precomputed context (Stage-3 MILP skipped).", p_floor, p_slack,
        )
    else:
        stage3 = _build_locked_problem()
        stage3.objective = OptimizationObjective(
            expression=pars_obj, direction="min",
        )
        solver3 = type(solver_prototype)()
        solver3.build_problem_from_abstract(stage3, config=cfg_sum_of_fluxes)
        # Warm-start Stage 3 with the best prior stage's primal solution.
        # Stage 2's solution (if available) is the tightest — it
        # satisfies both the cardinality lock AND the in-subsystem
        # maximization, so it's a feasible point for Stage 3's polytope
        # (Stage 3 = Stage 2 + S* lock, which Stage 2's solution
        # satisfies by construction). Fall back to Stage 1's solution
        # when Stage 2 was skipped.
        warm_primals = stage2_primals if stage2_primals is not None else stage1_primals
        n_mipstart_s3 = _apply_mipstart(solver3, warm_primals)
        logger.info(
            "[k-best] Stage 3: warm-starting with %s primal solution "
            "(%d vars set as MIPStart).",
            "Stage 2" if stage2_primals is not None else "Stage 1",
            n_mipstart_s3,
        )
        sol3 = solver3.optimize()
        # Accept the same status alphabet as Stage 4: ``optimal`` /
        # ``suboptimal`` (proven optimum or accepted suboptimal incumbent)
        # plus ``time_limit_feasible`` (TimeLimit hit but Gurobi has an
        # incumbent — per analysis/utils.py:31-50 this is a SUCCESS path,
        # distinct from bare ``time_limit`` which means TimeLimit + no
        # incumbent and is a hard failure).
        #
        # 2026-05-27 — added ``time_limit_feasible`` because the prior
        # ``MIPGapAbs = 1e30`` workaround was masking a real tractability
        # issue: with proper tolerances (default Gurobi MIPGapAbs=1e-10
        # + MIPGap=1e-4), Stage 3 on Recon3D-scale models cannot PROVE
        # global optimality on the continuous parsimonious-flux objective
        # within TimeLimit=600s. Gurobi DOES find good-quality incumbents
        # (closer to the true minimum than the pre-fix "first feasible
        # incumbent" path was producing) — we just can't certify them.
        # Accepting ``time_limit_feasible`` lets the incumbent's objective
        # value flow through as P_floor; the slack window is then anchored
        # at a value that's quality-bounded but not proven-optimal. This
        # is strictly better than the pre-fix behaviour: the new P_floor
        # is closer to the true minimum, the slack window is narrower
        # (= less over-permissive), and the value is reproducible across
        # Gurobi seeds once IntegralityFocus=1 + FeasibilityTol=1e-9 are
        # active (already in BINARY_MILP_CONFIG).
        if sol3.status not in ("optimal", "suboptimal", "time_limit_feasible"):
            msg = (
                f"[k-best] Stage 3 (parsimonious flux) did not reach "
                f"optimality (status={sol3.status!r})."
            )
            raise RuntimeError(msg)
        # P* certification (Patch 2): only a proven-optimal Stage 3 anchors
        # the EXACT parsimonious slack window. A time_limit_feasible (or
        # suboptimal) incumbent gives a slack window relative to the
        # incumbent, not to the true P* — flag it so the final result is
        # not mislabelled as exact. The window is still a valid SUPERSET of
        # the true window (incumbent ≥ true P*), so the returned superset is
        # an over-approximation, never an under-count — but proven_complete
        # must be withheld.
        if sol3.status != "optimal":
            p_floor_certified = False
            logger.warning(
                "[k-best] Stage 3 returned status=%s (not proven-optimal): "
                "P_floor=%.6g is an incumbent, NOT a certified parsimonious "
                "optimum. The Stage-4 slack window is incumbent-relative; the "
                "result will be marked p_floor_certified=False and cannot be "
                "reported as the exact A*.",
                sol3.status, float(sol3.objective_value or 0.0),
            )
        p_floor = float(sol3.objective_value or 0.0)
        p_slack = p_floor * (1.0 + gap)
        stage3_primals = dict(sol3.primals)  # warm-start seed for Stage 4
        logger.info(
            "[k-best] Stage 3: parsimonious flux floor P_floor=%.4g "
            "(status=%s); slack window: Σ|v| ≤ %.4g (= P_floor · (1 + %.0f%%)).",
            p_floor, sol3.status, p_slack, 100 * gap,
        )

    # ---------------------------------------------------------------- #
    # Stages 1-3 complete — assemble the shared, picklable context.     #
    # ---------------------------------------------------------------- #
    # ``context_only`` returns here (used by build_superset_context); the
    # Stage-4 strategies replay this exact context via ``precomputed_context``
    # so all four run over the identical polytope G.
    _ctx = SupersetContext(
        z_star=int(z_star),
        s_max=int(s_max),
        p_floor=float(p_floor),
        p_slack=float(p_slack),
        p_floor_certified=bool(p_floor_certified),
        gap=float(gap),
        stage3_primals=dict(stage3_primals),
        objective_reaction_ids=list(objective_reaction_ids),
        in_subsystem_rxn_ids=set(in_subsystem_rxn_ids),
    )
    if context_only:
        return _ctx

    # Accumulated integer cuts. Each cut is an
    # OptimizationConstraint of the form
    #     Σ_{r ∈ A_{k-1}} NU_r ≥ 1
    # which (combined with the cardinality lock) forces a strictly
    # distinct active set on each subsequent solve.
    integer_cuts: list[OptimizationConstraint] = []
    entries: list[dict] = []
    # Populated only by strategy="scan" (self-certifying classification over G).
    _scan_certified_absent: set[str] = set()
    _scan_undefined: set[str] = set()

    # ---------------------------------------------------------------- #
    # Hybrid enumeration parameters (added 2026-05-27)                  #
    # ---------------------------------------------------------------- #
    # Three-layer Stage 4 strategy:
    #   Layer 1 — Superset-expansion cut per iteration: force at least
    #             one of the still-always-inactive candidates to flip
    #             to active. Guarantees the superset grows by ≥ 1
    #             reaction per iteration until the polytope is exhausted.
    #   Layer 2 — Convergence early-exit: terminate when the last
    #             M_CONVERGE iterations added zero new reactions to the
    #             superset, OR when the always-inactive set empties
    #             (superset is provably complete).
    #   Layer 3 — Per-reaction scan fallback (the pattern of another workflow): if we
    #             hit K_EFFECTIVE without convergence, probe each
    #             remaining always-inactive candidate directly to
    #             determine whether it can ever be active.
    #
    # K_EFFECTIVE is bounded by min(K, 2 × |candidates|, k_hard_cap) so the
    # hybrid phase scales with problem size, never with the user-supplied
    # K (which was ~1e6 in the smoke run for safety).
    n_candidates = len(objective_reaction_ids)
    K_EFFECTIVE = min(K, 2 * n_candidates, k_hard_cap)
    M_CONVERGE = 5
    superset_union: set[str] = set()
    always_inactive: set[str] = set(objective_reaction_ids)
    new_added_history: list[int] = []
    converged_by = ""  # "convergence" | "always_inactive_empty" | "polytope_exhausted" | "cap"

    # Strategy selection (env-var driven, default = expansion).
    #
    # STAGE4_STRATEGY values:
    #   "scan": the full per-reaction MIN scan (persistent_variable_scan)
    #       run over the SAME structural polytope G as the seeders (in-
    #       subsystem + parsimony-slack locks via a witness-free base
    #       problem; native per-probe witness; z* discovered internally).
    #       Self-certifying — classifies every reaction directly, so the
    #       residual certify pass is skipped. Exact but the slowest
    #       (|candidates| probes). Enables an apples-to-apples
    #       scan-vs-maxflip-vs-expansion_kbest comparison over one polytope.
    #   "maxflip" (strong completeness proof, 2026-05-27): the MaxFlip backbone
    #       enumeration from
    #       ``stoika.analysis.parsimony.reaction_activity.maxflip_enumeration``.
    #       Tracks BOTH directions of NU flexibility per reaction
    #       (always-active U0 and always-inactive U1). Per-iter
    #       objective: max Φ = Σ_{r ∈ U0} NU_r + Σ_{r ∈ U1} (1 − NU_r)
    #       (count of new NU observations in this solution). Terminates
    #       when ``Φ ≥ 1`` is provably infeasible — a LOGICAL
    #       completeness proof (no Cutoff / tolerance trickery).
    #       Returns the partition
    #       (positive_backbone, negative_backbone, flexible) and our
    #       Stage-4 superset = ``positive_backbone ∪ flexible`` (= every
    #       reaction observed with NU=0 in at least one solution).
    #       Strictly stronger than ``max_coverage`` (tracks both flip
    #       directions, tuned solver params for incumbent search,
    #       per-iter BestObjStop, defensive status handling).
    #   "max_coverage" (LEGACY, partial implementation): tracks U1 only,
    #       objective = min Σ_{r ∈ U1} NU_r per iter. Not yet wired up
    #       to maxflip's tuned solver params; ``maxflip`` is the proper
    #       implementation of the same idea.
    #   "expansion_kbest" (LEGACY): expansion-cut K-best. Constant
    #       max Σ NU_scan objective + slack + no-good cuts + expansion
    #       cut forcing ≥1 new reaction per iter. Terminates by
    #       ``polytope_exhausted``. Provably greedy: under-counts the
    #       true superset because Gurobi's branching can pick "easy"
    #       expansions, leaving harder-to-reach reactions in the dust.
    #   "convergence_kbest" (LEGACY): K-best without expansion cut.
    #       Terminates by M_CONVERGE=5 consecutive iters adding 0 new
    #       reactions. Larger superset than expansion_kbest in practice
    #       (more thorough sampling), still not provably exhaustive.
    #   "kbest_no_layers" (LEGACY): K-best with neither expansion cut
    #       nor convergence check. Runs to K_EFFECTIVE=200 unless
    #       polytope_exhausts first.
    #
    # Backward compatibility with the prior env vars
    # STAGE4_EXPANSION_CUT / STAGE4_CONVERGENCE: if either
    # is set, the strategy is derived from them (mapping to the
    # legacy K-best variants).
    # The strategy is resolved by the caller (the model-reduction workflow MT lumper reads
    # STAGE4_STRATEGY / _EXPANSION_CUT / _CONVERGENCE) and passed in
    # explicitly, so this generic routine carries no workflow env-var policy.
    # Default SEED strategy = expansion. Under the unified certification
    # post-pass (which residual-scans every not-seen-active reaction over the
    # clean polytope G), the witness strategy is only a fast seeder — its
    # under-counting no longer affects correctness, because the residual scan
    # certifies the remainder. maxflip / max_coverage / convergence_kbest
    # remain selectable as alternative seeders.
    _STRATEGY = strategy
    _VALID_STRATEGIES = (
        "per_reaction_scan",
        "maxflip", "max_coverage",
        "expansion", "convergence_kbest", "exhaustive_enumeration",
    )
    if _STRATEGY not in _VALID_STRATEGIES:
        msg = (
            f"Unknown strategy={_STRATEGY!r}. Valid: {_VALID_STRATEGIES}."
        )
        raise ValueError(msg)
    _USE_EXPANSION_CUT = _STRATEGY == "expansion"
    _USE_CONVERGENCE = _STRATEGY in ("expansion", "convergence_kbest")
    logger.info(
        "[k-best] Stage 4 strategy=%s (K_EFFECTIVE=%d "
        "[=min(K=%d, 2×|candidates|=%d, 200)], M_CONVERGE=%d, "
        "expansion_cut=%s, convergence=%s).",
        _STRATEGY, K_EFFECTIVE, K, 2 * n_candidates, M_CONVERGE,
        _USE_EXPANSION_CUT, _USE_CONVERGENCE,
    )

    # ---------------------------------------------------------------- #
    # Stage 4: enumerate distinct alternatives within slack — Option 1 #
    # ---------------------------------------------------------------- #
    # 2026-05-27 redesign: Option 1 — feasibility-driven enumeration
    # with the parsimonious slack window encoded as a HARD LP
    # constraint and a constant (max Σ NU_scan) MILP objective.
    #
    # Mathematical formulation, at iteration k:
    #
    #   max Σ NU_scan
    #     s.t.
    #       (a) S · v = 0                                  (mass balance)
    #       (b) lb ≤ v ≤ ub                                (flux bounds)
    #       (c) F ≤ UB · FU,  R ≤ UB · BU                  (Big-M coupling)
    #       (d) FU_r + BU_r + NU_r = 1   ∀ r               (use-or-not)
    #       (e) Σ NU_scan ≥ z*                             (cardinality lock)
    #       (f) Σ NU_in_sub ≤ |in_sub| − S_max             (in-subsystem lock)
    #       (g) Σ_r (f_r + b_r) ≤ p_slack                  (parsimony slack)
    #       (h) Σ_{r ∈ A_j} NU_r ≥ 1  for each j < k       (integer cuts)
    #
    # Why this works
    # --------------
    # The objective (a) `max Σ NU_scan` combined with the cardinality
    # lock (e) `Σ NU_scan ≥ z*` is *constant on the feasible region*:
    # every feasible point has Σ NU_scan = z* (the LP optimum can't
    # exceed z* because Stage 1 already proved z* is the maximum; the
    # lock requires ≥ z*; hence equality). The MILP is still a real
    # MILP (binary NU + Big-M coupling), but the objective is
    # constant: the solver's task is just to find ANY feasible
    # incumbent. Gurobi terminates on the first feasible point per
    # iteration, no minimisation pass.
    #
    # The slack window (g) becomes a HARD constraint in the LP layer.
    # This:
    #   1. Gives Gurobi pruning power — branches whose LP relaxation
    #      cannot meet the slack get killed immediately.
    #   2. Makes "no more alternatives in slack" cheap to detect —
    #      LP infeasibility shows up in seconds when the integer-cut
    #      polytope is exhausted, instead of grinding for 600 s.
    #   3. Eliminates the post-hoc slack check entirely.
    #
    # `BestObjStop = z*` terminates on the first incumbent reaching
    # the constant optimum (sanity guard; should fire on every
    # successful iteration). `Cutoff = z* − 0.5` is set explicitly to
    # make Gurobi prune branches where the LP relaxation can't reach
    # Σ NU ≥ z* (under the lock that should never happen, but the
    # explicit Cutoff guards against Big-M LP-relaxation slack).
    #
    # Defending against the previous failure mode (Worker 36, 2026-05-
    # 21 attempted the slack constraint and saw infeasibility at iter
    # 1 even when Stage 3's primal satisfied it):
    #
    #   - We use the integer-stage solver config (the constant
    #     objective is a sum of binaries) rather than the
    #     continuous-stage config; this restores the MIPGapAbs = 0.99
    #     termination criterion (correct for an integer optimum)
    #     instead of demanding 0.01 % relative tolerance on it.
    #   - We log a sanity check showing that Stage 3's primal
    #     satisfies the slack constraint as a pre-flight verification.
    #
    # Track previous iteration's primals for warm-starting the next
    # iteration. First iteration warm-starts from Stage 3's solution
    # (the parsimonious-flux baseline); each subsequent iteration
    # warm-starts from the prior alternative's primals. The added
    # integer cut makes the prior solution INFEASIBLE for the new
    # iteration (deliberately), but Gurobi's MIPStart repair can
    # still extract useful warm-start hints by flipping the cut-
    # violating NU variable.
    #
    # The slack RHS is EXACTLY p_slack = P_floor·(1+gap) — the parsimony
    # window, no buffer. (Historical note: a 1.001 multiplier lived here
    # until 2026-05-29 to "absorb Big-M LP-relaxation noise". The real
    # source of that noise was an unwitnessed use-flag on a flux-incapable
    # direction — a reaction could read "active" at zero flux — now fixed
    # at the source in create_activity_witness_constraints by pinning
    # FU/BU = 0 when a direction's bound ≤ ε. With that hole closed the
    # buffer only ever admitted ghosts, so it was removed.)
    slack_rhs = p_slack

    # ``gap = inf`` means "no parsimony window": the caller is asking about the
    # minimum-cardinality family itself, not about its parsimonious face.  The
    # row is then OMITTED rather than given an enormous right-hand side.
    #
    # This matters, and not only semantically.  The row is dense -- one unit
    # coefficient per split flux variable, 5858 of them on iJN1462 -- and a
    # huge right-hand side wrecks its conditioning.  Measured 2026-09-14 on the
    # iJN1462 carbon case, one and the same probe (glucose pinned active,
    # max Sum NU, target 11):
    #
    #     no row            -> optimal, 11      rhs 1e4  -> optimal, 11
    #     rhs 359.7 (tight) -> optimal, 10      rhs 1e6  -> optimal, 11
    #     rhs 3.56e8        -> INFEASIBLE       rhs 1e12 -> INFEASIBLE
    #
    # A constraint satisfied at 1e6 cannot become infeasible at 1e8, so that is
    # not a restriction of the feasible set; it is a false infeasibility from a
    # badly scaled row.  A caller that neutralises the window by inflating
    # ``gap`` therefore manufactures exactly the exclusions it was trying to
    # avoid.  Omitting the row is both the honest and the stable answer.
    _omit_parsimony_row = not math.isfinite(float(gap))
    if _omit_parsimony_row:
        logger.info(
            "[k-best] Stage 4 parsimony window DISABLED (gap=inf): the "
            "Sum(f+b) <= p_slack row is omitted, so this run addresses the "
            "minimum-cardinality family and not its parsimonious face. "
            "P_floor %.6g was still computed and is recorded.", p_floor,
        )
    logger.info(
        "[k-best] Stage 4 slack RHS = %.6g (= P_floor %.6g × (1+gap=%.2f)); "
        "certified=%s, p_floor_certified=%s.",
        slack_rhs, p_floor, gap, _CERTIFIED, p_floor_certified,
    )

    # Pre-flight sanity check: does Stage 3's primal actually satisfy
    # the slack constraint? It must — Stage 3 minimised the same
    # expression and got p_floor ≤ p_slack = slack_rhs.
    stage3_pars_sum = 0.0
    for fv_name in pars_obj:
        v = stage3_primals.get(fv_name)
        if v is not None:
            stage3_pars_sum += float(v)
    if stage3_pars_sum > slack_rhs:
        logger.warning(
            "[k-best] Stage 4 pre-flight: Stage 3 primal sum of fluxes "
            "%.6g exceeds slack RHS %.6g (p_floor=%.6g, p_slack=%.6g). The "
            "hard slack constraint may be numerically infeasible at iter 1.",
            stage3_pars_sum, slack_rhs, p_floor, p_slack,
        )
    else:
        logger.info(
            "[k-best] Stage 4 pre-flight: Stage 3 primal sum of fluxes "
            "%.6g, slack RHS %.6g. Hard slack constraint is satisfiable "
            "from Stage 3's solution.",
            stage3_pars_sum, slack_rhs,
        )

    prev_iter_primals = stage3_primals
    k_last = -1

    # ============================================================== #
    # Strategy = maxflip: provably exhaustive backbone enumeration
    # via the MaxFlip algorithm (`analysis.reaction_activity
    # .maxflip_enumeration`). Tracks both U0 and U1 sets, terminates
    # on logical infeasibility of Φ ≥ 1.
    # ============================================================== #
    _coverage_bound_closed = False
    if _STRATEGY == "per_reaction_scan":
        # Full per-reaction MIN scan (persistent_variable_scan) over the SAME
        # structural polytope G as the maxflip / expansion_kbest seeders. We
        # hand it a base problem carrying ONLY the structural locks
        # (in-subsystem + parsimony slack) — no global witness, no exact
        # cardinality lock — so the scan discovers z* itself (max Σ NU over
        # the locks = z*) and applies its native PER-PROBE witness (the way
        # persistent_variable_scan actually runs in production). The scan is
        # self-certifying: it returns a complete present/optional/absent/
        # undefined classification over G, so the residual certify pass is
        # skipped below.
        from .persistent_scan import persistent_variable_scan
        scan_base = _build_locked_problem(
            include_witness=False, include_cardinality=False,
        )
        if not _omit_parsimony_row:
            scan_base.constraints.add(
                OptimizationConstraint(
                    name="MT_LUMP_PARSIMONY_SLACK_scan",
                    expression=dict(pars_obj),
                    ub=slack_rhs,
                )
            )
        logger.info(
            "[scan] persistent_variable_scan over G (structural locks: "
            "in-subsystem + parsimony slack ≤ %.6g; native per-probe witness; "
            "z* discovered internally).",
            slack_rhs,
        )
        ap, aa, opt, undef, z_scan = persistent_variable_scan(
            thermo_model=thermo_model,
            objective_reaction_ids=objective_reaction_ids,
            solver_prototype=solver_prototype,
            solver_config=cfg_sum_of_binaries,
            base_problem=scan_base,
            cardinality_optimality_gap=0,
            skip_directionality_scan=True,
            scan_label="certified_superset_scan",
            # Both default to None = the historical call (auto-sized pool via
            # compute_scan_worker_layout(), no per-probe cap). Pin
            # scan_processes=1 when this runs INSIDE a benchmark worker, or
            # the nested pool makes the wall clock incomparable to a
            # sequential strategy's and the core count nondeterministic.
            processes=scan_processes,
            per_probe_time_limit_sec=scan_per_probe_time_limit_sec,
        )
        superset_union = set(ap.keys()) | set(opt.keys())
        _scan_certified_absent = set(aa.keys())
        _scan_undefined = set(undef.keys())
        converged_by = (
            "scan_complete" if not _scan_undefined else "scan_undefined"
        )
        entries.append({
            "rank": 0,
            "active": set(superset_union),
            "n_active": len(superset_union),
            "n_in_subsystem": len(superset_union & in_subsystem_rxn_ids),
            "n_off_subsystem": len(superset_union - in_subsystem_rxn_ids),
            "flux_sum": 0.0,
            "scan_always_present": len(ap),
            "scan_optional": len(opt),
            "scan_always_absent": len(aa),
            "scan_undefined": len(undef),
            "scan_z_star": float(z_scan),
        })
        logger.info(
            "[scan] over G done: always_present=%d, optional=%d, "
            "always_absent=%d, undefined=%d (z*_scan=%.0f vs stage1 z*=%.0f).",
            len(ap), len(opt), len(aa), len(undef), float(z_scan), float(z_star),
        )

    elif _STRATEGY == "maxflip":
        from stoika.analysis.parsimony.reaction_activity.maxflip_enumeration import (
            maxflip_enumerate,
        )
        # Build the master maxflip will use: the structural locks (witness +
        # S_max in-subsystem) + the parsimony slack, but WITHOUT the cardinality
        # lock — maxflip_enumerate adds its OWN MAXFLIP_CARDINALITY (Σ NU = z*).
        #
        # (2026-05-29) Previously this passed the default (cardinality lock
        # INCLUDED) and let maxflip add a SECOND identical Σ NU = z* equality,
        # on the assumption the two "coexist without conflict". They do not: at
        # biological flux scales (Σ|v| ~1e-6) Gurobi's presolve aggregates the
        # duplicate equality with the witness Big-M flux couplings and falsely
        # concludes INFEASIBLE — which maxflip mis-reads as a Φ=0 completeness
        # proof and silently UNDER-counts the superset (a genome-scale task returned
        # only {URAt} though {URAt, URIt, URIt2} are all reachable; bisection
        # showed 2 cardinality rows → infeasible, 1 row → optimal). Passing
        # include_cardinality=False leaves a single cardinality row (maxflip's),
        # and the false infeasible is gone. (Paired with the sparse-Φ fix in
        # maxflip_enumerate; both are needed at this flux scale.)
        maxflip_master = _build_locked_problem(include_cardinality=False)
        if not _omit_parsimony_row:
            maxflip_master.constraints.add(
                OptimizationConstraint(
                    name="MT_LUMP_PARSIMONY_SLACK_maxflip",
                    expression=dict(pars_obj),
                    ub=slack_rhs,
                )
            )
        # Extract witness NU pattern from Stage 3's primal solution
        # (Patch 4). Stage 1 satisfies the cardinality lock ONLY — its
        # primal need not satisfy the S_max in-subsystem lock or the
        # parsimonious-flux slack, so seeding maxflip's seen0/seen1 from
        # it could initialise the partition from a point OUTSIDE G and
        # corrupt the superset. Stage 3 minimised the parsimonious flux
        # UNDER both locks, so its primal is guaranteed to lie in G
        # (cardinality = z*, S_max lock, Σ|v| ≤ slack_rhs). Use strict
        # decode: every NU primal must be present.
        try:
            witness_nu = decode_nu_solution(
                sol3, nu_var_name, require_complete=True,
            )
        except IncompletePrimalsError as exc:
            msg = (
                f"[maxflip] Stage 3 witness has incomplete NU primals "
                f"({exc}); cannot seed maxflip from an undecodable point."
            )
            raise RuntimeError(msg) from exc
        # Validate the Stage-3 witness actually lies in G before seeding.
        _w_card = sum(witness_nu.values())
        _w_flux = sum(
            float(stage3_primals.get(fv, 0.0)) for fv in pars_obj
        )
        if _CERTIFIED:
            if _w_card != int(z_star):
                raise RuntimeError(
                    f"[maxflip] Stage 3 witness Σ NU={_w_card} ≠ z*="
                    f"{int(z_star)} — witness not on the cardinality lock.",
                )
            # Allow a tiny feasibility tolerance on the slack RHS.
            if _w_flux > slack_rhs + 1e-6:
                raise RuntimeError(
                    f"[maxflip] Stage 3 witness Σ|v|={_w_flux:.6g} exceeds "
                    f"slack RHS {slack_rhs:.6g} — witness outside G.",
                )
        logger.info(
            "[maxflip] starting with z*=%d, |scan_pool|=%d, "
            "Stage-3 witness has %d NU=1 / %d NU=0 (Σ|v|=%.4g ≤ %.4g).",
            int(z_star), len(nu_var_name),
            _w_card, len(witness_nu) - _w_card, _w_flux, slack_rhs,
        )
        logger.info(
            "[maxflip] flip-forcing cut formulation: %s",
            "SPARSE (cardinality-identity)" if sparse_phi
            else "DENSE (legacy; can let presolve certify a FALSE infeasibility "
                 "and under-count the support at biological flux scales)",
        )
        result = maxflip_enumerate(
            thermo_model=thermo_model,
            objective_reaction_ids=list(nu_var_name.keys()),
            master_problem=maxflip_master,
            z_star=int(z_star),
            witness_nu=witness_nu,
            solver_prototype=solver_prototype,
            solver_config=cfg_sum_of_binaries,
            # Per-iter TimeLimit bumped to 600s (= BINARY_MILP_CONFIG
            # default). The 300s default was too tight for our problem
            # scale: iter 2 of the 2026-05-27 smoke ran for the full
            # 300s without finding a single Φ ≥ 1 incumbent on the
            # 7,043-variable genome-scale problem, causing the algorithm
            # to bail out via the no-incumbent-abort path. 600s gives
            # Gurobi headroom to find feasible flip patterns on tight
            # polytopes; combined with the incumbent-favoring solver
            # params (MIPFocus=1, Heuristics=0.5) the first feasible
            # is usually < 200s but some iters need more.
            #
            # (2026-08-06) These three were literals here and were NOT read
            # from solver_config, so `maxflip` was permanently walled at 600 s
            # while the sibling strategies ran uncapped — any comparison table
            # would have reported a time-limited prefix as a result. They are
            # now caller-settable; None keeps the literals below.
            time_limit_sec=(
                600.0 if maxflip_time_limit_sec is None
                else float(maxflip_time_limit_sec)
            ),
            # 10 min total (was 3600s; per Denis 2026-05-31)
            global_time_limit_sec=(
                600.0 if maxflip_global_time_limit_sec is None
                else float(maxflip_global_time_limit_sec)
            ),
            # Passed through verbatim: maxflip_enumerate's own convention is
            # that None DISABLES the early stop, so it cannot double as a
            # "use the default" sentinel. Default 1 = the previous literal.
            early_stop_phi=maxflip_early_stop_phi,
            cardinality_constraint_name="MT_LUMP_MAXFLIP_CARDINALITY",
            # Seed iter 1 from the Stage-3 witness (a known-feasible interior
            # point of maxflip's region) so it starts feasible instead of
            # hunting cold for any Φ ≥ 1 point and timing out.
            warm_primals=dict(stage3_primals),
            # Dense-vs-sparse flip-forcing cut formulation (the essential
            # correctness knob). sparse_phi=True (default) uses the
            # cardinality-identity-sparsified Φ≥1 row; sparse_phi=False uses the
            # legacy dense form that lets MILP presolve certify a FALSE
            # infeasibility and silently under-count the support at biological
            # flux scales. Exposed so the failure mode is reproducible/auditable.
            sparse_phi=sparse_phi,
        )
        # Stage-4 superset = reactions ever observed with NU=0 (active)
        #                  = positive_backbone (always-active) ∪ flexible (both observed)
        superset_union = set(result.positive_backbone) | set(result.flexible)
        converged_by = (
            "maxflip_proven_complete" if result.proven_complete
            else f"maxflip_{result.stopping_reason}"
        )
        # Synthesise a single entry for downstream ranking (Stage 5
        # would otherwise sort over multiple alternatives — we don't
        # track individual alternatives here since maxflip's primary
        # output is the partition, not the alternatives themselves).
        n_in_sub = len(superset_union & in_subsystem_rxn_ids)
        n_off_sub = len(superset_union - in_subsystem_rxn_ids)
        entries.append({
            "rank": 0,
            "active": superset_union,
            "n_active": len(superset_union),
            "n_in_subsystem": n_in_sub,
            "n_off_subsystem": n_off_sub,
            "flux_sum": 0.0,  # not tracked by maxflip
            "maxflip_iterations": result.n_iterations,
            "maxflip_solutions": result.n_solutions_collected,
            "maxflip_proven_complete": result.proven_complete,
            "maxflip_stopping_reason": result.stopping_reason,
            "maxflip_positive_backbone_size": len(result.positive_backbone),
            "maxflip_negative_backbone_size": len(result.negative_backbone),
            "maxflip_flexible_size": len(result.flexible),
        })
        always_inactive = set(result.negative_backbone)
        logger.info(
            "[maxflip] enumeration complete in %.1fs (%d iters, %d solutions, "
            "stopping=%s, proven_complete=%s). Partition: "
            "|positive_backbone|=%d, |negative_backbone|=%d, |flexible|=%d. "
            "Stage-4 superset = positive_backbone ∪ flexible = %d reactions.",
            result.wall_time_sec, result.n_iterations,
            result.n_solutions_collected, result.stopping_reason,
            result.proven_complete, len(result.positive_backbone),
            len(result.negative_backbone), len(result.flexible),
            len(superset_union),
        )

    elif _STRATEGY == "max_coverage":
        iter_k = 0
        prev_primals = stage3_primals
        while always_inactive and iter_k < K_EFFECTIVE:
            iter_k += 1
            stage4 = _build_locked_problem()
            # Hard slack constraint (same as K-best variants).
            if not _omit_parsimony_row:
                stage4.constraints.add(
                    OptimizationConstraint(
                        name=f"MT_LUMP_PARSIMONY_SLACK_iter{iter_k}",
                        expression=dict(pars_obj),
                        ub=slack_rhs,
                    )
                )
            # Max-coverage objective: min Σ_{r ∈ always_inactive} NU_r
            # = max (number of always-inactive reactions activated in
            # this alt). The objective changes per iter (always_inactive
            # shrinks); no need for no-good cuts because picking the
            # same alt twice would give 0 coverage in the second iter
            # (its active reactions are no longer in always_inactive),
            # so Gurobi naturally picks a different alt to maximise.
            obj_expr = {
                nu_var_name[r]: 1.0
                for r in always_inactive
                if r in nu_var_name
            }
            if not obj_expr:
                converged_by = "always_inactive_empty"
                logger.info(
                    "[max_coverage] iter %d: always_inactive set is empty "
                    "of mappable reactions; terminating.",
                    iter_k,
                )
                break
            stage4.objective = OptimizationObjective(
                expression=obj_expr,
                direction="min",
                name="max_coverage_minimise_NU_in_always_inactive",
            )
            stage4_cfg = cfg_sum_of_binaries.model_copy(deep=True)
            solver_k = type(solver_prototype)()
            solver_k.build_problem_from_abstract(stage4, config=stage4_cfg)
            _apply_mipstart(solver_k, prev_primals)
            sol_k = solver_k.optimize()

            if sol_k.status not in (
                "optimal", "suboptimal", "time_limit_feasible",
            ):
                # Same split as the k-best loop: only an accepted infeasibility
                # is an exhaustion proof.
                converged_by = (
                    "polytope_exhausted" if sol_k.status == "infeasible"
                    else f"ambiguous_stop:{sol_k.status}"
                )
                logger.info(
                    "[max_coverage] iter %d: status=%s — terminating (%s). "
                    "Only an accepted infeasibility shows the polytope under "
                    "{cardinality + slack} is exhausted.",
                    iter_k, sol_k.status, converged_by,
                )
                break

            # A partial or nonintegral primal vector cannot establish a
            # support. In particular, missing NU values must not look like
            # an all-inactive optimum.
            nu_values = {r: sol_k.primals.get(n) for r, n in nu_var_name.items()}
            if any(v is None or not math.isfinite(v)
                   or min(abs(v), abs(v - 1.0)) > 1e-6
                   for v in nu_values.values()):
                converged_by = "ambiguous_stop:invalid_activity_primals"
                break
            active_set_full = {r for r, v in nu_values.items() if v < 0.5}
            new_active = active_set_full & always_inactive

            if not new_active:
                _coverage_bound_closed = zero_unseen_coverage_proven(
                    status=sol_k.status,
                    best_bound=getattr(sol_k, "best_bound", None),
                    n_unseen=len(obj_expr), sense="min_inactive",
                )
                converged_by = (
                    "max_coverage_zero" if _coverage_bound_closed
                    else "ambiguous_stop:zero_gain_without_bound"
                )
                logger.info(
                    "[max_coverage] iter %d: zero-gain incumbent; "
                    "status=%s, bound=%s, coverage certified=%s.",
                    iter_k, sol_k.status, getattr(sol_k, "best_bound", None),
                    _coverage_bound_closed,
                )
                break
            obj_val = float(sol_k.objective_value or 0.0)
            coverage = len(obj_expr) - obj_val

            # Update superset + always_inactive
            superset_union |= new_active
            always_inactive -= new_active

            # Diagnostics
            n_in = len(active_set_full & in_subsystem_rxn_ids)
            n_off = len(active_set_full - in_subsystem_rxn_ids)
            flux_sum = 0.0
            for fv_name in pars_obj:
                v = sol_k.primals.get(fv_name)
                if v is not None:
                    flux_sum += float(v)
            entries.append({
                "rank": iter_k - 1,
                "active": active_set_full,
                "n_active": len(active_set_full),
                "n_in_subsystem": n_in,
                "n_off_subsystem": n_off,
                "flux_sum": flux_sum,
                "new_in_superset": len(new_active),
                "coverage": int(round(coverage)),
            })
            logger.info(
                "[max_coverage] iter %d: |active|=%d (in-sub=%d, off-sub=%d), "
                "flux=%.4g, status=%s, coverage=%d, new_in_superset=%d, "
                "|superset|=%d, |always_inactive|=%d.",
                iter_k, len(active_set_full), n_in, n_off, flux_sum,
                sol_k.status, int(round(coverage)), len(new_active),
                len(superset_union), len(always_inactive),
            )
            prev_primals = dict(sol_k.primals)
        else:
            # while-else: hit K_EFFECTIVE cap or always_inactive emptied
            if not always_inactive and not converged_by:
                converged_by = "always_inactive_empty"
            elif iter_k >= K_EFFECTIVE and not converged_by:
                converged_by = "cap"
                logger.warning(
                    "[max_coverage] hit K_EFFECTIVE=%d without "
                    "convergence; %d candidates remain in always_inactive.",
                    K_EFFECTIVE, len(always_inactive),
                )
        # Skip the K-best loop — max_coverage handled everything above.
        # Fall through to the entry-ranking + return at the bottom.
        # ----- Stage 4 done for max_coverage; skip K-best ----- #
        # (rest of function: ranking + return)

    else:
        for k in range(K_EFFECTIVE):
            k_last = k
            # Layer-2 early exit: if every candidate has been activated at
            # least once, the superset is provably complete — no further
            # alternative can add anything new.
            if not always_inactive:
                converged_by = "always_inactive_empty"
                logger.info(
                    "[k-best] Stage 4 iter %d: every candidate (%d total) has "
                    "been active in at least one alternative — superset is "
                    "provably complete. Terminating early.",
                    k + 1, n_candidates,
                )
                break

            stage4 = _build_locked_problem()
            for cut in integer_cuts:
                stage4.constraints.add(cut)
            # Hard slack constraint: parsimonious flux total within
            # p_slack = P_floor·(1+gap).
            if not _omit_parsimony_row:
                stage4.constraints.add(
                    OptimizationConstraint(
                        name=f"MT_LUMP_PARSIMONY_SLACK_iter{k}",
                        expression=dict(pars_obj),
                        ub=slack_rhs,
                    )
                )

            # Layer-1 superset-expansion cut: force at least one of the
            # still-always-inactive candidates to activate this iteration,
            # so |superset| strictly grows by ≥ 1 per iteration until the
            # polytope is exhausted. The natural form is the DENSE row
            #     Σ_{r ∈ always_inactive} NU_r ≤ |always_inactive| − 1.
            # We instead add its SPARSE-equivalent. The cardinality lock pins
            # Σ NU_r = z* over the full scan pool and pool = always_inactive ⊎
            # superset_union, so Σ_{always_inactive} NU = z* − Σ_{superset_union} NU,
            # and the dense cut is identical to
            #     Σ_{r ∈ superset_union} NU_r ≥ z* − |always_inactive| + 1.
            # Same feasible region, but spans only the (small, slow-growing)
            # already-seen-active set instead of the ~thousands of
            # always-inactive reactions. (2026-05-29) The dense form is a
            # large-magnitude row that, at biological flux scales (Σ|v| ~1e-6,
            # near-parsimonious alternatives sitting on the slack boundary), is
            # numerically ill-conditioned and makes Gurobi return a FALSE
            # "infeasible" — silently under-counting the superset (a
            # genome-scale task: only {URAt} though {URAt, URIt, URIt2} are reachable). The
            # sparse form recovers the full set. Vacuous (skipped) until at
            # least one reaction has been seen active. Disabled by env var
            # STAGE4_EXPANSION_CUT=0 for ablation studies.
            if _USE_EXPANSION_CUT:
                ai_in_pool = sum(
                    1 for r in always_inactive if r in nu_var_name
                )
                expansion_cut_expr = {
                    nu_var_name[r]: 1.0
                    for r in superset_union
                    if r in nu_var_name
                }
                if expansion_cut_expr:
                    stage4.constraints.add(
                        OptimizationConstraint(
                            name=f"MT_LUMP_SUPERSET_EXPANSION_iter{k}",
                            expression=expansion_cut_expr,
                            lb=float(z_star) - float(ai_in_pool) + 1.0,
                        )
                    )
            # Option 1 objective: max Σ NU_scan. Same expression as
            # Stage 1. Constant on the feasible region (under the
            # cardinality lock); the MILP becomes a feasibility problem
            # with BestObjStop + Cutoff for fast termination.
            stage4.objective = OptimizationObjective(
                expression=dict(stage1_obj),
                direction="max",
            )

            # Use the integer-stage solver config (objective is a sum of
            # binaries; MIPGapAbs = 0.99 is the correct termination
            # criterion for the integer optimum). Add BestObjStop = z*
            # to stop on first incumbent at the constant optimum, and
            # Cutoff = z* − 0.5 to prune any branch whose LP relaxation
            # can't reach Σ NU ≥ z*.
            stage4_cfg = cfg_sum_of_binaries.model_copy(deep=True)
            stage4_cfg.solver_specific_params.setdefault("gurobi", {})
            # Both BestObjStop and Cutoff at z* − 0.5: integer optimum is
            # exactly z*, and any z* > z* − 0.5 triggers BestObjStop /
            # passes Cutoff. The 0.5 numerical buffer guards against the
            # case where IntFeasTol = 1e-9 leaves a primal at Σ NU =
            # z* − 1e-9 and BestObjStop at exactly z* would never fire.
            stage4_cfg.solver_specific_params["gurobi"]["BestObjStop"] = float(z_star) - 0.5
            stage4_cfg.solver_specific_params["gurobi"]["Cutoff"] = float(z_star) - 0.5

            solver_k = type(solver_prototype)()
            solver_k.build_problem_from_abstract(stage4, config=stage4_cfg)
            # Warm-start from prior iteration (or Stage 3 on iter 0).
            # Gurobi auto-repairs if the warm point violates the new cut.
            _apply_mipstart(solver_k, prev_iter_primals)
            sol_k = solver_k.optimize()

            # Accept terminal statuses signalling "found a feasible
            # incumbent at z*":
            #   - "optimal" / "suboptimal": Gurobi proved or accepted
            #     the constant optimum.
            #   - "objective_limit": BestObjStop fired (= first incumbent
            #     hit z*; the normal termination path under this design).
            # Anything else ends the loop — but NOT all of those endings are
            # exhaustion proofs.  Only an accepted "infeasible" shows that no
            # further alternative exists.  This stage sets Cutoff = z* − 0.5
            # (below), so a "cutoff" here says a pruning bound was not beaten,
            # and a time limit says only that the search stopped.  Reporting
            # either as "polytope_exhausted" claims a completeness the run does
            # not have: measured on the iJN1462 carbon case, the terminating
            # solve was a CUTOFF at every seed and the loop stopped after 2, 4
            # or 10 of the 10 true supports depending only on the seed.
            # The precedent for this split is maxflip_enumeration.py:592-603,
            # which already refuses to call a cutoff a completeness proof.
            if sol_k.status not in ("optimal", "suboptimal", "objective_limit"):
                converged_by = (
                    "polytope_exhausted" if sol_k.status == "infeasible"
                    else f"ambiguous_stop:{sol_k.status}"
                )
                logger.info(
                    "[k-best] iteration %d: status=%s — loop ends (%s). "
                    "z*=%d. Only an accepted infeasibility is an exhaustion "
                    "proof; any other ending leaves the family OPEN.",
                    k + 1, sol_k.status, converged_by, z_star,
                )
                break

            # Extract active set from the solution's primals.
            active_k: set[str] = set()
            for rxn_id, nname in nu_var_name.items():
                nu_val = sol_k.primals.get(nname)
                if nu_val is None:
                    continue
                if nu_val < 0.5:
                    active_k.add(rxn_id)
            n_in = len(active_k & in_subsystem_rxn_ids)
            n_off = len(active_k - in_subsystem_rxn_ids)
            # Compute parsimonious flux total post-hoc as a diagnostic
            # (Stage 5's secondary sort key, and useful for the manifest).
            # The slack constraint already guarantees this is within the
            # window; this is just a measurement.
            flux_sum_k = 0.0
            for fv_name in pars_obj:
                v = sol_k.primals.get(fv_name)
                if v is not None:
                    flux_sum_k += float(v)
            entries.append({
                "rank": k,
                "active": active_k,
                "n_active": len(active_k),
                "n_in_subsystem": n_in,
                "n_off_subsystem": n_off,
                "flux_sum": flux_sum_k,
            })

            # Layer-2 superset bookkeeping. Track how many NEW reactions
            # this iteration added to the running superset (= the union of
            # active sets across all prior iterations). The superset-
            # expansion cut (Layer 1) guarantees this is ≥ 1 whenever the
            # solver returns a feasible alternative — if it's 0 here, the
            # cut was vacuously satisfied because |always_inactive| was 0
            # at the start of this iteration (handled by the early exit
            # at the top of the loop), or the active set repeated a prior
            # one (which the integer cut should also have prevented). The
            # 0-case is logged below as an unexpected event.
            new_in_this_alt = active_k - superset_union
            superset_union |= active_k
            always_inactive -= active_k
            new_added_history.append(len(new_in_this_alt))

            logger.info(
                "[k-best] iteration %d / K_EFFECTIVE=%d: |active|=%d "
                "(in-sub=%d, off-sub=%d), flux=%.4g, status=%s, "
                "new_in_superset=%d, |superset|=%d, |always_inactive|=%d.",
                k + 1, K_EFFECTIVE, len(active_k), n_in, n_off, flux_sum_k,
                sol_k.status, len(new_in_this_alt), len(superset_union),
                len(always_inactive),
            )

            # Layer-2 convergence check: if the last M_CONVERGE iterations
            # added zero new reactions to the superset, we're done.
            # Disabled by env var STAGE4_CONVERGENCE=0 for ablation
            # studies. Note: the always_inactive-empty exit at the top of
            # the loop is NOT gated — it's correctness-critical, not a
            # speed optimisation.
            if _USE_CONVERGENCE and (
                len(new_added_history) >= M_CONVERGE
                and all(n == 0 for n in new_added_history[-M_CONVERGE:])
            ):
                converged_by = "convergence"
                logger.info(
                    "[k-best] Stage 4 iter %d: superset converged (last "
                    "M_CONVERGE=%d iterations added 0 new reactions). "
                    "Terminating early.",
                    k + 1, M_CONVERGE,
                )
                break

            # Add the integer cut excluding this exact active set on the
            # next iteration. Cut form (with cardinality lock + active_k
            # the current active set):
            #     Σ_{r ∈ active_k} NU_r ≥ 1
            # i.e. at least one currently-active reaction must become
            # inactive on the next solve. The cardinality lock guarantees
            # the total active count stays at n_active_at_min, so the new
            # solution must swap at least one reaction.
            cut_expr = {nu_var_name[r]: 1.0 for r in active_k if r in nu_var_name}
            if not cut_expr:
                # Empty active set. Under the cardinality lock Σ NU = z*, an
                # empty active set forces z* = |pool| (every pool reaction
                # inactive), so the all-inactive point is the UNIQUE feasible
                # solution: the superset is genuinely empty and the result is
                # COMPLETE. (Adding the degenerate no-good cut 0 ≥ 1 and
                # re-solving would be infeasible — i.e. the polytope is
                # exhausted.) Label it accordingly so the trivial-empty case
                # reads as proven-complete, instead of falling through to the
                # "cap" fallback which wrongly reads as "stopped early /
                # possibly incomplete" (the expansion/exhaustive cosmetic;
                # maxflip already certifies this case via Φ≥1 infeasibility).
                if not converged_by:
                    converged_by = "polytope_exhausted"
                break
            integer_cuts.append(OptimizationConstraint(
                name=f"MT_LUMP_DISTINCT_ACTIVE_{k+1}",
                expression=cut_expr,
                lb=1.0,
            ))
            # Update warm-start seed for next iteration.
            prev_iter_primals = dict(sol_k.primals)

    # seen_active = whatever the witness strategy proved reachable.
    seen_active: set[str] = set(superset_union)

    # ---------------------------------------------------------------- #
    # CERTIFICATION POST-PASS (Patches 5/7/8/9 — unified)              #
    # ---------------------------------------------------------------- #
    # Whatever witness strategy ran above is just a SEED. The exact
    # target A* = {r : ∃ x∈G with NU_r=0} is certified here by scanning
    # the residual (every reaction not yet seen active) over the CLEAN
    # polytope G (exact locks + exact slack, NO no-good cuts, NO Cutoff).
    # The certifier's Phase-A batch check doubles as the completeness
    # certificate: if no feasible point in G activates any residual
    # reaction, the residual is certified absent in ONE solve and the
    # superset is provably complete. This replaces the old per-strategy,
    # Cutoff-pruned, top-M logic — none of which yielded a sound A*.
    certified_absent: set[str] = set()
    undefined: set[str] = set()
    scan_ids = set(nu_var_name.keys())

    if _is_scan:
        # strategy=scan self-certifies over G — persistent_variable_scan
        # already classified every reaction present/optional/absent/undefined.
        # No residual certification pass needed.
        certified_absent = _scan_certified_absent
        undefined = _scan_undefined
        logger.info(
            "[cert] strategy=scan self-certifies over G: superset=%d, "
            "certified_absent=%d, undefined=%d.",
            len(seen_active), len(certified_absent), len(undefined),
        )
    elif _coverage_bound_closed:
        # The max-coverage objective was solved over the unchanged family G.
        # Its global bound rules out every still-unseen member together.
        certified_absent = scan_ids - seen_active
    elif _CERTIFIED:
        remaining = scan_ids - seen_active
        logger.info(
            "[cert] starting certification post-pass: strategy=%s seeded "
            "%d reactions; %d residual reactions to certify over clean G.",
            _STRATEGY, len(seen_active), len(remaining),
        )
        reachable_c, certified_absent, undefined, cert_entries = (
            certify_residual_active(
                remaining=remaining,
                nu_var_name=nu_var_name,
                in_subsystem_rxn_ids=in_subsystem_rxn_ids,
                pars_obj=pars_obj,
                slack_rhs=slack_rhs,
                build_locked_problem=_build_locked_problem,
                apply_mipstart=_apply_mipstart,
                warm_primals=prev_iter_primals,
                solver_prototype=solver_prototype,
                base_iter_offset=len(entries),
                clean_cfg=cfg_sum_of_binaries,
                # Certification solves are feasibility checks (fast when
                # infeasible); cap each at 30 s and the WHOLE residual pass at
                # 120 s. Without the total bound, a walled maxflip's huge
                # residual makes Phase B run for hours (per-reaction over ~7k
                # reactions) — and it cannot make a walled task proven-complete
                # anyway. The superset is unaffected (= the maxflip backbone);
                # only the absent/undefined classification of unreachable
                # reactions is bounded.
                per_reaction_time_limit_sec=min(
                    30.0, getattr(solver_config, "time_limit_sec", 30.0) or 30.0,
                ),
                total_time_limit_sec=120.0,
            )
        )
        seen_active |= reachable_c
        entries.extend(cert_entries)
        logger.info(
            "[cert] certification complete: superset=%d (+%d from scan), "
            "certified_absent=%d, undefined=%d.",
            len(seen_active), len(reachable_c),
            len(certified_absent), len(undefined),
        )
    else:
        # Legacy/non-certified mode: no residual scan. The superset is a
        # heuristic lower bound; everything not seen active is reported
        # as undefined (NOT certified absent).
        undefined = scan_ids - seen_active
        logger.info(
            "[cert] non-certified mode (STAGE4_CERTIFIED=0): "
            "superset=%d is a heuristic lower bound; %d reactions "
            "undefined (not residual-scanned).",
            len(seen_active), len(undefined),
        )

    # Coverage can close by a residual proof, a global coverage bound,
    # or witnesses covering the whole universe. With gap=inf the Stage-3
    # objective does not restrict G, so its optimality is irrelevant here.
    proven_complete = (
        (p_floor_certified or _omit_parsimony_row)
        and len(undefined) == 0
    )

    if not seen_active:
        # VALID empty superset — NOT an error. Stages 1-3 already proved G is
        # feasible (z* found, Stage 3 found a point in G), so reaching Stage 4
        # with NOTHING seen active means no scan-pool reaction can be active
        # over G (e.g. the task is satisfiable by core reactions alone).
        # maxflip reaches the same conclusion via proven_complete + empty
        # backbone; the k-best / scan paths must report the empty superset as
        # a terminal (rather than raising, which used to abort the whole run
        # on this legitimate case).
        #
        # Condition is `not seen_active` (NOT `not entries and not
        # seen_active`): the K-best loop may record degenerate entries whose
        # active set is empty (the cardinality-locked feasibility MILP returns
        # an all-core solution, and the empty-active integer cut cannot
        # advance), which left converged_by="" -> the cap fallback below
        # mislabelled a trivially-empty superset as a cap-hit. Since
        # seen_active is the union of all entries' active sets, `not
        # seen_active` already implies every recorded entry is empty-active,
        # so this is the genuine empty-superset case regardless of `entries`.
        if not converged_by:
            converged_by = "polytope_exhausted"
        logger.info(
            "[k-best] Stage 4: no scan-pool reaction is activatable over G — "
            "empty superset (converged_by=%s). certified_absent=%d, "
            "undefined=%d.",
            converged_by, len(certified_absent), len(undefined),
        )

    n_solutions = len(entries)

    # ---------------------------------------------------------------- #
    # Stage 5: subsystem rank → top-M union (DIAGNOSTIC ONLY; Patch 10) #
    # ---------------------------------------------------------------- #
    # The top-M ranked union is retained purely as a diagnostic for the
    # manifest. It MUST NOT overwrite the certified Stage-4 superset
    # (the old code reset superset_union to the top-M union, discarding
    # the exact target).
    top_m_union: set[str] = set()
    if entries:
        entries.sort(
            key=lambda e: (-e.get("n_in_subsystem", 0), e.get("flux_sum", 0.0), e.get("rank", 0)),
        )
        M_eff = min(M, n_solutions)
        for k_idx, entry in enumerate(entries):
            entry["kept"] = k_idx < M_eff
            if entry["kept"]:
                top_m_union |= entry.get("active", set())

    logger.info(
        "[k-best] Stage-4 done (strategy=%s, certified=%s): "
        "|superset(A*)|=%d, |certified_absent|=%d, |undefined|=%d, "
        "proven_complete=%s. [diagnostic top-M union=%d]",
        _STRATEGY, _CERTIFIED, len(seen_active), len(certified_absent),
        len(undefined), proven_complete, len(top_m_union),
    )

    if not converged_by:
        converged_by = "cap"

    # Fail-open mode (opt-in): fold the unresolved `undefined` residual INTO the
    # superset instead of dropping it. Used by the exchange-connector, whose
    # contract requires the forced target carry flux using ONLY reduced-model
    # reactions — so a budget-walled/non-converged scan must OVER-include, never
    # under-include (mirrors the classifier's min_refine_treat_undefined_as_optional).
    # `proven_complete` is deliberately left untouched: it still honestly reports
    # whether the scan actually certified completeness; we only widen the returned
    # superset. Default False ⇒ the behaviour of other workflows is unchanged.
    final_superset = seen_active
    final_undefined = undefined
    if undefined_as_optional and undefined:
        final_superset = seen_active | undefined
        final_undefined = set()
        logger.info(
            "[k-best] fail-open: folded %d undefined reaction(s) into the "
            "superset (undefined_as_optional=True); proven_complete=%s unchanged.",
            len(undefined), proven_complete,
        )

    return CertifiedSupersetResult(
        z_star=float(z_star),
        p_floor=float(p_floor or 0.0),
        superset=final_superset,
        certified_absent=certified_absent,
        undefined=final_undefined,
        proven_complete=proven_complete,
        p_floor_certified=p_floor_certified,
        n_solutions=n_solutions,
        entries=entries,
        top_m_union=top_m_union,
        converged_by=converged_by,
    )


def build_superset_context(
    thermo_model: "ThermoModel | BaseMetabolicModel",
    objective_reaction_ids: list[str],
    in_subsystem_rxn_ids: set[str],
    *,
    solver_prototype: "SolverInterface",
    solver_config,
    gap: float,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
) -> "SupersetContext":
    """Run the three shared front stages ONCE and return the context.

    Stages: (1) min cardinality → z*, (2) max in-subsystem active count →
    S_max, (3) min Σ|v| parsimonious flux at the z*+S_max locks → P_floor.
    These define the admissible polytope ``G``. Pass the returned
    :class:`SupersetContext` as ``precomputed_context`` to
    :func:`run_superset_strategy` to evaluate several Stage-4 strategies over
    the IDENTICAL G (so #-reactions / time are compared apples-to-apples and
    the slack window can't drift between strategies). The result is picklable
    — checkpoint it to avoid re-solving Stages 1-3.
    """
    return solve_certified_superset(  # type: ignore[return-value]
        thermo_model,
        objective_reaction_ids,
        in_subsystem_rxn_ids,
        solver_prototype=solver_prototype,
        solver_config=solver_config,
        K=0,
        M=0,
        gap=gap,
        certified=True,  # exact z*/S_max → a trustworthy shared context
        activity_witness_epsilon=activity_witness_epsilon,
        context_only=True,
    )


def run_superset_strategy(
    thermo_model: "ThermoModel | BaseMetabolicModel",
    context: "SupersetContext",
    *,
    solver_prototype: "SolverInterface",
    solver_config,
    strategy: str,
    K: int = 10**9,
    M: int = 10**9,
    certified: bool = False,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    k_hard_cap: int = 10**9,
    sparse_phi: bool = True,
    # Mirrors of the solve_certified_superset knobs of the same name; see
    # there for the semantics. All default to the historical behaviour.
    maxflip_time_limit_sec: float | None = None,
    maxflip_global_time_limit_sec: float | None = None,
    maxflip_early_stop_phi: int | None = 1,
    scan_processes: int | None = None,
    scan_per_probe_time_limit_sec: float | None = None,
) -> "CertifiedSupersetResult":
    """Run ONE Stage-4 ``strategy`` over a precomputed Stage-1-3 ``context``.

    Stages 1-3 are NOT re-solved (replayed from ``context``), so every strategy
    evaluated against the same context shares the identical polytope G —
    enabling an apples-to-apples scan / maxflip / expansion_kbest /
    kbest_no_layers comparison over the EXACT parsimony window (slack RHS =
    ``p_slack = P_floor·(1+gap)``, no buffer). ``K``/``k_hard_cap`` default to
    "uncapped" so the enumeration strategies run to natural termination;
    ``certified=False`` returns each strategy's raw output (no residual certify
    pass) except ``strategy="scan"``, which is self-certifying by construction.

    ``sparse_phi`` (default ``True``) selects the maxflip flip-forcing cut
    formulation: the sparse cardinality-identity form (correct) vs. the legacy
    dense form, which can let MILP presolve certify a false infeasibility and
    silently under-count the support at biological flux scales. Exposed so the
    failure mode is reproducible and the formulation choice is auditable.

    ``maxflip_time_limit_sec`` / ``maxflip_global_time_limit_sec`` /
    ``maxflip_early_stop_phi`` govern ``strategy="maxflip"``; ``scan_processes``
    / ``scan_per_probe_time_limit_sec`` govern ``strategy="per_reaction_scan"``.
    The two maxflip time limits were hard-coded at 600 s until 2026-08-06, which
    made maxflip the only strategy in this family carrying a wall — pass
    ``float("inf")`` for both to run it uncapped alongside the others. Set
    ``scan_processes=1`` when this call is itself inside a worker process; the
    default (``None``) auto-sizes a full pool.
    """
    return solve_certified_superset(  # type: ignore[return-value]
        thermo_model,
        context.objective_reaction_ids,
        context.in_subsystem_rxn_ids,
        solver_prototype=solver_prototype,
        solver_config=solver_config,
        K=K,
        M=M,
        gap=context.gap,
        strategy=strategy,
        certified=certified,
        activity_witness_epsilon=activity_witness_epsilon,
        k_hard_cap=k_hard_cap,
        sparse_phi=sparse_phi,
        precomputed_context=context,
        maxflip_time_limit_sec=maxflip_time_limit_sec,
        maxflip_global_time_limit_sec=maxflip_global_time_limit_sec,
        maxflip_early_stop_phi=maxflip_early_stop_phi,
        scan_processes=scan_processes,
        scan_per_probe_time_limit_sec=scan_per_probe_time_limit_sec,
    )
