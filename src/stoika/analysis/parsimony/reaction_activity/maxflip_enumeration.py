# File: src/stoika/analysis/reaction_activity/maxflip_enumeration.py
"""
Backbone identification via the new-flip MaxFlip enumeration.

Algorithm
---------
1. Solve the master parsimony MILP to get ``z*`` and a witness NU pattern.
   (Done by :func:`solve_master_z_star`; this module assumes that's been
   done already and you pass in the result.)

2. Add the cardinality constraint ``Σ NU = z*`` to the master.

3. Maintain two boolean flags per objective reaction::

       seen0[i] = True  if NU_i = 0  was observed in some past solution
       seen1[i] = True  if NU_i = 1  was observed in some past solution

   Initialize from the witness.

4. Define unresolved sets::

       U0 = {i : seen0[i] and not seen1[i]}   # always-active so far
       U1 = {i : seen1[i] and not seen0[i]}   # always-inactive so far

5. New-flip objective::

       Φ(x) = Σ_{i ∈ U0} NU_i  +  Σ_{i ∈ U1} (1 − NU_i)

   Φ counts how many *not-yet-classified* reactions get a new NU
   observation in the new solution. No auxiliary variables are needed —
   prior NU values are constants captured in U0/U1.

6. Loop until proven complete or time-limit::

       Add temporary constraint Φ ≥ 1 (the "useful flip" requirement).
       Solve.

       INFEASIBLE → proven complete; remaining U0 ∪ U1 are true backbone.
       FEASIBLE   → update seen0/seen1, drop temp constraint, repeat.
       TIME_LIMIT → stop, mark incomplete.

   The completeness proof is purely *logical* (infeasibility of Φ ≥ 1),
   not numerical — we never use ``Cutoff`` or other tolerance-based
   shortcuts to claim completeness.

Output
------
:class:`MaxFlipResult` with the partition (positive_backbone,
negative_backbone, flexible) and an explicit ``proven_complete`` flag.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import logging
import time
from typing import TYPE_CHECKING

from stoika.solvers.config import DEFAULT_MILP_CONFIG
from stoika.utils.emission_guard import remove_constraint_or_report

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim import AbstractOptimizationProblem
    from stoika.solvers import SolverConfig, SolverInterface

logger = logging.getLogger(__name__)


@dataclass
class MaxFlipResult:
    """Outcome of the MaxFlip enumeration.

    Attributes
    ----------
    positive_backbone : set[str]
        Reactions proven (or believed) always-active: NU = 0 in every
        observed optimal solution. *Provably* always-active iff
        ``proven_complete = True``.
    negative_backbone : set[str]
        Reactions proven (or believed) always-inactive: NU = 1 in every
        observed optimal solution.
    flexible : set[str]
        Reactions with NU values 0 *and* 1 observed across enumeration —
        these are *certified* flexible regardless of completeness.
    proven_complete : bool
        ``True`` iff the algorithm terminated by proving infeasibility of
        the "Φ ≥ 1" constraint (no further flips possible). When ``False``
        the partition into positive/negative_backbone vs flexible is only
        a *tentative* classification — see ``unresolved``.
    unresolved : set[str]
        Empty when ``proven_complete``; otherwise = positive_backbone ∪
        negative_backbone (i.e., the U0 ∪ U1 set at the moment the
        algorithm gave up). Downstream certification (Strategy 4) probes
        each one to decide whether it's truly backbone or actually
        flexible.
    n_iterations : int
        Number of MaxFlip MILP solves attempted (excludes the master).
    n_solutions_collected : int
        Witness + accepted MaxFlip solutions.
    wall_time_sec : float
    stopping_reason : str
        ``"phi_zero"`` | ``"time_limit"`` | ``"all_resolved"``.
    """

    positive_backbone: set[str] = field(default_factory=set)
    negative_backbone: set[str] = field(default_factory=set)
    flexible: set[str] = field(default_factory=set)
    proven_complete: bool = False
    unresolved: set[str] = field(default_factory=set)
    n_iterations: int = 0
    n_solutions_collected: int = 0
    wall_time_sec: float = 0.0
    stopping_reason: str = ""


def maxflip_enumerate(
    thermo_model: "ThermoModel",
    objective_reaction_ids: list[str],
    master_problem: "AbstractOptimizationProblem",
    z_star: int,
    witness_nu: dict[str, int],
    solver_prototype: "SolverInterface",
    *,
    solver_config: "SolverConfig | None" = None,
    time_limit_sec: float = 2700.0,
    global_time_limit_sec: float = float("inf"),
    add_no_good_cuts: bool = False,
    max_iterations: int | None = None,
    cardinality_constraint_name: str = "MAXFLIP_CARDINALITY",
    early_stop_phi: int | None = 1,
    sparse_phi: bool = True,
    warm_primals: dict[str, float] | None = None,
) -> MaxFlipResult:
    """Run the new-flip MaxFlip enumeration to identify the backbone.

    See module docstring for the algorithm.

    Parameters
    ----------
    thermo_model : ThermoModel
    objective_reaction_ids : list[str]
        Reactions whose NU variables enter the cardinality constraint and
        the new-flip objective. Must match the objective set used in the
        master solve that produced ``z_star`` and ``witness_nu``.
    master_problem : AbstractOptimizationProblem
        The witness-equipped master problem from
        :func:`solve_master_z_star`. Will be **copied** before the
        cardinality constraint is added; the original is not mutated.
    z_star : int
        Optimal Σ NU from the master solve.
    witness_nu : dict[str, int]
        Witness NU pattern from the master solve.
    solver_prototype : SolverInterface
        Reused via ``type(solver_prototype)()``.
    solver_config : SolverConfig, optional
        Defaults to :data:`DEFAULT_MILP_CONFIG`. For the Σ-binary
        enumeration objective pass :data:`BINARY_MILP_CONFIG`
        (adds ``MIPGapAbs=0.99``) for production runs.
    time_limit_sec : float, default 2700.0
        Per-iteration wall-clock cap on each MILP solve (45 min).
        Forwarded to Gurobi as ``TimeLimit`` (re-set every iteration).
        Each ``solver.optimize()`` call returns at most after
        ``time_limit_sec`` seconds. Does NOT bound the total enumeration
        wall time — see ``global_time_limit_sec`` for that.
    global_time_limit_sec : float, default ``float('inf')``
        Cumulative wall-clock cap across all iterations of the
        enumeration loop. Checked at the *top* of each iteration; if
        the elapsed time has exceeded it, the loop exits with
        ``stopping_reason="time_limit"``. Default ``inf`` means: keep
        going until proven complete (Φ ≥ 1 becomes infeasible),
        ``max_iterations`` fires, or BestObjStop fails to find any
        incumbent within the per-iteration cap. Set to a finite value
        (e.g. 7200.0) when you want a hard total wall budget.
    add_no_good_cuts : bool, default False
        Diagnostic-only safety belt. When ``True``, after each accepted
        solution add the no-good cut::

            Σ_{i: x_prev[i]=0} NU_i + Σ_{i: x_prev[i]=1} (1 − NU_i) ≥ 1

        This excludes the prior NU pattern from the feasible set.
        **Not required for correctness:** the new-flip objective + Φ ≥ 1
        constraint already excludes prior solutions logically. Included
        as a flag for stress-testing.
    early_stop_phi : int, optional, default 1
        Per-iteration early stop: terminate the MILP solve as soon as
        an incumbent with Φ ≥ ``early_stop_phi`` is found, instead of
        running the solve to optimum.

        Set ``early_stop_phi = 1`` (default) to terminate on the FIRST
        feasible flip pattern. Each iteration becomes seconds-to-minutes
        instead of solving to optimum (which can take 10s of minutes
        for a single iteration on iML1515-scale MILPs). The trade-off
        is more iterations in the global budget — but in practice
        first-feasible is very fast (heuristics hit Φ ≥ 1 early), so
        the total enumeration is dramatically faster.

        Set higher (e.g. 5 or 10) to demand stronger per-iteration
        progress at the cost of slower individual solves. Set ``None``
        to disable early stop entirely (legacy behavior — solve to
        optimum every iteration). The completeness proof (infeasibility
        of Φ ≥ 1) is unaffected.

        Implementation: for the optimizer's view of the objective
        (``Σ_{i∈U₀} NUᵢ − Σ_{i∈U₁} NUᵢ``), Φ ≥ K corresponds to
        ``BestObjStop = K − |U₁|`` per iteration. The threshold is
        re-set every iteration because |U₁| changes.
    max_iterations : int, optional
        Hard cap on the number of MILP solves (excludes the master).
        ``None`` means no cap; the time limit governs.
    cardinality_constraint_name : str
        Name of the cardinality row added to the master copy. Exposed for
        callers who need to remove or re-add it themselves.

    Returns
    -------
    MaxFlipResult
    """
    from stoika.optim import OptimizationConstraint, OptimizationObjective

    start = time.time()
    cfg = solver_config or DEFAULT_MILP_CONFIG

    # ------------------------------------------------------------------
    # 1) Setup: copy master, add cardinality constraint Σ NU = z*.
    # ------------------------------------------------------------------
    work_problem = master_problem.copy()
    nu_var_name: dict[str, str] = {}
    cardinality_expr: dict[str, float] = {}
    for rxn_id in objective_reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
        except KeyError:
            logger.warning("[maxflip] Reaction '%s' not found; skipping.", rxn_id)
            continue
        nu_var_name[rxn_id] = rxn.not_use_variable_name
        cardinality_expr[rxn.not_use_variable_name] = 1.0

    # OptimComponentContainer is dict-like (keyed by name), not list-like —
    # `.add(item)` is the single-item insert API, `.extend(list)` is the
    # bulk insert. There is no `.append` (would silently misroute through
    # __getattr__ and raise the dict-style AttributeError).
    work_problem.constraints.add(
        OptimizationConstraint(
            name=cardinality_constraint_name,
            expression=cardinality_expr,
            lb=float(z_star),
            ub=float(z_star),
        )
    )
    logger.info(
        "[maxflip] Cardinality constraint added: Σ NU = %d over %d reactions.",
        z_star,
        len(cardinality_expr),
    )

    # ------------------------------------------------------------------
    # 2) Initialize seen0 / seen1 from the witness.
    # ------------------------------------------------------------------
    seen0: dict[str, bool] = {rid: False for rid in nu_var_name}
    seen1: dict[str, bool] = {rid: False for rid in nu_var_name}
    accepted_solutions: list[dict[str, int]] = []

    if not all(rid in witness_nu for rid in nu_var_name):
        missing = [rid for rid in nu_var_name if rid not in witness_nu]
        msg = (
            f"[maxflip] witness_nu missing entries for "
            f"{len(missing)} reactions (sample: {missing[:5]})."
        )
        raise ValueError(msg)

    initial_nu = {rid: int(witness_nu[rid]) for rid in nu_var_name}
    accepted_solutions.append(initial_nu)
    for rid, val in initial_nu.items():
        if val == 0:
            seen0[rid] = True
        else:
            seen1[rid] = True

    # ------------------------------------------------------------------
    # 3) Build a persistent solver. Each iteration adds:
    #    - the new-flip objective (computed from current U0/U1)
    #    - the temporary Φ ≥ 1 constraint
    #    - optionally a no-good cut (diagnostic only)
    # The Φ ≥ 1 constraint is removed before the next iteration so the
    # objective change isn't shadowed by stale rows.
    # ------------------------------------------------------------------
    solver = type(solver_prototype)()
    solver.build_problem_from_abstract(work_problem, config=cfg)

    # Warm-start the FIRST iteration from the Stage-3 witness primal. Without
    # this, maxflip starts COLD and must find any feasible Φ ≥ 1 point from
    # scratch in a razor-thin polytope (Σ NU = z* + parsimony slack + Big-M),
    # which on hard tasks burns the full per-iter TimeLimit with no incumbent.
    # The witness is a known-feasible interior point of this region, so as a
    # MIPStart it gives Gurobi a feasible base to repair toward a Φ ≥ 1 flip.
    # The solver is reused across iterations, so seeding it once here covers
    # the critical iter 1. Mirrors the Stage-2/3 MIPStart in strategy_runners.
    if warm_primals is not None:
        try:
            gm = solver._solver_problem  # noqa: SLF001 — Gurobi internal
            gm.NumStart = 1
            n_set = 0
            for var in gm.getVars():
                if var.VarName not in warm_primals:
                    continue
                v = warm_primals[var.VarName]
                if var.VType in ("B", "I"):
                    var.Start = 1.0 if float(v) > 0.5 else 0.0
                else:
                    var.Start = float(v)
                n_set += 1
            logger.info(
                "[maxflip] Warm-starting with Stage-3 primal "
                "(%d vars set as MIPStart).",
                n_set,
            )
        except Exception as exc:  # pragma: no cover - best-effort
            logger.warning(
                "[maxflip] Could not apply Stage-3 MIPStart (%s); "
                "continuing with cold start.",
                exc,
            )

    # Forward the global time limit to the solver too. Per-solve TimeLimit
    # in cfg is treated as an upper bound per call; the global budget caps
    # the loop.
    try:
        solver.set_parameter("LogToConsole", 0)
    except Exception:
        pass

    # CRITICAL: cap the per-iteration Gurobi TimeLimit at `time_limit_sec`.
    # Without this, the SolverConfig default (e.g. 7200s in
    # DEFAULT_MILP_CONFIG) lets a single iteration's solve.optimize() run
    # for 2 hours before the loop's between-iteration budget check fires.
    # `time_limit_sec` is interpreted as the per-iteration cap (each
    # solve.optimize() call); the loop's elapsed-time check still acts
    # as a global stop after the first overrun.
    try:
        solver.set_parameter("TimeLimit", float(time_limit_sec))
        if global_time_limit_sec == float("inf"):
            logger.info(
                "[maxflip] Per-iteration TimeLimit=%.1fs; "
                "global_time_limit_sec=inf (no global cap — loop runs to "
                "proven_complete or max_iterations).",
                float(time_limit_sec),
            )
        else:
            logger.info(
                "[maxflip] Per-iteration TimeLimit=%.1fs; "
                "global_time_limit_sec=%.1fs.",
                float(time_limit_sec),
                float(global_time_limit_sec),
            )
    except Exception as exc:  # pragma: no cover - best-effort
        logger.debug(
            "[maxflip] Could not set initial TimeLimit (%s); falling "
            "back to SolverConfig default.",
            exc,
        )

    # Bias the solver toward fast incumbent-finding when early-stop is
    # active. Gurobi defaults (MIPFocus=0 balanced, Heuristics=0.05 low)
    # are tuned for "solve to optimum"; with BestObjStop = K − |U₁| we
    # actually want "find ANY feasible incumbent that hits the threshold
    # FAST". MIPFocus=1 prioritizes incumbent search; Heuristics=0.5
    # gives RINS / feasibility-pump / sub-MIP search 50% of node time —
    # exactly the heuristics that find feasible points quickly in
    # tightly-constrained regions like Σ NU = z* combined with Φ ≥ K.
    #
    # Symmetry=2 / Presolve=2 / Cuts=2 tighten the LP relaxation, which
    # also helps incumbent search by pruning hopeless subtrees fast.
    #
    # When early_stop_phi is None (legacy: solve to optimum), keep
    # Gurobi's defaults so the balanced/optimum tuning is preserved.
    if early_stop_phi is not None:
        try:
            solver.set_parameter("MIPFocus", 1)
            solver.set_parameter("Heuristics", 0.5)
            solver.set_parameter("Symmetry", 2)
            solver.set_parameter("Presolve", 2)
            solver.set_parameter("Cuts", 2)
            logger.info(
                "[maxflip] Incumbent-favoring solver params set "
                "(MIPFocus=1, Heuristics=0.5, Symmetry=2, Presolve=2, "
                "Cuts=2) for early_stop_phi=%d.",
                early_stop_phi,
            )
        except Exception as exc:  # pragma: no cover - best-effort
            logger.debug(
                "[maxflip] Could not set incumbent-favoring params (%s); "
                "Gurobi defaults will be used.",
                exc,
            )

    iteration = 0
    n_no_good_cuts = 0
    stopping_reason = "all_resolved"

    while True:
        # Global wall-clock budget check (cumulative across iterations).
        # Default is +inf, so by default this never fires — the loop
        # runs until proven_complete, max_iterations, or per-iteration
        # TimeLimit with no incumbent (handled below after solve).
        elapsed = time.time() - start
        if elapsed >= global_time_limit_sec:
            stopping_reason = "time_limit"
            logger.info(
                "[maxflip] Global time limit %.1fs reached after %d iterations "
                "(elapsed=%.1fs).",
                global_time_limit_sec,
                iteration,
                elapsed,
            )
            break
        if max_iterations is not None and iteration >= max_iterations:
            stopping_reason = "max_iterations"
            logger.info(
                "[maxflip] max_iterations=%d reached.", max_iterations
            )
            break

        # 4) Define U0, U1.
        u0 = {rid for rid in nu_var_name if seen0[rid] and not seen1[rid]}
        u1 = {rid for rid in nu_var_name if seen1[rid] and not seen0[rid]}

        if not u0 and not u1:
            # Every reaction has been observed with both 0 and 1 → all flexible.
            stopping_reason = "all_resolved"
            logger.info(
                "[maxflip] All %d objective reactions resolved as flexible.",
                len(nu_var_name),
            )
            break

        # 5) Build the new-flip objective:
        #    Φ = Σ_{i ∈ U0} NU_i + Σ_{i ∈ U1} (1 − NU_i),
        # handed to the optimizer as ``flip_obj_expr`` (= Σ_{U0}NU − Σ_{U1}NU)
        # plus a dropped constant ``const_term`` (= |U1|), so Φ = obj + |U1|.
        # The objective is KEPT DENSE: it is not a feasibility constraint, so
        # its density is numerically harmless, it gives Gurobi a useful search
        # gradient, and the BestObjStop relation below (target = early_stop_phi
        # − const_term) works unchanged. Only the Φ ≥ 1 CONSTRAINT is sparsified
        # (step 6) — that is the row that was breaking the solve.
        flip_obj_expr: dict[str, float] = {}
        for rid in u0:
            flip_obj_expr[nu_var_name[rid]] = 1.0
        for rid in u1:
            flip_obj_expr[nu_var_name[rid]] = -1.0
        const_term = float(len(u1))

        solver.set_objective_from_dict(flip_obj_expr, direction="max")

        # 6) Add the temporary Φ ≥ 1 constraint. Two mathematically identical
        #    encodings (same feasible region):
        #
        #   DENSE (sparse_phi=False, legacy): the constraint row IS the
        #       objective, Σ_{U0}NU − Σ_{U1}NU ≥ 1 − |U1|. The Σ_{U1} term spans
        #       EVERY always-inactive reaction → on a genome-scale pool that is
        #       ~thousands of terms with RHS ≈ −|U1|. At biological flux scales
        #       (Σ|v| ~1e-6, near-parsimonious alternatives sitting on the
        #       parsimony-slack boundary) this dense large-magnitude CONSTRAINT
        #       row is numerically ill-conditioned and Gurobi can return a FALSE
        #       "infeasible" — which maxflip mis-reads as a Φ=0 completeness
        #       proof and UNDER-counts the superset (a genome-scale task reported only
        #       {URAt} though {URAt, URIt, URIt2} are all reachable).
        #
        #   SPARSE (default, 2026-05-29): the master pins Σ_{all}NU = z* (an
        #       equality, added above) and U0 ⊎ U1 ⊎ flex = all reactions, so
        #       Σ_{U1}NU = z* − Σ_{U0}NU − Σ_{flex}NU. Substituting into Φ ≥ 1
        #       gives the IDENTICAL constraint with no dense row:
        #           2 Σ_{U0}NU + Σ_{flex}NU ≥ 1 − |U1| + z*.
        #       It spans only U0 ∪ flex (tiny, slow-growing) → numerically
        #       robust (no false infeasible). The objective stays dense (above);
        #       sparsifying the objective too would collapse it to a constant
        #       and re-break the residual feasibility search.
        phi_constraint_name = f"MAXFLIP_PHI_GE_1__iter_{iteration}"
        if sparse_phi:
            flex = [rid for rid in nu_var_name if seen0[rid] and seen1[rid]]
            phi_expr = {nu_var_name[rid]: 2.0 for rid in u0}
            for rid in flex:
                phi_expr[nu_var_name[rid]] = 1.0
            phi_lb = 1.0 - float(len(u1)) + float(z_star)
            if not phi_expr:  # defensive: U0 ∪ flex is non-empty whenever any
                phi_expr = dict(flip_obj_expr)  # reaction was ever seen active
                phi_lb = 1.0 - const_term       # (the seed has ≥1 active) — but
                #                                 fall back to dense if not.
        else:
            phi_expr = dict(flip_obj_expr)
            phi_lb = 1.0 - const_term
        try:
            solver.add_constraint(
                name=phi_constraint_name,
                expression_map=phi_expr,
                lb=phi_lb,
                ub=float("inf"),
                update_problem=True,
            )
        except Exception as exc:
            msg = f"[maxflip] Failed to add Φ ≥ 1 constraint: {exc}"
            logger.error(msg)
            raise RuntimeError(msg) from exc

        # 6b) Per-iteration early-stop on the new-flip objective.
        # The optimizer maximizes  Σ_{i∈U₀} NUᵢ − Σ_{i∈U₁} NUᵢ
        # The natural Φ adds back the |U₁| constant: Φ = obj + |U₁|.
        # So Φ ≥ early_stop_phi  ⇔  obj ≥ early_stop_phi − |U₁|.
        # Re-set every iteration because |U₁| changes.
        bestobjstop_set: float | None = None
        if early_stop_phi is not None:
            target = float(early_stop_phi) - float(const_term)
            try:
                solver.set_parameter("BestObjStop", target)
                bestobjstop_set = target
            except Exception as exc:  # pragma: no cover - best-effort
                logger.debug(
                    "[maxflip] iter %d: could not set BestObjStop=%g (%s); "
                    "solve will run to optimum.",
                    iteration + 1,
                    target,
                    exc,
                )

        # 6c) Per-iteration TimeLimit: flat cap at `time_limit_sec`
        # seconds per solve. This is what guarantees a single
        # solve.optimize() cannot exceed `time_limit_sec` — the
        # SolverConfig default would otherwise be 7200s (2 hours).
        timelimit_set: float | None = None
        try:
            solver.set_parameter("TimeLimit", float(time_limit_sec))
            timelimit_set = float(time_limit_sec)
        except Exception as exc:  # pragma: no cover - best-effort
            logger.debug(
                "[maxflip] iter %d: could not set TimeLimit=%.1fs (%s); "
                "previous value remains.",
                iteration + 1,
                float(time_limit_sec),
                exc,
            )

        # Confirmation log so the user can verify the per-iteration
        # solver config is actually what was intended (BestObjStop and
        # TimeLimit are the two knobs that drive early-stop behavior;
        # if either is missing the iteration will run to optimum).
        logger.info(
            "[maxflip] iter %d: starting solve with |U0|=%d, |U1|=%d, "
            "BestObjStop=%s (Φ ≥ %s), TimeLimit=%s s.",
            iteration + 1,
            len(u0),
            len(u1),
            f"{bestobjstop_set:g}" if bestobjstop_set is not None else "unset",
            str(early_stop_phi) if early_stop_phi is not None else "off",
            f"{timelimit_set:.1f}" if timelimit_set is not None else "unset",
        )

        # 7) Solve.
        try:
            sol = solver.optimize()
        except Exception as exc:
            logger.error("[maxflip] iter %d solver.optimize() raised: %s", iteration, exc)
            remove_constraint_or_report(solver, phi_constraint_name)
            raise

        status = (sol.status or "").lower()
        iteration += 1

        # 8) Interpret status.
        #
        # 2026-05-28 (Patch 6): ONLY a genuine "infeasible" certifies
        # completeness (Φ ≥ 1 logically has no solution ⇒ no undecided
        # reaction can flip ⇒ U0 ∪ U1 is true backbone). "cutoff" and
        # "infeasible_or_unbounded" are NOT sound completeness proofs:
        #   - cutoff is a bound-pruning artefact (tolerance-sensitive),
        #     not a logical infeasibility certificate.
        #   - infeasible_or_unbounded is ambiguous (needs DualReductions=0
        #     to disambiguate). Treat both as "ambiguous" / incomplete so
        #     the caller residual-scans the tentative backbone rather than
        #     trusting it.
        if status == "infeasible":
            stopping_reason = "phi_zero"
            logger.info(
                "[maxflip] iter %d: infeasible — Φ ≥ 1 has no solution; "
                "remaining U0 ∪ U1 = %d reactions are TRUE backbone "
                "(logical completeness proof).",
                iteration,
                len(u0) + len(u1),
            )
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        if status in ("infeasible_or_unbounded", "cutoff"):
            stopping_reason = "ambiguous"
            logger.warning(
                "[maxflip] iter %d: status=%r is NOT a sound completeness "
                "proof (cutoff/ambiguous bound pruning, not logical Φ ≥ 1 "
                "infeasibility). Marking enumeration INCOMPLETE — the "
                "tentative backbone must be residual-scanned by the caller.",
                iteration, status,
            )
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        if status == "interrupted":
            logger.info(
                "[maxflip] iter %d: solver returned 'interrupted' "
                "(Ctrl-C or external stop) — terminating cleanly.",
                iteration,
            )
            stopping_reason = "interrupted"
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        if status not in (
            "optimal",
            "suboptimal",
            "objective_limit",
            # See analysis/utils.py:31-37 for the post-2026-05-13 relabel —
            # "time_limit_feasible" = TimeLimit hit with incumbent (acceptable);
            # bare "time_limit" = TimeLimit with no incumbent (handled below).
            "time_limit_feasible",
            "time_limit",
        ):
            logger.warning(
                "[maxflip] iter %d returned unexpected status %r — stopping (incomplete).",
                iteration,
                status,
            )
            stopping_reason = "solver_error"
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        # 9) Extract the new NU pattern.
        #
        # 2026-05-27 bug-fix: previously, when ``sol.primals`` was missing
        # the value for a NU variable, the code defaulted to ``new_nu = 0``
        # ("treating as 0 for seen-flag update"). On a TimeLimit-without-
        # incumbent return, ``sol.primals`` is empty for ALL variables —
        # which made the "treating as 0" default fire on every reaction.
        # Combined with the Φ recompute below, this counted every U1
        # reaction as "Φ = 1" (since new_nu defaulted to 0 = active for
        # all of them) and the algorithm proceeded to mark every U1
        # reaction as "flexible." A single bad iter could thus invalidate
        # the entire run. Fix: detect "incomplete primals" (≥ 50 % of NU
        # variables missing) and treat as a no-incumbent abort. The 50 %
        # threshold guards against the genuine edge case (one or two
        # primals legitimately missing on a healthy solve) without
        # admitting the catastrophic case (empty / near-empty primals).
        primals_present = sum(
            1 for vname in nu_var_name.values()
            if sol.primals.get(vname) is not None
        )
        primals_missing = len(nu_var_name) - primals_present
        if primals_missing >= max(1, len(nu_var_name) // 2):
            logger.warning(
                "[maxflip] iter %d: solver returned with %d/%d NU primals "
                "missing (status=%s) — interpreting as no-incumbent abort. "
                "Common cause: per-iter TimeLimit hit before Gurobi found "
                "any feasible Φ ≥ 1 pattern. Stopping enumeration incomplete; "
                "the partition built so far is preserved but is not "
                "proven-complete.",
                iteration, primals_missing, len(nu_var_name), status,
            )
            stopping_reason = "time_limit_no_incumbent"
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        # 2026-05-28 (Patch 6): ANY missing primal invalidates the
        # incumbent. The earlier ">=50% missing → abort" guard caught
        # the catastrophic case, but even a single missing NU value means
        # the decoded pattern is not trustworthy: defaulting it to 0
        # (active) could falsely flip a U1 reaction into the flexible set
        # and corrupt the certified partition. Refuse to update
        # seen0/seen1 from an incomplete solution.
        new_nu: dict[str, int] = {}
        any_missing = False
        for rid, vname in nu_var_name.items():
            v = sol.primals.get(vname)
            if v is None:
                any_missing = True
                break
            new_nu[rid] = 1 if float(v) > 0.5 else 0
        if any_missing:
            logger.warning(
                "[maxflip] iter %d: incumbent has at least one missing NU "
                "primal — refusing to update seen-flags from an incomplete "
                "solution. Stopping enumeration INCOMPLETE.",
                iteration,
            )
            stopping_reason = "incomplete_primals"
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        # Compute realized Φ from the integer pattern (robust to objective_value rounding).
        realized_phi = sum(1 for rid in u0 if new_nu[rid] == 1)
        realized_phi += sum(1 for rid in u1 if new_nu[rid] == 0)

        if status == "time_limit" and realized_phi < 1:
            # Per-solve time limit hit before any flip discovered. Stop incomplete.
            logger.info(
                "[maxflip] iter %d: per-solve time limit with no flip incumbent; "
                "stopping incomplete.",
                iteration,
            )
            stopping_reason = "time_limit"
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        if realized_phi < 1:
            # 2026-05-28 (Patch 6): Φ = 0 despite the explicit Φ ≥ 1
            # constraint is NOT a completeness proof — it signals a
            # numerical issue, stale constraint, or solver-interface bug.
            # Treating it as phi_zero would falsely certify completeness.
            # Mark the run INVALID/INCOMPLETE instead.
            logger.warning(
                "[maxflip] iter %d: solver returned Φ = 0 despite the "
                "Φ ≥ 1 constraint — invalid incumbent (numerical / stale "
                "constraint / interface issue). Stopping INCOMPLETE; this "
                "is NOT a completeness proof.",
                iteration,
            )
            stopping_reason = "invalid_incumbent"
            remove_constraint_or_report(solver, phi_constraint_name)
            break

        # 10) Update seen0 / seen1 from the new pattern.
        accepted_solutions.append(new_nu)
        for rid, val in new_nu.items():
            if val == 0:
                seen0[rid] = True
            else:
                seen1[rid] = True

        logger.info(
            "[maxflip] iter %d: accepted (Φ = %d). U0=%d → %d, U1=%d → %d, "
            "elapsed=%.1fs.",
            iteration,
            realized_phi,
            len(u0),
            sum(1 for rid in nu_var_name if seen0[rid] and not seen1[rid]),
            len(u1),
            sum(1 for rid in nu_var_name if seen1[rid] and not seen0[rid]),
            time.time() - start,
        )

        # 11) Remove the per-iteration Φ ≥ 1 constraint before the next loop.
        try:
            solver.remove_constraint(phi_constraint_name)
        except Exception as exc:
            logger.warning(
                "[maxflip] iter %d: failed to remove %s (%s); "
                "next iteration may inherit a stale row.",
                iteration,
                phi_constraint_name,
                exc,
            )

        # 12) Optionally add a no-good cut on the new pattern (diagnostic).
        if add_no_good_cuts:
            cut_expr: dict[str, float] = {}
            for rid, val in new_nu.items():
                vname = nu_var_name[rid]
                if val == 0:
                    cut_expr[vname] = cut_expr.get(vname, 0.0) + 1.0
                else:
                    cut_expr[vname] = cut_expr.get(vname, 0.0) - 1.0
            ones = sum(1 for v in new_nu.values() if v == 1)
            cut_lb = 1.0 - float(ones)
            try:
                solver.add_constraint(
                    name=f"MAXFLIP_NOGOOD_{iteration}",
                    expression_map=cut_expr,
                    lb=cut_lb,
                    ub=float("inf"),
                    update_problem=True,
                )
                n_no_good_cuts += 1
            except Exception as exc:
                logger.warning(
                    "[maxflip] iter %d: failed to add no-good cut: %s. Continuing.",
                    iteration,
                    exc,
                )

    # ------------------------------------------------------------------
    # 13) Classify reactions from the final seen0 / seen1 state.
    # ------------------------------------------------------------------
    flexible: set[str] = set()
    pos_backbone: set[str] = set()
    neg_backbone: set[str] = set()
    for rid in nu_var_name:
        s0, s1 = seen0[rid], seen1[rid]
        if s0 and s1:
            flexible.add(rid)
        elif s0 and not s1:
            pos_backbone.add(rid)
        elif s1 and not s0:
            neg_backbone.add(rid)
        else:
            # Should not happen — every reaction was filled by the witness.
            logger.warning(
                "[maxflip] Reaction %s has neither seen0 nor seen1; "
                "treating as flexible (defensive).",
                rid,
            )
            flexible.add(rid)

    proven_complete = stopping_reason in ("phi_zero", "all_resolved")
    unresolved: set[str] = set()
    if not proven_complete:
        unresolved = pos_backbone | neg_backbone

    wall = time.time() - start
    logger.info(
        "[maxflip] Done in %.1fs (%d iterations, %d solutions, "
        "%d no-good cuts). Stopping reason: %s. "
        "positive_backbone=%d, negative_backbone=%d, flexible=%d, "
        "proven_complete=%s.",
        wall,
        iteration,
        len(accepted_solutions),
        n_no_good_cuts,
        stopping_reason,
        len(pos_backbone),
        len(neg_backbone),
        len(flexible),
        proven_complete,
    )

    return MaxFlipResult(
        positive_backbone=pos_backbone,
        negative_backbone=neg_backbone,
        flexible=flexible,
        proven_complete=proven_complete,
        unresolved=unresolved,
        n_iterations=iteration,
        n_solutions_collected=len(accepted_solutions),
        wall_time_sec=wall,
        stopping_reason=stopping_reason,
    )
