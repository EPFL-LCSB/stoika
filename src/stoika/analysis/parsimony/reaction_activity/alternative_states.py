# File: src/stoika/analysis/reaction_activity/alternative_states.py
"""
Alternative Activity State Enumeration
=======================================

Iterative parsimony enumeration for alternative minimal activity
configurations in metabolic networks.

This module provides methods to:
1. Find single optimal activity configurations.
2. Enumerate alternative configurations within p reactions of minimal size
   via ``max Σ NU`` with no-good cuts on each accepted solution.
3. Validate solutions and handle numerical issues.

Key Functions
-------------
find_alternative_activity_states
    Main function for enumerating alternatives with cardinality constraints.
find_single_activity_config
    Find a single configuration maximizing specified activity variables.

For backbone-directed enumeration (different objective: maximize
newly-discovered NU flips rather than generic diversity), see
:mod:`stoika.analysis.parsimony.reaction_activity.maxflip_enumeration`.
"""

from __future__ import annotations

import logging
from pathlib import Path
import sys
from typing import TYPE_CHECKING, Any, Literal

from stoika.solvers.config import (
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)
from stoika.utils.numerics import ACTIVITY_WITNESS_EPSILON, EPSILON

from .validation import (
    DEFAULT_BINARY_VAR_TOLERANCE,
    DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
    DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
    validate_solution_feasibility,
)

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim import (
        AbstractOptimizationProblem,
        IndicatorConstraint,
        OptimizationConstraint,
    )
    from stoika.solvers import Solution, SolverInterface

logger = logging.getLogger(__name__)

# Only add handler if none exists to avoid duplicates
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    formatter = logging.Formatter("[%(asctime)s] %(name)s - %(levelname)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False


# ============================================================================
# Activity-Witness Big-M Constraints (structural-zero enforcement)
# ============================================================================

#: Default structural zero for activity-witness Big-M constraints.
#:
#: Encodes the minimum flux a reaction must carry for its use-binary to
#: count as "active." Combined with the existing upper Big-M coupling
#: ``v_f ≤ M_j · FU`` from :mod:`stoika.optim.problem_builder`, this
#: produces a fixed-charge-style block per reaction:
#:
#:     ε · FU  ≤  v_f  ≤  forward_ub · FU
#:     ε · BU  ≤  v_r  ≤  reverse_ub · BU
#:
#: Re-exported from :data:`stoika.utils.numerics.ACTIVITY_WITNESS_EPSILON`,
#: which is the single definition and carries the full measurement record.
#:
#: 1e-8. Raised to 1e-5 on 2026-08-08 and REVERTED on 2026-08-09. The raise was
#: measured on e_coli_core, where the attainable-flux band is empty by four
#: decades; on the genome-scale models it is not:
#:
#: 1. iJO1366 has 28 of 5166 reaction-directions whose attainable |v| at a
#:    0.8·μ_max lock lies in ``(1e-9, 1e-5]``, smallest 2.086954e-6, every
#:    solve proven optimal. They are the biotin, lipoate, molybdopterin, Fe-S
#:    cluster, ACP-methylation and methanol reactions, and they carry those
#:    fluxes BECAUSE THAT IS THEIR BIOMASS DEMAND — ``btn_c`` enters the
#:    iJO1366 and iML1515 biomass equations at 2e-6. At ε = 1e-5 all 28 read
#:    inactive, ``BTNt2ipp`` included, on a model where biotin is a biomass
#:    precursor.
#: 2. e_coli_core's empty band is a property of its 16-precursor lumped biomass
#:    equation (smallest coefficient 0.0709), not of the engine. It is the one
#:    shipped model with no trace-cofactor precursors, and it was the only one
#:    the raise was measured on.
#: 3. The leak still argues for a higher ε — ``M_j · IntFeasTol + FeasTol`` is
#:    1.001e-6 on stock BiGG bounds — but that leaves the interval
#:    ``(1.001e-6, 2.087e-6)``, 2.08× wide, with a measured numerical failure
#:    point at exactly 1e-6 on its lower edge. ε is set against the upper
#:    constraint, whose violation loses biology, and the leak is removed by
#:    clamping (``use_bound_clamp`` / ``auto_clamp_loaded_bounds``, both
#:    default-True) rather than by moving the definition of "active".
#: 4. A per-model ``ε = k · max_j(M_j) · IntFeasTol`` was evaluated and
#:    rejected: measured on the built problems, ``max_j(M_j)`` is 1000 on five
#:    of six shipped models and 999999 on iJN1462, so it is a constant on five
#:    and three decades too high on the sixth. See ``utils.numerics``.
#:
#: An earlier version of this note claimed ``M_j = 1000`` on 100 % of coupling
#: rows, citing 137/137 and 3353/3353. The row counts are right, the fractions
#: are not: under an applied medium the exchange rows carry M_j = 100, making
#: it 114/137 (83.2 %) and 3013/3353 (89.9 %). Two decades on ~90 % of rows,
#: one decade on the rest.
#:
#: Mitigations still in force: ``IntegralityFocus = 1`` in
#: ``DEFAULT_MILP_CONFIG`` discourages solutions that exploit the integrality
#: tolerance; ``formulation="indicator"`` (per ProblemBuilder) removes the
#: Big-M coupling entirely; and
#: :func:`create_activity_witness_constraints` logs a WARNING naming the
#: offending reactions when the model it is handed violates the rule.
#:
#: Matrix conditioning is NOT a reason to keep ε small. Measured on the built
#: e_coli_core problem, |coefficient| spans 1.78e-15 … 6.39e3 (18.6 decades,
#: set by the ΔG-side ``TD_FEAS`` rows) and 9.86e-27 … 6.39e3 (29.8 decades)
#: once the correlated-uncertainty ``CC_DGSTD`` rows are included — both
#: independent of ε. Inside the flux/use + witness block, raising ε NARROWS
#: the span: 11 decades at ε = 1e-8, 8 decades at ε = 1e-5.
#: ``NumericFocus`` therefore does not need to be raised for this witness;
#: ``DEFAULT_MILP_CONFIG`` ships ``numeric_emphasis_level = 1`` and
#: ``solvers/config.py`` explains why. (This note used to instruct callers to
#: pair the witness with ``NumericFocus = 2``, contradicting the shipped
#: config. The instruction is withdrawn.)
DEFAULT_ACTIVITY_WITNESS_EPSILON: float = ACTIVITY_WITNESS_EPSILON


#: Guard state: one WARNING per distinct (ε, leak) pair per process. The
#: witness is built once per master solve, but some strategies rebuild it per
#: iteration, and a rule violation is a property of the model + ε rather than
#: of the call, so repeating it every iteration would only bury it.
_LEAK_RULE_WARNED: set[tuple[float, float]] = set()


def _witness_bigm(rxn: Any) -> float:
    """
    Return the Big-M this reaction contributes to ``v ≤ M·FU``, as emitted.

    Mirrors ``ProblemBuilder._resolve_flux_bounds``: the reaction's own finite
    bound, with ``BIGM`` substituted only for ±inf.
    """
    from stoika.utils.numerics import BIGM

    ub = rxn.upper_bound
    lb = rxn.lower_bound
    ub_net = BIGM if ub == float("inf") else ub
    lb_net = -BIGM if lb == -float("inf") else lb
    return max(0.0, float(ub_net), -float(lb_net))


def _warn_if_leak_exceeds_epsilon(
    thermo_model: ThermoModel,
    reaction_ids: list[str],
    epsilon: float,
) -> None:
    """
    Check ``IntFeasTol · M_j + FeasTol ≤ ε`` against the bounds handed in.

    Below that threshold a use-binary can read OFF while its reaction still
    carries up to ``M_j · IntFeasTol`` of flux, so "inactive" and "active"
    overlap and the witness no longer defines a partition. This used to be
    asserted in a comment and violated in practice; it is now measured at
    emission time and named.
    """
    int_feas = float(DEFAULT_MILP_CONFIG.milp_integer_feasibility_tolerance or 1e-9)
    feas = float(DEFAULT_MILP_CONFIG.lp_feasibility_tolerance or 1e-9)

    worst: list[tuple[float, str]] = []
    for rxn_id in reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
        except (KeyError, AttributeError):
            continue
        worst.append((_witness_bigm(rxn), rxn_id))
    if not worst:
        return

    worst.sort(reverse=True)
    m_max = worst[0][0]
    leak = m_max * int_feas + feas
    if leak <= epsilon:
        return

    n_offending = sum(1 for m, _ in worst if m * int_feas + feas > epsilon)
    key = (round(epsilon, 15), round(leak, 15))
    if key in _LEAK_RULE_WARNED:
        return
    _LEAK_RULE_WARNED.add(key)

    from stoika.utils.numerics import ACTIVITY_WITNESS_EPSILON, BIGM

    if m_max > BIGM:
        remedy = (
            f"Clamp flux bounds first (utils.model_bounds.clamp_loaded_bounds, "
            f"default-on in the reduction and dynamic workflows): that "
            f"takes M_j to {BIGM:.6g} and the leak to "
            f"{BIGM * int_feas + feas:.3g} without touching what counts as "
            f"active."
        )
    else:
        remedy = (
            f"Bounds are already at or below BIGM = {BIGM:.6g}, so the only "
            f"lever left is ε itself (shipped default "
            f"{ACTIVITY_WITNESS_EPSILON:.3g}). Raising it redefines what "
            f"counts as an active reaction — measure the reclassification "
            f"before overriding it per call."
        )

    logger.warning(
        "[witness] Activity-witness rule VIOLATED: IntFeasTol·M_j + FeasTol = "
        "%.3g > ε = %.3g on %d of %d witnessed reactions (widest M_j = %.6g, "
        "e.g. %s). A use-binary can read OFF while its reaction carries up to "
        "%.3g mmol/gDW/h, so 'inactive' overlaps 'active' by construction. %s",
        leak,
        epsilon,
        n_offending,
        len(worst),
        m_max,
        ", ".join(rid for _m, rid in worst[:3]),
        m_max * int_feas,
        remedy,
    )


def create_activity_witness_constraints(
    thermo_model: ThermoModel,
    reaction_ids: list[str],
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
) -> list[OptimizationConstraint]:
    """
    Create Big-M activity-witness constraints.

    For each reaction, emits two ordinary linear constraints

    - ``F_COUP_MIN_{rxn}``: ``v_f - ε · FU ≥ 0``    (FU=1 ⇒ v_f ≥ ε)
    - ``R_COUP_MIN_{rxn}``: ``v_r - ε · BU ≥ 0``    (BU=1 ⇒ v_r ≥ ε)

    Combined with the existing upper Big-M coupling
    ``v_f ≤ forward_ub · FU`` from
    :mod:`stoika.optim.problem_builder._emit_flux_use_coupling`, this
    produces a fixed-charge-style block:

        ε · FU  ≤  v_f  ≤  forward_ub · FU

    When ``FU = 0`` both bounds collapse to 0; when ``FU = 1`` the flux
    is forced to be ``≥ ε``.

    Why Big-M (and not native indicator constraints)
    ------------------------------------------------
    The previous formulation used native ``IndicatorConstraint`` objects
    with ε on the RHS, keeping ε out of the matrix entirely. The move to
    Big-M puts ε in as a coefficient, in exchange for:

    - A real LP-relaxation cut (indicators don't relax),
    - Compatibility with ``grbtune`` parameter optimization (indicators
      reformulate internally and don't expose the same parameter
      surface),
    - Cross-solver portability of `.lp` / `.mps` files.

    The "~11 decades of dynamic range" this used to cite as the price is
    measured, but it is the span of the flux/use + witness BLOCK, not of
    the matrix: on the built e_coli_core problem the whole big-M matrix
    spans 1.78e-15 … 6.39e3 (18.6 decades, driven by the ΔG-side
    ``TD_FEAS`` rows) and 9.86e-27 … 6.39e3 once the ``CC_DGSTD``
    correlated-uncertainty rows are counted. Both are ε-independent, so ε
    never sets the conditioning of the shipped build; and within the
    coupling block, raising ε narrows the span rather than widening it
    (11 decades at ε = 1e-8, 8 at ε = 1e-5, 7 at ε = 1e-5 with clamped
    bounds).

    Skip emission when the matching directional bound is ≤ ε —
    otherwise the constraint becomes infeasible whenever the binary
    fires (variable bound forces ``v_f < ε`` while witness demands
    ``v_f ≥ ε``).

    Rule check at emission. ``IntFeasTol · M_j ≤ ε`` must hold per
    reaction, where ``M_j`` is the reaction's own flux bound: below that,
    the solver can hold a use-binary OFF while the reaction still carries
    up to ``M_j · IntFeasTol`` of flux, so "off" and "on" overlap. This
    function now checks it against the bounds it is actually handed and
    logs a WARNING naming the widest offenders. The usual fix is to clamp
    flux bounds (``stoika.utils.model_bounds.clamp_loaded_bounds``,
    already the default in the scan and workflow paths), not to raise ε
    further.

    Parameters
    ----------
    thermo_model : ThermoModel
        The thermodynamic model containing reactions.
    reaction_ids : list[str]
        IDs of reactions to add witnesses for.
    activity_witness_epsilon : float, optional
        Minimum flux required when the corresponding use-binary is at 1
        (default: ``DEFAULT_ACTIVITY_WITNESS_EPSILON`` = 1e-8).

    Returns
    -------
    list[OptimizationConstraint]
        Linear constraints to append to ``problem.constraints``.

    Examples
    --------
    >>> witness = create_activity_witness_constraints(model, reaction_ids)
    >>> problem.constraints.extend(witness)

    """
    from stoika.optim import OptimizationConstraint

    _warn_if_leak_exceeds_epsilon(
        thermo_model, reaction_ids, float(activity_witness_epsilon)
    )

    new_constraints: list[OptimizationConstraint] = []

    for rxn_id in reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
            f_var = rxn.forward_variable_name
            r_var = rxn.reverse_variable_name
            fu_var = rxn.forward_use_variable_name
            bu_var = rxn.backward_use_variable_name

            max_fwd_flux = rxn.upper_bound
            max_bwd_flux = -rxn.lower_bound

            # Forward witness: FU == 1 ⇒ v_f ≥ ε.
            # When the forward bound is > ε, emit F ≥ ε·FU so a forward-active
            # flag costs real flux. When the forward bound is ≤ ε the reaction
            # cannot carry a meaningful forward flux, so that witness would
            # force infeasibility whenever FU fires — but merely SKIPPING it
            # (the pre-2026-05-29 behaviour) left FU free to switch on at ZERO
            # flux cost: a ghost-activity hole. The cardinality/superset
            # accounting reads NU = 1 − FU − BU, so a free FU=1 makes the
            # reaction decode as "active" (NU=0) while carrying no flux. (This
            # is exactly the failure seen on a genome-scale task: forward-only 25HVITD2t was decoded
            # active via an unwitnessed BU=1, R=0.) Closing the hole: when a
            # direction is flux-incapable (bound ≤ ε), PIN its use variable to 0
            # so it can never be flagged active.
            if max_fwd_flux > activity_witness_epsilon:
                new_constraints.append(
                    OptimizationConstraint(
                        name=f"F_COUP_MIN_{rxn.id}",
                        expression={f_var: 1.0, fu_var: -float(activity_witness_epsilon)},
                        lb=0.0,
                    )
                )
            else:
                new_constraints.append(
                    OptimizationConstraint(
                        name=f"FU_PIN0_{rxn.id}",
                        expression={fu_var: 1.0},
                        lb=0.0,
                        ub=0.0,
                    )
                )

            # Reverse witness: BU == 1 ⇒ v_r ≥ ε. Same ghost-closing rule on the
            # reverse direction — pin BU = 0 when the reverse bound is ≤ ε.
            if max_bwd_flux > activity_witness_epsilon:
                new_constraints.append(
                    OptimizationConstraint(
                        name=f"R_COUP_MIN_{rxn.id}",
                        expression={r_var: 1.0, bu_var: -float(activity_witness_epsilon)},
                        lb=0.0,
                    )
                )
            else:
                new_constraints.append(
                    OptimizationConstraint(
                        name=f"BU_PIN0_{rxn.id}",
                        expression={bu_var: 1.0},
                        lb=0.0,
                        ub=0.0,
                    )
                )

        except (KeyError, AttributeError):
            logger.warning(
                f"Could not add activity-witness constraints for reaction '{rxn_id}'."
            )

    return new_constraints


# ----------------------------------------------------------------------------
# Backward-compatibility aliases (deprecated)
# ----------------------------------------------------------------------------


def create_activity_witness_indicators(
    thermo_model: ThermoModel,
    reaction_ids: list[str],
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
) -> list[OptimizationConstraint]:
    """
    .. deprecated::
        Renamed to :func:`create_activity_witness_constraints`. The witness
        layer is now Big-M (linear constraints), not native indicators —
        the function name has changed accordingly. The return type is now
        ``list[OptimizationConstraint]`` instead of
        ``list[IndicatorConstraint]``; callers must extend
        ``problem.constraints`` rather than ``problem.indicator_constraints``.
    """
    import warnings

    warnings.warn(
        "create_activity_witness_indicators() is deprecated; use "
        "create_activity_witness_constraints() instead. The witness is now "
        "Big-M (linear), not native indicators. The return type and the "
        "target attribute on AbstractOptimizationProblem have both changed: "
        "extend `problem.constraints`, not `problem.indicator_constraints`.",
        DeprecationWarning,
        stacklevel=2,
    )
    return create_activity_witness_constraints(
        thermo_model, reaction_ids, activity_witness_epsilon=activity_witness_epsilon
    )


def create_coupling_constraints_batch(
    thermo_model: ThermoModel,
    reaction_ids: list[str],
    coupling_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
) -> list[OptimizationConstraint]:
    """
    .. deprecated::
        Use :func:`create_activity_witness_constraints` with
        ``activity_witness_epsilon`` instead.
    """
    import warnings

    warnings.warn(
        "create_coupling_constraints_batch() is deprecated; use "
        "create_activity_witness_constraints() with `activity_witness_epsilon` "
        "instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return create_activity_witness_constraints(
        thermo_model,
        reaction_ids,
        activity_witness_epsilon=coupling_epsilon,
    )


# ============================================================================
# Single Activity Configuration
# ============================================================================


def find_single_activity_config(
    thermo_model: ThermoModel,
    reaction_ids_to_consider: list[str],
    activity_variable_type: Literal["FU", "BU", "NU"],
    solver_prototype: SolverInterface,
    base_tfba_problem: AbstractOptimizationProblem | None = None,
    additional_constraints: list[OptimizationConstraint] | None = None,
    solver_config: SolverConfig | None = None,
    output_dir_for_failed_lp: Path | None = None,
    constraint_validation_tolerance: float = DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
    binary_validation_tolerance: float = DEFAULT_BINARY_VAR_TOLERANCE,
    flux_validation_threshold: float = DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
) -> tuple[Solution, AbstractOptimizationProblem, list[dict[str, Any]]]:
    """
    Find a single configuration that maximizes sum of specified activity variables.

    This is the core solving step used iteratively by find_alternative_activity_states.
    It builds an optimization problem with an objective to maximize the sum of
    the specified activity variables (FU, BU, or NU) for the given reactions.

    Parameters
    ----------
    thermo_model : ThermoModel
        The thermodynamic model
    reaction_ids_to_consider : list[str]
        Reactions to include in the objective
    activity_variable_type : {'FU', 'BU', 'NU'}
        Type of activity variable to maximize
    solver_prototype : SolverInterface
        Solver interface instance (used to create a new solver)
    base_tfba_problem : AbstractOptimizationProblem, optional
        Base problem to copy (if None, builds from scratch)
    additional_constraints : list[OptimizationConstraint], optional
        Additional constraints to add (e.g., integer cuts)
    solver_config : SolverConfig, optional
        Solver configuration (default: DEFAULT_MILP_CONFIG)
    output_dir_for_failed_lp : Path, optional
        Directory to save LP files for failed solves
    constraint_validation_tolerance : float, optional
        Tolerance for constraint validation
    binary_validation_tolerance : float, optional
        Tolerance for binary variable validation
    flux_validation_threshold : float, optional
        Minimum flux to consider active

    Returns
    -------
    solution : Solution
        The solver solution
    problem : AbstractOptimizationProblem
        The optimization problem that was solved
    violations : list[dict[str, Any]]
        List of validation violations (empty if solution is valid)

    Examples
    --------
    >>> sol, prob, viols = find_single_activity_config(
    ...     thermo_model=model,
    ...     reaction_ids_to_consider=rxn_ids,
    ...     activity_variable_type="NU",
    ...     solver_prototype=solver,
    ... )
    >>> if not viols:
    ...     print(f"Valid solution with objective: {sol.objective_value}")

    """
    from stoika.optim import (
        AbstractOptimizationProblem,
        OptimizationObjective,
        ProblemBuilder,
    )
    from stoika.solvers import Solution

    # Build or copy base problem
    if base_tfba_problem is None:
        builder = ProblemBuilder()
        current_problem: AbstractOptimizationProblem = builder.build_tfba_problem(
            thermo_model
        )
        logger.info(
            f"Built base TFBA problem for single activity config analysis (activity: {activity_variable_type})."
        )
    else:
        # CRITICAL: forward indicator_constraints_init too. The base TFBA
        # problem stores TD_FEAS_F/TD_FEAS_B (directionality) AND
        # V_FU_COUPLING/V_BU_COUPLING (binary→flux upper coupling:
        # FU=0 ⇒ F=0, BU=0 ⇒ R=0) AND NU_NET_FLUX (NU=1 ⇒ NET=0) on the
        # `indicator_constraints` field, NOT on the linear `constraints`
        # container. Forgetting to forward it means the iteration MILP has
        # no thermodynamic-direction enforcement AND no binary-flux
        # coupling — the solver then returns "optimal" solutions that
        # validate_solution_feasibility correctly flags as
        # BWD_ACTIVE_BU_INACTIVE / FWD_ACTIVE_FU_INACTIVE. (Same class of
        # bug as the missing TD_FEAS forwarding in
        # find_alternative_constrained_slack_relaxations that surfaced
        # during the relaxation refactor.)
        current_problem = AbstractOptimizationProblem(
            name=f"{base_tfba_problem.name}_sgl_act_copy_{id(additional_constraints)}",
            variables_init=list(base_tfba_problem.variables),
            constraints_init=list(base_tfba_problem.constraints),
            indicator_constraints_init=list(
                base_tfba_problem.indicator_constraints
            ),
            objective=OptimizationObjective(),
        )
        logger.info(
            f"Using (a copy of) provided base TFBA problem for single activity config analysis (activity: {activity_variable_type})."
        )

    # Add additional constraints if provided
    if additional_constraints:
        current_problem.constraints.extend(additional_constraints)
        logger.info(
            f"Added {len(additional_constraints)} additional constraints to problem '{current_problem.name}'."
        )

    # Build objective expression
    target_activity_vars_for_objective_map: dict[str, str] = {}
    existing_var_names_in_problem = {v.name for v in current_problem.variables}

    for rxn_id in reaction_ids_to_consider:
        try:
            reaction = thermo_model.reactions.get_by_id(rxn_id)
            target_var_name: str | None = None

            if activity_variable_type == "FU":
                target_var_name = reaction.forward_use_variable_name
            elif activity_variable_type == "BU":
                target_var_name = reaction.backward_use_variable_name
            elif activity_variable_type == "NU":
                target_var_name = reaction.not_use_variable_name

            if target_var_name and target_var_name in existing_var_names_in_problem:
                target_activity_vars_for_objective_map[rxn_id] = target_var_name
            elif target_var_name:
                logger.warning(
                    f"Target activity variable '{target_var_name}' (type: {activity_variable_type}) for reaction '{rxn_id}' "
                    f"not found in the base problem variables. Skipping for objective construction."
                )
        except KeyError:
            logger.warning(
                f"Reaction ID '{rxn_id}' (from reaction_ids_to_consider) not found in model. "
                f"Skipping for {activity_variable_type} objective construction."
            )

    if not target_activity_vars_for_objective_map:
        logger.error(
            f"No valid {activity_variable_type} variables to apply 'maximize sum' objective based on 'reaction_ids_to_consider'."
        )
        return (
            Solution(status=f"error_no_{activity_variable_type}_vars_in_objective"),
            current_problem,
            [],
        )

    # Set objective
    milp_obj_expr = dict.fromkeys(target_activity_vars_for_objective_map.values(), 1.0)
    current_problem.objective = OptimizationObjective(
        expression=milp_obj_expr,
        direction="max",
        name=f"maximize_sum_{activity_variable_type}",
    )

    # Build and solve
    solver = type(solver_prototype)()
    active_solver_config = (
        solver_config if solver_config is not None else DEFAULT_MILP_CONFIG
    )

    effective_params_for_solve = active_solver_config.get_solver_params(
        solver.get_solver_name(), is_milp=True
    )
    logger.debug(
        f"Effective solver parameters for problem '{current_problem.name}': {effective_params_for_solve}"
    )

    solver.build_problem_from_abstract(current_problem, config=active_solver_config)

    logger.info(
        f"Optimizing problem '{current_problem.name}' (target: max sum({activity_variable_type}))..."
    )
    solution = solver.optimize()

    violations: list[dict[str, Any]] = []

    # Validate solution if successful
    if (
        solution.status
        in [
            "optimal",
            "suboptimal",
            "time_limit_feasible",
            "aborted_feasible",
            "objective_limit",
        ]
        and solution.objective_value is not None
    ):
        logger.info(
            f"Solver reported success for '{current_problem.name}'. Sum of {activity_variable_type} = {solution.objective_value:.2f} (Status: {solution.status})"
        )

        is_valid, violations = validate_solution_feasibility(
            solution,
            current_problem,
            thermo_model,
            constraint_validation_tolerance,
            binary_validation_tolerance,
            flux_validation_threshold,
        )

        if not is_valid:
            logger.critical(
                f"SOLUTION VALIDATION FAILED for problem '{current_problem.name}' (solver status '{solution.status}')! "
                f"Found {len(violations)} violations."
            )
            for i, viol in enumerate(violations[:10]):
                # Helper to format numbers safely
                def format_num(val, fmt):
                    return f"{val:{fmt}}" if isinstance(val, (int, float)) else str(val)

                expr_val_str = format_num(viol.get("expression_value"), ".4e")
                viol_mag_str = format_num(viol.get("violation_magnitude"), ".4e")
                lb_str = (
                    format_num(viol.get("lb"), ".4g")
                    if viol.get("lb") is not None
                    else "N/A"
                )
                ub_str = (
                    format_num(viol.get("ub"), ".4g")
                    if viol.get("ub") is not None
                    else "N/A"
                )

                logger.critical(
                    f"  Violation {i + 1}: Check='{viol.get('constraint_name', viol.get('type'))}', "
                    f"Message='{viol.get('message', '')}', "
                    f"Value={expr_val_str}, LB={lb_str}, UB={ub_str}, "
                    f"ViolMag={viol_mag_str}"
                )
            if len(violations) > 10:
                logger.critical(f"  ... and {len(violations) - 10} more violations.")

            solution.status = f"{solution.status}_validation_failed"

            if output_dir_for_failed_lp:
                safe_name = "".join(
                    c if c.isalnum() or c in ["_", "-"] else "_"
                    for c in current_problem.name[:40]
                )
                fname = f"validation_failed_{safe_name}_{solution.status.replace('_validation_failed', '_orig_solver_status')}.lp"
                fpath = output_dir_for_failed_lp / fname
                try:
                    fpath.parent.mkdir(parents=True, exist_ok=True)
                    solver.write_to_file(str(fpath))
                except Exception as e:
                    logger.exception(
                        f"Could not write LP for validation failure '{current_problem.name}': {e}"
                    )
        else:
            logger.info(f"Solution for '{current_problem.name}' PASSED validation.")
    else:
        logger.warning(
            f"Optimization for '{current_problem.name}' did not find optimal/feasible solution "
            f"or no objective value. Status: {solution.status}. Objective: {solution.objective_value}"
        )
        if output_dir_for_failed_lp and solution.status not in [
            "loaded",
            "empty",
            "error_getting_status",
            "not_solved",
            f"error_no_{activity_variable_type}_vars_in_objective",
            f"error_no_{activity_variable_type}_vars",
        ]:
            safe_name = "".join(
                c if c.isalnum() or c in ["_", "-"] else "_"
                for c in current_problem.name[:40]
            )
            fname = f"single_solve_failed_{safe_name}_{solution.status}.lp"
            fpath = output_dir_for_failed_lp / fname
            try:
                fpath.parent.mkdir(parents=True, exist_ok=True)
                solver.write_to_file(str(fpath))
            except Exception as e:
                logger.exception(
                    f"Could not write LP for failed single solve '{current_problem.name}': {e}"
                )

    return solution, current_problem, violations


# ============================================================================
# Alternative Activity States Enumeration (no-good-cut iterative parsimony)
# ============================================================================


def find_alternative_activity_states(
    thermo_model: ThermoModel,
    solver_prototype: SolverInterface,
    reaction_focus: Literal["internal", "exchange", "all"] | list[str],
    activity_variable_type: Literal["FU", "BU", "NU"],
    max_attempts: int = 10,
    base_tfba_problem: AbstractOptimizationProblem | None = None,
    additional_constraints_for_base: list[OptimizationConstraint] | None = None,
    output_dir_for_failed_lp: Path | None = None,
    constraint_validation_tolerance: float = DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
    binary_validation_tolerance: float = DEFAULT_BINARY_VAR_TOLERANCE,
    flux_validation_threshold: float = DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
    first_call_solver_config: SolverConfig | None = None,
    subsequent_call_solver_config: SolverConfig | None = None,
    objective_value_tolerance: float = EPSILON,
    min_plus_p: int = 0,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    flux_coupling_epsilon: float | None = None,
    enforce_parsimony_via_cardinality_constraint: bool = False,
) -> dict[str, Any]:
    """
    Find alternative activity states within p reactions of the minimal active set size.

    Iterative no-good-cut enumeration of alternative parsimony-optimal
    activity configurations. At each iteration solves ``max Σ activity``
    under the cardinality constraint ``Σ activity ≥ M − p`` (where M is
    the optimal active-set size and ``p = min_plus_p``) plus integer
    cuts excluding all previously accepted solutions.

    For a backbone-directed variant that maximizes *newly discovered*
    NU flips per iteration, see
    :func:`stoika.analysis.parsimony.reaction_activity.maxflip_enumeration.maxflip_enumerate`.

    Parameters
    ----------
    thermo_model : ThermoModel
        The thermodynamic model
    solver_prototype : SolverInterface
        Solver interface instance
    reaction_focus : {'internal', 'exchange', 'all'} or list[str]
        Which reactions to include in analysis
    activity_variable_type : {'FU', 'BU', 'NU'}
        Type of activity variable to analyze
    max_attempts : int, optional
        Maximum attempts to find alternatives (default: 10)
    base_tfba_problem : AbstractOptimizationProblem, optional
        Base problem to use (if None, builds from scratch)
    additional_constraints_for_base : list[OptimizationConstraint], optional
        Additional constraints for the base problem
    output_dir_for_failed_lp : Path, optional
        Directory to save LP files for debugging
    constraint_validation_tolerance : float, optional
        Tolerance for constraint validation
    binary_validation_tolerance : float, optional
        Tolerance for binary variables
    flux_validation_threshold : float, optional
        Minimum flux to consider active
    first_call_solver_config : SolverConfig, optional
        Solver config for first optimization (more thorough)
    subsequent_call_solver_config : SolverConfig, optional
        Solver config for subsequent optimizations (faster)
    objective_value_tolerance : float, optional
        Tolerance for objective value comparisons
    min_plus_p : int, optional
        Additional reactions from minimal size allowed (default: 0)
        If minimal active set has size M, allows sets of size M to M+p
    activity_witness_epsilon : float, optional
        Structural zero used as the right-hand side of the
        ``FU == 1 ⇒ F >= ε`` / ``BU == 1 ⇒ R >= ε`` activity-witness
        indicators (default: ``1e-6`` — see
        ``DEFAULT_ACTIVITY_WITNESS_EPSILON``).
    flux_coupling_epsilon : float, optional
        **Deprecated** alias for ``activity_witness_epsilon``. Provided for
        backward compatibility with code written before the indicator
        refactor; passes through with a ``DeprecationWarning``.

    Returns
    -------
    dict[str, Any]
        Dictionary with keys:
        - 'valid_alternatives': list of valid alternative configurations
        - 'invalid_candidates': list of numerically invalid solutions found

    Examples
    --------
    >>> results = find_alternative_activity_states(
    ...     thermo_model=model,
    ...     solver_prototype=solver,
    ...     reaction_focus="internal",
    ...     activity_variable_type="NU",
    ...     max_attempts=20,
    ...     min_plus_p=2,  # Allow up to 2 additional active reactions
    ... )
    >>> print(f"Found {len(results['valid_alternatives'])} alternatives")
    >>> for alt in results["valid_alternatives"]:
    ...     print(
    ...         f"Alternative {alt['alternative_index']}: {alt['active_set_size']} active reactions"
    ...     )

    Notes
    -----
    The algorithm works as follows:
    1. Find first solution to establish minimal active set size M
    2. Add constraint: NU sum >= M - p (allows active sets of size M to M+p)
    3. Add integer cut to exclude current solution
    4. Repeat until max_attempts reached or no more solutions found
    5. If a smaller minimal set is found, optionally reset or filter previous solutions

    The min_plus_p parameter controls parsimony:
    - min_plus_p=0: Strict minimal sets only
    - min_plus_p>0: Allow slightly larger sets for more diversity

    """
    from stoika.core.reaction import StoikaReaction
    from stoika.optim import (
        AbstractOptimizationProblem,
        OptimizationConstraint,
        OptimizationObjective,
        ProblemBuilder,
    )

    # Resolve deprecated `flux_coupling_epsilon` alias if supplied
    if flux_coupling_epsilon is not None:
        import warnings

        warnings.warn(
            "`flux_coupling_epsilon` is deprecated; use "
            "`activity_witness_epsilon` instead. It encodes the structural "
            "zero on activity-witness indicators (see "
            "DEFAULT_ACTIVITY_WITNESS_EPSILON).",
            DeprecationWarning,
            stacklevel=2,
        )
        activity_witness_epsilon = flux_coupling_epsilon

    invalid_solutions: list[dict[str, Any]] = []
    solutions_found: list[dict[str, Any]] = []

    # Determine reaction IDs for objective
    reaction_ids_for_objective: list[str] = []
    if isinstance(reaction_focus, str):
        if reaction_focus == "internal":
            reaction_ids_for_objective = [
                r.id for r in thermo_model.reactions if not r.is_exchange
            ]
        elif reaction_focus == "exchange":
            reaction_ids_for_objective = [
                r.id for r in thermo_model.reactions if r.is_exchange
            ]
        elif reaction_focus == "all":
            reaction_ids_for_objective = [r.id for r in thermo_model.reactions]
        else:
            raise ValueError(f"Unknown reaction_focus string: {reaction_focus}")
    elif isinstance(reaction_focus, list):
        for item in reaction_focus:
            if isinstance(item, str) and item in thermo_model.reactions:
                reaction_ids_for_objective.append(item)
            elif (
                isinstance(item, StoikaReaction)
                and item.id in thermo_model.reactions
            ):
                reaction_ids_for_objective.append(item.id)
            else:
                logger.warning(
                    f"Item '{item!s}' in reaction_focus list not found or invalid. Skipping."
                )
        reaction_ids_for_objective = sorted(list(set(reaction_ids_for_objective)))
    else:
        raise TypeError(f"Invalid type for reaction_focus: {type(reaction_focus)}")

    if not reaction_ids_for_objective:
        logger.warning(
            "No valid reactions selected based on reaction_focus to build objective. Returning empty list."
        )
        return {"valid_alternatives": [], "invalid_candidates": []}

    total_reactions_considered = len(reaction_ids_for_objective)
    logger.info(
        f"Activity analysis will focus on {total_reactions_considered} reactions for type '{activity_variable_type}'."
    )

    # Build base problem
    problem_base_for_alternatives: AbstractOptimizationProblem
    if base_tfba_problem is None:
        builder = ProblemBuilder()
        problem_base_for_alternatives = builder.build_tfba_problem(thermo_model)
    else:
        problem_base_for_alternatives = AbstractOptimizationProblem(
            name=f"{base_tfba_problem.name}_alt_act_base_copy",
            variables_init=list(base_tfba_problem.variables),
            constraints_init=list(base_tfba_problem.constraints),
            indicator_constraints_init=list(base_tfba_problem.indicator_constraints),
            objective=OptimizationObjective(),
        )
    if additional_constraints_for_base:
        problem_base_for_alternatives.constraints.extend(
            additional_constraints_for_base
        )

    # Add activity-witness Big-M constraints (structural-zero enforcement on FU/BU)
    logger.info(
        f"Adding activity-witness constraints "
        f"(activity_witness_epsilon={activity_witness_epsilon})..."
    )
    new_witness = create_activity_witness_constraints(
        thermo_model,
        reaction_ids_for_objective,
        activity_witness_epsilon=activity_witness_epsilon,
    )
    problem_base_for_alternatives.constraints.extend(new_witness)
    logger.info(f"Added {len(new_witness)} activity-witness constraints.")

    # Solver configurations
    if first_call_solver_config is None:
        config_first_call = SolverConfig(
            time_limit_sec=600,
            milp_gap_relative=1e-6,
            output_verbosity_level=0,
            milp_integer_feasibility_tolerance=DEFAULT_MILP_CONFIG.milp_integer_feasibility_tolerance,
            lp_optimality_tolerance=DEFAULT_MILP_CONFIG.lp_optimality_tolerance,
            lp_feasibility_tolerance=DEFAULT_MILP_CONFIG.lp_feasibility_tolerance,
            numeric_emphasis_level=0,
        )
    else:
        config_first_call = first_call_solver_config

    if subsequent_call_solver_config is None:
        base_config_subsequent_calls = SolverConfig(
            time_limit_sec=120,
            milp_gap_relative=1e-4,
            output_verbosity_level=0,
            milp_integer_feasibility_tolerance=DEFAULT_MILP_CONFIG.milp_integer_feasibility_tolerance,
        )
    else:
        base_config_subsequent_calls = subsequent_call_solver_config

    # Enhanced tracking variables
    all_integer_cuts: list[OptimizationConstraint] = []
    sum_constraint_name = f"MIN_SUM_{activity_variable_type}_CONSTRAINT"

    # Minimal set tracking
    max_nu_sum_found: float | None = None
    minimal_active_set_size: int | None = None
    current_min_nu_sum_required: float | None = None

    # Counter
    num_valid_alternatives_found = 0

    # Why did the enumeration loop exit? One of:
    #   "infeasible"            — solver proved no more parsimony-optimal
    #                             alternatives exist. Hybrid mode can
    #                             declare completeness on this.
    #   "time_limit" / "aborted" — solver gave up. More alternatives may
    #                              exist; hybrid mode MUST fall back to scan.
    #   "max_attempts_reached"  — hit the cap before the search was
    #                             exhausted.
    #   "integer_cut_failed"    — couldn't generate a cut to exclude the
    #                             last solution; treat as inconclusive.
    termination_reason: str = "max_attempts_reached"
    last_terminating_status: str | None = None

    logger.info(
        f"Starting alternative-states enumeration with min_plus_p={min_plus_p}, max_attempts={max_attempts}"
    )
    if min_plus_p > 0:
        logger.info(
            f"Will allow active sets up to {min_plus_p} reactions larger than minimal"
        )

    for iter_idx in range(max_attempts):
        logger.info(
            f"--- Alternative-states enumeration: Alternative #{num_valid_alternatives_found + 1} (attempt #{iter_idx + 1}/{max_attempts}) ---"
        )
        if current_min_nu_sum_required is not None:
            equiv_max_active_size = (
                total_reactions_considered - current_min_nu_sum_required
            )
            logger.info(
                f"Current constraint: NU sum >= {current_min_nu_sum_required:.1f} (max active set size: {equiv_max_active_size:.1f})"
            )

        # Configure solver
        current_solver_config_iter: SolverConfig
        if iter_idx == 0:
            current_solver_config_iter = config_first_call
            logger.info("Using thorough solver configuration for first search.")
        else:
            current_solver_config_iter = SolverConfig(
                time_limit_sec=base_config_subsequent_calls.time_limit_sec,
                milp_gap_relative=base_config_subsequent_calls.milp_gap_relative,
                milp_gap_absolute=base_config_subsequent_calls.milp_gap_absolute,
                output_verbosity_level=base_config_subsequent_calls.output_verbosity_level,
                milp_integer_feasibility_tolerance=base_config_subsequent_calls.milp_integer_feasibility_tolerance,
                lp_optimality_tolerance=base_config_subsequent_calls.lp_optimality_tolerance,
                lp_feasibility_tolerance=base_config_subsequent_calls.lp_feasibility_tolerance,
                numeric_emphasis_level=base_config_subsequent_calls.numeric_emphasis_level,
                solver_specific_params={
                    k: v.copy()
                    for k, v in (
                        base_config_subsequent_calls.solver_specific_params or {}
                    ).items()
                },
            )

            # Set BestObjStop + Cutoff based on current constraint.
            # Together they encode "stop on parsimony-optimal incumbent
            # OR prove no such incumbent exists":
            #   • BestObjStop = z* − ε → solver stops the moment it
            #     finds an incumbent with obj ≥ z* − ε (parsimony-
            #     optimal, since obj is integer and ε < 0.5).
            #   • Cutoff = z* − ε → solver prunes any B&B node whose
            #     LP relaxation falls below z* − ε. If the entire tree
            #     gets pruned without an incumbent, Gurobi returns
            #     status=CUTOFF, which is a *proof* that no parsimony-
            #     optimal alternative remains under the accumulated
            #     no-good cuts. Treated as exhausted in section B below.
            #
            # MIPFocus and Heuristics are LEFT AT GUROBI DEFAULTS —
            # the search bias is already encoded by Cutoff + BestObjStop
            # declaratively, so we don't need to push the B&B in either
            # direction. Earlier MIPFocus=1 + Heuristics=0.5 was tuned
            # for incumbent-finding (good for early iters when an
            # alternative exists) but actively hurt the late iter where
            # no alternative remains and the solver must close the
            # bound to terminate cleanly.
            if current_min_nu_sum_required is not None:
                target_stop_value = (
                    current_min_nu_sum_required - objective_value_tolerance
                )
                solver_name_check = solver_prototype.get_solver_name().lower()
                current_solver_config_iter.solver_specific_params.setdefault(
                    solver_name_check, {}
                )

                if solver_name_check == "gurobi":
                    current_solver_config_iter.solver_specific_params[
                        solver_name_check
                    ]["BestObjStop"] = target_stop_value
                    current_solver_config_iter.solver_specific_params[
                        solver_name_check
                    ]["Cutoff"] = target_stop_value

        # Log the resolved per-iteration solver config so the user can
        # verify the BestObjStop + Cutoff wiring is actually in effect.
        # Mirrors the `[MIN-SCAN] iter N: ...` log line on the
        # per-reaction scan path.
        _gp = current_solver_config_iter.solver_specific_params.get("gurobi", {})
        logger.info(
            "[ALT-STATES] iter %d: Threads=%s, TimeLimit=%s s, "
            "MIPFocus=%s, Heuristics=%s, BestObjStop=%s, Cutoff=%s, "
            "IntegralityFocus=%s, MIPGap=%s, IntFeasTol=%s.",
            iter_idx + 1,
            _gp.get("Threads", "<unset>"),
            current_solver_config_iter.time_limit_sec,
            _gp.get("MIPFocus", "<default>"),
            _gp.get("Heuristics", "<default>"),
            _gp.get("BestObjStop", "<unset (iter 1 — z* not yet known)>"),
            _gp.get("Cutoff", "<unset (iter 1 — z* not yet known)>"),
            _gp.get("IntegralityFocus", "<unset>"),
            current_solver_config_iter.milp_gap_relative,
            current_solver_config_iter.milp_integer_feasibility_tolerance,
        )

        # Prepare constraints. Always start with all accumulated no-good
        # cuts (one per past stored alternative). The cardinality
        # constraint Σ activity ≥ z* − slack is OPTIONAL: it tightens
        # the LP relaxation by pruning sub-parsimony branches at every
        # B&B node, but it can also slow down the solve when accumulated
        # no-good cuts make the LP relaxation harder. The default
        # (`enforce_parsimony_via_cardinality_constraint=False`) relies
        # solely on BestObjStop = z* − ε to enforce parsimony: any
        # incumbent at obj ≥ z* − ε is parsimony-optimal (since obj is
        # integer and ε < 0.5), and a solver returning optimal with
        # obj < z* − ε proves the no-good cuts have ruled out all
        # remaining z*-level solutions → exhausted.
        constraints_for_this_iteration = list(all_integer_cuts)

        if (
            enforce_parsimony_via_cardinality_constraint
            and current_min_nu_sum_required is not None
        ):
            # Remove any existing sum constraint
            constraints_for_this_iteration = [
                c
                for c in constraints_for_this_iteration
                if c.name != sum_constraint_name
            ]

            # Add updated sum constraint
            target_activity_vars_for_constraint = {}
            existing_var_names_in_problem = {
                v.name for v in problem_base_for_alternatives.variables
            }

            for rxn_id in reaction_ids_for_objective:
                try:
                    reaction = thermo_model.reactions.get_by_id(rxn_id)
                    target_var_name: str | None = None
                    if activity_variable_type == "FU":
                        target_var_name = reaction.forward_use_variable_name
                    elif activity_variable_type == "BU":
                        target_var_name = reaction.backward_use_variable_name
                    elif activity_variable_type == "NU":
                        target_var_name = reaction.not_use_variable_name

                    if (
                        target_var_name
                        and target_var_name in existing_var_names_in_problem
                    ):
                        target_activity_vars_for_constraint[target_var_name] = 1.0
                except KeyError:
                    logger.warning(
                        f"Reaction ID '{rxn_id}' not found in model for sum constraint."
                    )

            if target_activity_vars_for_constraint:
                from stoika.optim import OptimizationConstraint

                sum_constraint = OptimizationConstraint(
                    name=sum_constraint_name,
                    expression=target_activity_vars_for_constraint,
                    lb=current_min_nu_sum_required - 0.5,
                )
                constraints_for_this_iteration.append(sum_constraint)
                logger.debug(
                    f"Added sum constraint: NU sum >= {current_min_nu_sum_required - 0.5:.1f}"
                )

        # Solve the problem
        solution, _, violations = find_single_activity_config(
            thermo_model,
            reaction_ids_for_objective,
            activity_variable_type,
            solver_prototype,
            base_tfba_problem=problem_base_for_alternatives,
            additional_constraints=constraints_for_this_iteration,
            solver_config=current_solver_config_iter,
            output_dir_for_failed_lp=output_dir_for_failed_lp,
            constraint_validation_tolerance=constraint_validation_tolerance,
            binary_validation_tolerance=binary_validation_tolerance,
            flux_validation_threshold=flux_validation_threshold,
        )

        # ────────────────────────────────────────────────────────────────
        # A. NUMERICALLY-INVALID → store, cut, continue
        # ────────────────────────────────────────────────────────────────
        if "validation_failed" in solution.status:
            logger.warning(
                f"Validation failed for attempt #{iter_idx + 1} – "
                f"storing but continuing enumeration."
            )

            invalid_solutions.append(
                {
                    "attempt_index": iter_idx + 1,
                    "status": solution.status,
                    "objective_value": solution.objective_value,
                    "violations": violations,
                    "primals": solution.primals.copy() if solution.primals else {},
                }
            )

            # Add integer cut to exclude this pattern
            if solution.primals:
                s_one_vars, s_zero_vars = [], []
                for rxn_id in reaction_ids_for_objective:
                    try:
                        rxn = thermo_model.reactions.get_by_id(rxn_id)
                        if activity_variable_type == "FU":
                            var_name = rxn.forward_use_variable_name
                        elif activity_variable_type == "BU":
                            var_name = rxn.backward_use_variable_name
                        else:  # "NU"
                            var_name = rxn.not_use_variable_name

                        val = solution.primals.get(var_name, 0.0)
                        if val > (1.0 - binary_validation_tolerance):
                            s_one_vars.append(var_name)
                        elif val < binary_validation_tolerance:
                            s_zero_vars.append(var_name)
                    except KeyError:
                        continue

                if s_one_vars or s_zero_vars:
                    from stoika.optim import OptimizationConstraint

                    cut_expr = dict.fromkeys(s_zero_vars, 1.0)
                    cut_expr.update(dict.fromkeys(s_one_vars, -1.0))
                    cut_rhs = float(1 - len(s_one_vars))

                    all_integer_cuts.append(
                        OptimizationConstraint(
                            name=f"INT_CUT_INVALID_{activity_variable_type}_{len(all_integer_cuts)}",
                            expression=cut_expr,
                            lb=cut_rhs,
                        )
                    )
                    logger.debug(
                        f"Added integer cut #{len(all_integer_cuts)} "
                        f"to exclude invalid alternative (size={len(s_one_vars)})"
                    )

            continue

        # ────────────────────────────────────────────────────────────────
        # B. INFEASIBLE / NO SOLUTION → stop search
        # ────────────────────────────────────────────────────────────────
        if (
            solution.status
            not in [
                "optimal",
                "suboptimal",
                "time_limit_feasible",
                "aborted_feasible",
                "objective_limit",
            ]
            or solution.objective_value is None
        ):
            logger.info(
                f"No further feasible solutions (status={solution.status}). "
                "Terminating enumeration."
            )
            last_terminating_status = solution.status
            # Both "infeasible" and "cutoff" are *proofs* that no more
            # parsimony-optimal alternatives exist:
            #   • "infeasible" → accumulated no-good cuts made the
            #     feasible region empty.
            #   • "cutoff" → solver pruned the entire B&B tree because
            #     no branch could yield obj ≥ Cutoff = z* − ε; combined
            #     with no-good cuts blocking prior alternatives, this
            #     proves no remaining parsimony-optimal alternative
            #     exists. Treat identically to infeasible so downstream
            #     hybrid logic skips the scan fallback.
            # Anything else (time_limit, aborted, etc.) means the
            # search was cut short — downstream hybrid logic must NOT
            # treat it as provable completeness.
            if solution.status in ("infeasible", "cutoff"):
                termination_reason = "exhausted_parsimony_optimal_alternatives"
            else:
                termination_reason = solution.status or "unknown"
            break

        # ────────────────────────────────────────────────────────────────
        # C. VALID solution → process and store
        # ────────────────────────────────────────────────────────────────
        current_nu_sum = solution.objective_value
        current_active_set_size = total_reactions_considered - current_nu_sum

        # ────────────────────────────────────────────────────────────────
        # C0. EXHAUSTED PARSIMONY-OPTIMAL ALTERNATIVES (no cardinality mode)
        # ────────────────────────────────────────────────────────────────
        # When the cardinality constraint is OFF, the solver is not
        # forced to keep Σ activity ≥ z*. If iter ≥ 2 returns "optimal"
        # with obj < z* − slack − ε, this proves: subject to the
        # accumulated no-good cuts, the maximum possible Σ activity is
        # below the parsimony-optimal cutoff → no more parsimony-optimal
        # alternatives exist. Treat as proper completion.
        if (
            not enforce_parsimony_via_cardinality_constraint
            and current_min_nu_sum_required is not None
            and (solution.status or "").lower() in ("optimal", "suboptimal")
            and current_nu_sum < current_min_nu_sum_required - objective_value_tolerance
        ):
            logger.info(
                "[ALT-STATES] iter %d: solver reached optimum with Σ %s = "
                "%.1f < required %.1f — all parsimony-optimal alternatives "
                "ruled out by accumulated no-good cuts. Exhausted.",
                iter_idx + 1, activity_variable_type,
                current_nu_sum, current_min_nu_sum_required,
            )
            termination_reason = "exhausted_parsimony_optimal_alternatives"
            last_terminating_status = solution.status
            break

        # Handle the first VALID solution - establish the minimal set size.
        # Use `max_nu_sum_found is None` (not `iter_idx == 0`) so the baseline
        # initializes on the first solution that passes validation rather than
        # the first iteration regardless of validation outcome — otherwise
        # attempt #2 hits the `elif` below with `max_nu_sum_found = None`.
        if max_nu_sum_found is None:
            max_nu_sum_found = current_nu_sum
            minimal_active_set_size = int(current_active_set_size)
            current_min_nu_sum_required = max_nu_sum_found - min_plus_p

            logger.info("*** FIRST SOLUTION ESTABLISHES BASELINE ***")
            logger.info(f"Max NU sum found: {max_nu_sum_found:.1f}")
            logger.info(f"Minimal active set size: {minimal_active_set_size}")
            logger.info(
                f"Constraint: NU sum >= {current_min_nu_sum_required:.1f} (allows active sets of size {minimal_active_set_size} to {minimal_active_set_size + min_plus_p})"
            )

        # Check if this is a new best solution (higher NU sum = smaller active set)
        elif current_nu_sum > max_nu_sum_found + 0.5:
            new_minimal_active_set_size = int(current_active_set_size)
            logger.info(
                f"*** FOUND NEW MINIMAL ACTIVE SET SIZE: {new_minimal_active_set_size} (was {minimal_active_set_size}) ***"
            )
            logger.info(
                f"New max NU sum: {current_nu_sum:.1f} (was {max_nu_sum_found:.1f})"
            )

            max_nu_sum_found = current_nu_sum
            minimal_active_set_size = new_minimal_active_set_size
            new_min_nu_sum_required = max_nu_sum_found - min_plus_p

            # Determine what to do with existing solutions
            if min_plus_p == 0:
                # Strict mode: reset everything
                logger.info(
                    "min_plus_p=0: Resetting all previous solutions (strict minimal set)"
                )
                solutions_found.clear()
                all_integer_cuts.clear()
                num_valid_alternatives_found = 0
            else:
                # Flexible mode: keep solutions that still satisfy new constraint
                old_count = len(solutions_found)
                valid_solutions = []

                for sol in solutions_found:
                    if sol["objective_value_milp"] >= new_min_nu_sum_required - 0.5:
                        valid_solutions.append(sol)

                solutions_found = valid_solutions
                removed_count = old_count - len(solutions_found)

                if removed_count > 0:
                    logger.info(
                        f"min_plus_p={min_plus_p}: Removed {removed_count} solutions that no longer satisfy constraint"
                    )
                    logger.info(
                        f"Kept {len(solutions_found)} solutions that still satisfy new constraint"
                    )
                else:
                    logger.info(
                        f"min_plus_p={min_plus_p}: All existing solutions still satisfy new constraint"
                    )

                # Rebuild integer cuts from remaining solutions
                all_integer_cuts.clear()
                for sol_idx, sol in enumerate(solutions_found):
                    active_vars = []
                    inactive_vars = []

                    for rxn_id in reaction_ids_for_objective:
                        try:
                            reaction = thermo_model.reactions.get_by_id(rxn_id)
                            if activity_variable_type == "FU":
                                var_name = reaction.forward_use_variable_name
                            elif activity_variable_type == "BU":
                                var_name = reaction.backward_use_variable_name
                            elif activity_variable_type == "NU":
                                var_name = reaction.not_use_variable_name

                            var_val = sol["target_activity_variables_values"].get(
                                var_name, 0.0
                            )
                            if var_val > (1.0 - binary_validation_tolerance):
                                active_vars.append(var_name)
                            elif var_val < binary_validation_tolerance:
                                inactive_vars.append(var_name)
                        except KeyError:
                            continue

                    if active_vars or inactive_vars:
                        from stoika.optim import OptimizationConstraint

                        cut_expr = {}
                        for var_name in inactive_vars:
                            cut_expr[var_name] = 1.0
                        for var_name in active_vars:
                            cut_expr[var_name] = -1.0
                        cut_rhs = float(1 - len(active_vars))

                        if cut_expr:
                            integer_cut = OptimizationConstraint(
                                name=f"REBUILT_CUT_{sol_idx}",
                                expression=cut_expr,
                                lb=cut_rhs,
                            )
                            all_integer_cuts.append(integer_cut)
                            logger.debug(
                                f"Rebuilt integer cut for solution {sol_idx + 1}"
                            )

                num_valid_alternatives_found = len(solutions_found)

            current_min_nu_sum_required = new_min_nu_sum_required
            logger.info(
                f"Updated constraint: NU sum >= {current_min_nu_sum_required:.1f}"
            )

        elif current_nu_sum >= current_min_nu_sum_required - 0.5:
            if solution.status == "objective_limit":
                logger.info(
                    f"Valid solution found: NU sum={current_nu_sum:.1f}, active set size={current_active_set_size:.0f} (objective limit)"
                )
            else:
                logger.info(
                    f"Valid solution found: NU sum={current_nu_sum:.1f}, active set size={current_active_set_size:.0f}"
                )
        else:
            logger.warning(
                f"Solution violates constraint: NU sum={current_nu_sum:.1f} < required {current_min_nu_sum_required:.1f}"
            )
            logger.warning(
                "This should not happen due to sum constraint - potential solver issue"
            )
            continue

        # Process and store the valid solution
        current_target_vars_values: dict[str, float] = {}
        active_target_rxns_in_sol: list[str] = []
        inactive_target_rxns_in_sol: list[str] = []
        s_one_activity_vars_for_cut: list[str] = []
        s_zero_activity_vars_for_cut: list[str] = []

        for r_id in reaction_ids_for_objective:
            try:
                rxn_obj_from_model = thermo_model.reactions.get_by_id(r_id)
                target_var_name_for_this_rxn: str | None = None
                if activity_variable_type == "FU":
                    target_var_name_for_this_rxn = (
                        rxn_obj_from_model.forward_use_variable_name
                    )
                elif activity_variable_type == "BU":
                    target_var_name_for_this_rxn = (
                        rxn_obj_from_model.backward_use_variable_name
                    )
                elif activity_variable_type == "NU":
                    target_var_name_for_this_rxn = (
                        rxn_obj_from_model.not_use_variable_name
                    )

                if target_var_name_for_this_rxn and solution.primals:
                    val = solution.primals.get(target_var_name_for_this_rxn, 0.0)
                    current_target_vars_values[target_var_name_for_this_rxn] = val

                    if val > (1.0 - binary_validation_tolerance):
                        active_target_rxns_in_sol.append(r_id)
                        s_one_activity_vars_for_cut.append(target_var_name_for_this_rxn)
                    elif val < binary_validation_tolerance:
                        inactive_target_rxns_in_sol.append(r_id)
                        s_zero_activity_vars_for_cut.append(
                            target_var_name_for_this_rxn
                        )
                    else:
                        logger.warning(
                            f"Variable {target_var_name_for_this_rxn} has intermediate value {val:.4f}"
                        )
            except KeyError:
                logger.exception(
                    f"Reaction {r_id} not found during solution processing."
                )
                continue

        # Store the solution with enhanced metadata
        solutions_found.append(
            {
                "alternative_index": num_valid_alternatives_found + 1,
                "objective_value_milp": solution.objective_value,
                "status": solution.status,
                "target_activity_type": activity_variable_type,
                "target_activity_variables_values": current_target_vars_values,
                "reactions_with_target_var_on": sorted(active_target_rxns_in_sol),
                "reactions_with_target_var_off": sorted(inactive_target_rxns_in_sol),
                "all_primals": solution.primals.copy() if solution.primals else {},
                "active_set_size": len(inactive_target_rxns_in_sol),
                "nu_sum": solution.objective_value,
                "total_reactions_considered": total_reactions_considered,
                "min_plus_p_used": min_plus_p,
            }
        )

        num_valid_alternatives_found += 1
        logger.info(f"*** STORED ALTERNATIVE #{num_valid_alternatives_found} ***")
        logger.info(f"  NU sum: {solution.objective_value:.1f}")
        logger.info(f"  Active set size: {len(inactive_target_rxns_in_sol)}")
        logger.info(f"  Status: {solution.status}")

        # Generate integer cut
        if not s_one_activity_vars_for_cut and not s_zero_activity_vars_for_cut:
            logger.warning(
                "Cannot generate integer cut: no clear binary variables. Stopping."
            )
            termination_reason = "integer_cut_failed"
            break

        from stoika.optim import OptimizationConstraint

        cut_expr: dict[str, float] = {}
        for var_name in s_zero_activity_vars_for_cut:
            cut_expr[var_name] = 1.0
        for var_name in s_one_activity_vars_for_cut:
            cut_expr[var_name] = -1.0
        cut_rhs = float(1 - len(s_one_activity_vars_for_cut))

        if not cut_expr:
            logger.warning("Integer cut expression is empty. Stopping.")
            termination_reason = "integer_cut_failed"
            break

        integer_cut = OptimizationConstraint(
            name=f"INT_CUT_ALT_ACTIVITY_{activity_variable_type}_{len(all_integer_cuts)}",
            expression=cut_expr,
            lb=cut_rhs,
        )
        all_integer_cuts.append(integer_cut)
        logger.debug(f"Added integer cut #{len(all_integer_cuts)}")

    # Final summary
    if not solutions_found:
        logger.warning(
            f"No alternative '{activity_variable_type}' configurations found."
        )
    else:
        logger.info("=== ALTERNATIVE-STATES ENUMERATION COMPLETE ===")
        logger.info(f"Found {len(solutions_found)} valid alternatives")
        logger.info(f"Minimal active set size: {minimal_active_set_size}")
        logger.info(f"Max NU sum achieved: {max_nu_sum_found:.1f}")
        logger.info(f"Parameter min_plus_p: {min_plus_p}")
        if min_plus_p > 0:
            logger.info(
                f"Allowed active set sizes: {minimal_active_set_size} to {minimal_active_set_size + min_plus_p}"
            )

    logger.info(
        f"Enumeration termination_reason: {termination_reason}"
        + (f" (solver status: {last_terminating_status})"
           if last_terminating_status and last_terminating_status != "infeasible"
           else "")
    )

    return {
        "valid_alternatives": solutions_found,
        "invalid_candidates": invalid_solutions,
        "termination_reason": termination_reason,
        "last_terminating_status": last_terminating_status,
    }
