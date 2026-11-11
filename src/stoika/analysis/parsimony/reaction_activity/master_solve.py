# File: src/stoika/analysis/reaction_activity/master_solve.py
"""
Master parsimony MILP solver.

Provides ``solve_master_z_star`` — the entry point used by every backbone
identification strategy. Computes:

- ``z*`` : the maximum number of inactive reactions (max Σ NU) over the
  thermodynamically-feasible flux space, with biomass / yield gates and
  any extra constraints already baked into the model.
- ``v*`` : the witness solution (NU pattern across the objective reactions).
- ``master_problem`` : the AbstractOptimizationProblem ready for downstream
  reuse (cardinality constraint will be added by enumeration strategies).

The function is deliberately minimal — it does not run the per-reaction
probe loop or any enumeration. Those are downstream concerns.
"""

from __future__ import annotations

from dataclasses import dataclass
import logging
import math
import time
from typing import TYPE_CHECKING

from stoika.solvers.config import DEFAULT_MILP_CONFIG

from .alternative_states import (
    DEFAULT_ACTIVITY_WITNESS_EPSILON,
    create_activity_witness_constraints,
)
from .utils import decode_nu_solution
from .validation import (
    DEFAULT_BINARY_VAR_TOLERANCE,
    DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
    DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
    validate_solution_feasibility,
)

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel
    from stoika.optim import AbstractOptimizationProblem
    from stoika.solvers import SolverConfig, SolverInterface

logger = logging.getLogger(__name__)


@dataclass
class MasterSolveResult:
    """Outcome of the master parsimony solve.

    Attributes
    ----------
    z_star : int
        Optimal Σ NU (number of inactive reactions in the parsimony optimum).
        Stored as ``int`` after integrality check; raw float available via
        ``z_star_raw``.
    z_star_raw : float
        Raw objective value returned by the solver, before integrality
        rounding. Diagnostic only.
    witness_nu : dict[str, int]
        NU value (0 or 1) per reaction in ``objective_reaction_ids``.
    master_problem : AbstractOptimizationProblem
        The witness-equipped master problem, ready for re-use by enumeration
        strategies. The cardinality constraint Σ NU = z* is **not** added
        here; downstream callers add it as needed.
    wall_time_sec : float
        Wall time of the master solve only.
    n_witness_constraints : int
        Number of Big-M activity-witness constraints emitted.
    objective_reaction_ids : list[str]
        Reactions that participated in the Σ NU objective (echoed back for
        downstream consumers).
    """

    z_star: int
    z_star_raw: float
    witness_nu: dict[str, int]
    master_problem: "AbstractOptimizationProblem"
    wall_time_sec: float
    n_witness_constraints: int
    objective_reaction_ids: list[str]


def solve_master_z_star(
    thermo_model: "ThermoModel",
    objective_reaction_ids: list[str],
    solver_prototype: "SolverInterface",
    *,
    base_problem: "AbstractOptimizationProblem | None" = None,
    solver_config: "SolverConfig | None" = None,
    activity_witness_epsilon: float = DEFAULT_ACTIVITY_WITNESS_EPSILON,
    add_witness_layer: bool = True,
    integrality_tolerance: float = 1e-6,
    validate: bool = True,
) -> MasterSolveResult:
    """Solve the master parsimony MILP: ``max Σ NU``.

    Builds a TFBA problem (or copies one supplied via ``base_problem``),
    optionally attaches the Big-M activity-witness layer, and solves
    ``max Σ NU`` over ``objective_reaction_ids``. Returns ``z*``, the
    witness NU pattern, and the master problem for downstream reuse.

    Parameters
    ----------
    thermo_model : ThermoModel
        The thermodynamic model. Must have thermo data prepared.
    objective_reaction_ids : list[str]
        Reactions whose ``NU`` variables enter the parsimony objective.
        Typically the output of
        :func:`preprocess_for_enumeration` (i.e., the reduced scan pool
        after FVA strict-sign + topology preprocessing).
    solver_prototype : SolverInterface
        A solver instance whose concrete type is reused (Gurobi, CPLEX,
        ...). The instance itself is not mutated.
    base_problem : AbstractOptimizationProblem, optional
        Pre-built TFBA problem to copy. When ``None`` (default), a fresh
        TFBA problem is built from ``thermo_model``.
    solver_config : SolverConfig, optional
        MILP solver config. When ``None``, ``DEFAULT_MILP_CONFIG`` is used.
        For the Σ-binary witness master, prefer ``BINARY_MILP_CONFIG``
        (= ``DEFAULT_MILP_CONFIG`` + ``MIPGapAbs=0.99``); both canonical
        configs set ``NumericFocus``/``IntegralityFocus`` correctly.
    activity_witness_epsilon : float, default 1e-8
        Witness coefficient. Forwarded to
        :func:`create_activity_witness_constraints`.
    add_witness_layer : bool, default True
        If ``False``, skip the witness layer entirely (lean relaxation).
        Use only with the lean+Phase-1.5 validation pipeline.
    integrality_tolerance : float, default 1e-6
        Acceptance window for rounding the raw objective value to
        ``int``. Set tighter than ``MIPGap`` (1e-6) so we fail early on
        ambiguous solves rather than propagating an unreliable z*.
    validate : bool, default True
        Run :func:`validate_solution_feasibility` on the witness. Halts
        the solve with ``RuntimeError`` if validation fails.

    Returns
    -------
    MasterSolveResult

    Raises
    ------
    RuntimeError
        If the master solve does not return ``optimal``/``suboptimal``,
        if the objective is not within ``integrality_tolerance`` of an
        integer, or if witness validation fails.
    IncompletePrimalsError
        If the returned solution is missing the NU primal for any
        objective reaction. A subclass of ``RuntimeError``; surfaces a
        truncated/anomalous incumbent at the source rather than seeding
        downstream enumeration with a phantom-active reaction.
    """
    from stoika.optim import OptimizationObjective, ProblemBuilder

    start = time.time()

    # 1. Build (or copy) the base TFBA problem.
    if base_problem is None:
        builder = ProblemBuilder()
        master_problem = builder.build_tfba_problem(thermo_model)
    else:
        master_problem = base_problem.copy()

    # 2. Attach the activity-witness Big-M layer (default).
    n_witness_constraints = 0
    if add_witness_layer:
        witness = create_activity_witness_constraints(
            thermo_model,
            objective_reaction_ids,
            activity_witness_epsilon=activity_witness_epsilon,
        )
        master_problem.constraints.extend(witness)
        n_witness_constraints = len(witness)
        logger.info(
            "[master] Added %d Big-M activity-witness constraints (ε=%g).",
            n_witness_constraints,
            activity_witness_epsilon,
        )
    else:
        logger.info("[master] add_witness_layer=False — solving the lean relaxation.")

    # 3. Build the parsimony objective: max Σ NU over objective reactions.
    #    Build the reaction → NU-variable-name map once and reuse it for both
    #    the objective and the witness decode (step 6), so the two can never
    #    drift over which reactions they cover.
    nu_var_name: dict[str, str] = {}
    for rxn_id in objective_reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
        except KeyError:
            logger.warning("[master] Reaction '%s' not found; skipping.", rxn_id)
            continue
        nu_var_name[rxn_id] = rxn.not_use_variable_name

    if not nu_var_name:
        msg = "No NU variables in the objective — nothing to maximize."
        raise RuntimeError(msg)

    master_problem.objective = OptimizationObjective(
        expression={nname: 1.0 for nname in nu_var_name.values()},
        direction="max",
    )

    # 4. Solve.
    active_cfg = solver_config or DEFAULT_MILP_CONFIG
    solver = type(solver_prototype)()
    solver.build_problem_from_abstract(master_problem, config=active_cfg)
    sol = solver.optimize()

    if sol.status not in ("optimal", "suboptimal", "objective_limit"):
        msg = (
            f"[master] Master solve did not reach optimality "
            f"(status={sol.status!r}). Refusing to propagate an unreliable z*."
        )
        raise RuntimeError(msg)
    if sol.objective_value is None:
        msg = "[master] Master solve returned no objective value."
        raise RuntimeError(msg)

    z_star_raw = float(sol.objective_value)
    z_star_rounded = round(z_star_raw)
    if abs(z_star_raw - z_star_rounded) > integrality_tolerance:
        msg = (
            f"[master] Raw z* = {z_star_raw} is not within "
            f"integrality_tolerance={integrality_tolerance} of an integer "
            f"(distance={abs(z_star_raw - z_star_rounded):.3e}). Refusing to "
            f"propagate. Tighten the solver's MIPGap or investigate the model."
        )
        raise RuntimeError(msg)
    z_star = int(z_star_rounded)

    # 5. Validate witness feasibility (default).
    if validate:
        is_valid, violations = validate_solution_feasibility(
            sol,
            master_problem,
            thermo_model,
            DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
            DEFAULT_BINARY_VAR_TOLERANCE,
            DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
        )
        if not is_valid:
            sample = violations[:5]
            msg = (
                f"[master] Witness solution failed validation with "
                f"{len(violations)} violation(s). First few: {sample}"
            )
            raise RuntimeError(msg)

    # 6. Extract the witness NU pattern via the shared strict decoder.
    #    The status / objective-value checks above guarantee a real
    #    incumbent, so every NU primal should be present. If any is missing
    #    we REFUSE (IncompletePrimalsError) rather than silently defaulting
    #    it to 0 (active): a missing value masquerading as "active" would
    #    seed downstream enumeration (e.g. maxflip, which itself requires a
    #    complete witness) with a phantom-active reaction. Rounding is at
    #    0.5 (IntFeasTol = 1e-9 ⇒ binaries are crisply ~0 or ~1).
    witness_nu = decode_nu_solution(sol, nu_var_name, require_complete=True)

    wall = time.time() - start
    logger.info(
        "[master] z* = %d (raw %.9g) over %d objective reactions "
        "(witness validated=%s, %.2fs).",
        z_star,
        z_star_raw,
        len(witness_nu),
        validate,
        wall,
    )

    return MasterSolveResult(
        z_star=z_star,
        z_star_raw=z_star_raw,
        witness_nu=witness_nu,
        master_problem=master_problem,
        wall_time_sec=wall,
        n_witness_constraints=n_witness_constraints,
        objective_reaction_ids=list(objective_reaction_ids),
    )
