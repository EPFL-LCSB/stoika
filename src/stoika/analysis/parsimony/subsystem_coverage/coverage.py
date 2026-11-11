"""Maximum in-subsystem reaction coverage (Stage-2 binary objective).

``solve_subsystem_coverage`` computes ``S_max`` — the maximum number of
reactions belonging to a target subsystem that can be simultaneously *active*
under the cardinality lock ``Σ NU = z*``. It minimises ``Σ_{r ∈ in_subsystem}
NU_r`` (inactive count) over the use-binaries and reports the active count
``S_max = |in_subsystem| − min_inactive``.

This is a pure leaf: every dependency (the problem builder, the cardinality
witness/lock, the warm-start callback, the solver config) is passed in, so this
module imports nothing from ``reaction_activity`` and the parsimony layering
stays one-directional.
"""
from __future__ import annotations

import logging
from typing import TYPE_CHECKING, Any, Callable

from stoika.optim import OptimizationConstraint, OptimizationObjective

if TYPE_CHECKING:
    from stoika.core import BaseMetabolicModel
    from stoika.core.thermo_model import ThermoModel
    from stoika.solvers import SolverInterface

logger = logging.getLogger(__name__)


def solve_subsystem_coverage(
    thermo_model: "ThermoModel | BaseMetabolicModel",
    *,
    builder: Any,
    witness: list,
    cardinality_lock_expr: dict[str, float],
    z_star: float,
    in_subsystem_in_scan: list[str],
    solver_config: Any,
    solver_prototype: "SolverInterface",
    stage1_primals: dict | None,
    apply_mipstart: Callable[[Any, dict | None], int],
    certified: bool,
) -> tuple[int, dict | None]:
    """Stage 2: maximum in-subsystem active-reaction count ``S_max`` at z* lock.

    Returns ``(s_max, stage2_primals)``; ``stage2_primals`` is the Stage-2
    primal dict on success (for warm-starting Stage 3), else ``None``.

    ``apply_mipstart(solver, primals) -> int`` warm-starts ``solver`` from
    ``primals`` (threaded in so this module need not import the caller's
    helper — keeps the parsimony layer acyclic).
    """
    s_max: int = 0
    stage2_primals: dict | None = None

    if not in_subsystem_in_scan:
        logger.info(
            "[k-best] Stage 2: skipped — no in-subsystem reactions "
            "in scan objective (task hint mapped to 0 reactions). "
            "S_max=0; no in-subsystem hard constraint added.",
        )
        return s_max, stage2_primals

    stage2 = builder.build_tfba_problem(thermo_model)
    stage2.constraints.extend(witness)
    # Lock cardinality at z* (exact equality, Patch 1: Σ NU = z*).
    stage2.constraints.add(
        OptimizationConstraint(
            name="MT_LUMP_CARDINALITY_LOCK_STAGE2",
            expression=dict(cardinality_lock_expr),
            lb=float(z_star),
            ub=float(z_star),
        )
    )
    # Objective: min Σ NU_r over in_subsystem reactions only
    # (equivalently: max in-subsystem active count).
    stage2_obj: dict[str, float] = {}
    for rxn_id in in_subsystem_in_scan:
        try:
            rxn = thermo_model.reactions.get_by_id(rxn_id)
        except KeyError:
            continue
        stage2_obj[rxn.not_use_variable_name] = 1.0
    stage2.objective = OptimizationObjective(
        expression=stage2_obj, direction="min",
    )
    # Stage 2 cutoff: the MIN objective's worst case is |in_subsystem| (every
    # in-subsystem reaction inactive ⇒ S_max=0); Cutoff = |in_subsystem| − 0.5
    # means "only solutions with ≥1 in-subsystem reaction active". Gurobi
    # prunes by this bound and returns "cutoff" fast when S_max=0 is the only
    # possibility (the correct biological conclusion). For tasks where some
    # in-subsystem reactions can be active, the Cutoff is below the achievable
    # optimum and has no effect.
    stage2_cfg = solver_config.model_copy(deep=True)
    stage2_cfg.solver_specific_params.setdefault("gurobi", {})
    stage2_cfg.solver_specific_params["gurobi"]["Cutoff"] = (
        float(len(in_subsystem_in_scan)) - 0.5
    )
    solver2 = type(solver_prototype)()
    solver2.build_problem_from_abstract(stage2, config=stage2_cfg)
    # Warm-start with Stage 1's full primal solution.
    n_mipstart = apply_mipstart(solver2, stage1_primals)
    logger.info(
        "[k-best] Stage 2: warm-starting with Stage 1's primal "
        "solution (%d vars set as MIPStart); Gurobi Cutoff=%.1f "
        "(= n_in_subsystem - 0.5; prove S_max=0 fast when no "
        "in-subsystem reactions can be active).",
        n_mipstart, float(len(in_subsystem_in_scan)) - 0.5,
    )
    sol2 = solver2.optimize()
    if sol2.status in ("cutoff", "infeasible"):
        # SOUND S_max=0 proof: Stage 1 already proved the cardinality lock is
        # feasible, so a "cutoff"/"infeasible" here means the Cutoff pruned
        # every solution ⇒ no feasible point at z* activates ≥1 in-subsystem
        # reaction ⇒ S_max=0. (Gurobi presolve may fold Cutoff into the model
        # and report "infeasible" — same conclusion, treated identically.)
        logger.info(
            "[k-best] Stage 2: Gurobi proved no solution with "
            "≥ 1 in-subsystem reaction active under the exact "
            "cardinality lock (status=%s); S_max=0 (no in-subsystem "
            "lock added to Stage 3/4).",
            sol2.status,
        )
        s_max = 0
    elif certified and sol2.status not in ("optimal",):
        # Certified mode: a non-optimal, non-cutoff Stage 2 leaves S_max
        # uncertified — refuse to silently default to 0.
        msg = (
            f"[k-best] Stage 2 (max in-subsystem) status={sol2.status!r} "
            f"is not a certified S_max (certified mode). Cannot define "
            f"the exact in-subsystem lock for G."
        )
        raise RuntimeError(msg)
    elif sol2.status not in ("optimal", "suboptimal"):
        logger.warning(
            "[k-best] Stage 2 (max in-subsystem) status=%s; "
            "falling back to S_max=0 (no in-subsystem lock). "
            "[legacy/non-certified mode]",
            sol2.status,
        )
        s_max = 0
    else:
        # objective_value = min number of in-subsystem reactions with NU=1
        # (inactive). So in-subsystem ACTIVE count = |in_subsystem| − obj.
        n_in_sub = len(in_subsystem_in_scan)
        n_in_sub_inactive_min = int(round(float(sol2.objective_value or 0.0)))
        s_max = n_in_sub - n_in_sub_inactive_min
        stage2_primals = dict(sol2.primals)
        logger.info(
            "[k-best] Stage 2: at z*=%d, max in-subsystem "
            "active count S_max=%d / %d (= %.1f%% of in-subsystem "
            "scan-objective reactions are active in the optimal "
            "biology-canonical solution).",
            z_star, s_max, n_in_sub,
            100 * s_max / max(n_in_sub, 1),
        )
    return s_max, stage2_primals


__all__ = ["solve_subsystem_coverage"]
