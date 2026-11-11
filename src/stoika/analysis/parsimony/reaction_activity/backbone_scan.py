# File: src/stoika/analysis/reaction_activity/backbone_scan.py
"""
Backbone Scan Analysis
======================

Implements backbone analysis using OR general constraints for efficient
core detection of always-active and always-inactive reactions.

The backbone scan identifies:
- Always-active reactions (Core₀): reactions that must be active (NU=0) in all optimal solutions
- Always-inactive reactions (Core₁): reactions that must be inactive (NU=1) in all optimal solutions

This implementation uses OR general constraints (Gurobi 12.0+) for efficient
core breaking, with automatic fallback to linear constraints for compatibility.

Key Functions
-------------
persistent_variable_backbone_scan
    Main entry point for two-run backbone analysis over the optimal set

Algorithm Overview
------------------
The method performs two runs:

Run A (Core₁ → always inactive):
1. Start with witness solution, identify Core₁ = {reactions with NU=1}
2. Add OR constraint: at least one NU in Core₁ must be 0
3. Solve existence pass (BestObjStop = T)
4. If feasible in optimal set → shrink Core₁, repeat
5. If infeasible → Core₁ is truly always-inactive

Run B (Core₀ → always active):
1. Start with witness solution, identify Core₀ = {reactions with NU=0}
2. Add OR constraint: at least one NU in Core₀ must be 1
3. Solve existence pass
4. If feasible → shrink Core₀, repeat
5. If infeasible → Core₀ is truly always-active

Notes
-----
Uses feasibility proofs at optimal parsimony level Z* to rigorously classify
reactions. More efficient than traditional backbone for large models when
combined with OR constraints.

"""

from __future__ import annotations

from collections.abc import Callable
import logging
import sys
from threading import Event
import time
from typing import TYPE_CHECKING, Any

from stoika.solvers.config import DEFAULT_MILP_CONFIG
from stoika.utils.emission_guard import report_emission_failure

from .alternative_states import create_activity_witness_constraints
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

# Only add handler if none exists
if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    formatter = logging.Formatter("[%(asctime)s] %(name)s - %(levelname)s: %(message)s")
    handler.setFormatter(formatter)
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False


# ============================================================================
# Helper Functions for Backbone Analysis
# ============================================================================


def _ensure_bin_var(m, name):
    """
    Return existing binary var by name or create it (Gurobi native).

    Parameters
    ----------
    m : gurobipy.Model
        Gurobi model
    name : str
        Variable name

    Returns
    -------
    gurobipy.Var or None
        Binary variable or None if not Gurobi

    """
    try:
        import gurobipy as gp
    except Exception:
        return None
    v = m.getVarByName(name)
    if v is None:
        v = m.addVar(vtype=gp.GRB.BINARY, name=name)
    elif v.VType != gp.GRB.BINARY:
        v.VType = gp.GRB.BINARY
    return v


def _add_or_equals_one(m, vars_list, base_name):
    """
    Add res == OR(vars_list); then force res == 1.

    Parameters
    ----------
    m : gurobipy.Model
        Gurobi model
    vars_list : list
        List of binary variables
    base_name : str
        Base name for generated constraints

    Returns
    -------
    tuple
        (res_name, or_name, force1_name)

    """
    res_name = f"{base_name}_res"
    or_name = f"{base_name}_or"
    force1 = f"{base_name}_force1"
    res = _ensure_bin_var(m, res_name)
    m.addGenConstrOr(res, vars_list, or_name)
    m.addConstr(res == 1, name=force1)
    m.update()
    return res_name, or_name, force1


def _add_core1_break_or(
    scan_slv, core: set[str], nu_var_by_rxn: dict, cut_seq: int
) -> str | None:
    """
    Enforce: OR(1 - NU_i for i in core) == 1 (at least one NU_i == 0).

    Uses auxiliary binaries y_i = 1 - NU_i. Falls back to linear cut if not Gurobi.

    Parameters
    ----------
    scan_slv : SolverInterface
        Solver interface
    core : set[str]
        Set of reaction IDs in core
    nu_var_by_rxn : dict[str, str]
        Mapping from reaction ID to NU variable name
    cut_seq : int
        Sequence number for unique naming

    Returns
    -------
    str or None
        Name of added constraint

    """
    if not core:
        return None

    m = getattr(scan_slv, "_solver_problem", None)
    if m is None:
        # Fallback to linear: sum(NU_i) <= |core| - 1
        cname = f"core1_cut_{len(core)}_{cut_seq}"
        expr = {nu_var_by_rxn[r]: 1.0 for r in core}
        rhs = len(core) - 1.0
        scan_slv.add_constraint(
            name=cname,
            expression_map=expr,
            lb=-float("inf"),
            ub=rhs,
            update_problem=True,
        )
        return cname

    try:
        y_vars = []
        for rid in core:
            x = m.getVarByName(nu_var_by_rxn[rid])
            if x is None:
                continue
            _ensure_bin_var(m, x.VarName)
            y = _ensure_bin_var(m, f"Y_not_{x.VarName}")
            m.addConstr(y + x == 1, name=f"defY_{x.VarName}_{cut_seq}")
            y_vars.append(y)

        if not y_vars:
            m.update()
            return None

        base = f"core1_or_{len(core)}_{cut_seq}"
        _add_or_equals_one(m, y_vars, base)
        return base

    except Exception as exc:  # noqa: BLE001 - reported, then a weaker cut is used
        # Fallback to linear. This is a REAL fallback, not a cosmetic one: the
        # OR encoding forbids the exact core, the linear cut only forbids all
        # |core| reactions being on together, so the search space they exclude
        # is not the same. A caller looking at an enumeration that quietly took
        # this branch is looking at a different set of cuts than it asked for.
        report_emission_failure(
            "addConstr", f"core1_or_{len(core)}_{cut_seq}", exc,
            context="core-1 OR cut; falling back to the weaker linear cut",
            log=logger,
        )
        cname = f"core1_cut_{len(core)}_{cut_seq}"
        expr = {nu_var_by_rxn[r]: 1.0 for r in core}
        rhs = len(core) - 1.0
        scan_slv.add_constraint(
            name=cname,
            expression_map=expr,
            lb=-float("inf"),
            ub=rhs,
            update_problem=True,
        )
        return cname


def _add_core0_break_or(
    scan_slv, core: set[str], nu_var_by_rxn: dict, cut_seq: int
) -> str | None:
    """
    Enforce: OR(NU_i for i in core) == 1 (at least one NU_i == 1).

    Falls back to linear sum(NU_i) >= 1 if not Gurobi.

    Parameters
    ----------
    scan_slv : SolverInterface
        Solver interface
    core : set[str]
        Set of reaction IDs in core
    nu_var_by_rxn : dict[str, str]
        Mapping from reaction ID to NU variable name
    cut_seq : int
        Sequence number for unique naming

    Returns
    -------
    str or None
        Name of added constraint

    """
    if not core:
        return None

    m = getattr(scan_slv, "_solver_problem", None)
    if m is None:
        # Fallback to linear: sum(NU_i) >= 1
        cname = f"core0_cut_{len(core)}_{cut_seq}"
        expr = {nu_var_by_rxn[r]: 1.0 for r in core}
        scan_slv.add_constraint(
            name=cname,
            expression_map=expr,
            lb=1.0,
            ub=float("inf"),
            update_problem=True,
        )
        return cname

    try:
        xs = []
        for rid in core:
            x = m.getVarByName(nu_var_by_rxn[rid])
            if x is None:
                continue
            _ensure_bin_var(m, x.VarName)
            xs.append(x)

        if not xs:
            m.update()
            return None

        base = f"core0_or_{len(core)}_{cut_seq}"
        _add_or_equals_one(m, xs, base)
        return base

    except Exception:
        # Fallback to linear
        cname = f"core0_cut_{len(core)}_{cut_seq}"
        expr = {nu_var_by_rxn[r]: 1.0 for r in core}
        scan_slv.add_constraint(
            name=cname,
            expression_map=expr,
            lb=1.0,
            ub=float("inf"),
            update_problem=True,
        )
        return cname


def _best_bound_max_safe(solver_obj, sol_obj) -> float | None:
    """
    For MAX: prefer Gurobi ObjBound/ObjBoundC; else interface best_bound.

    Parameters
    ----------
    solver_obj : SolverInterface
        Solver interface
    sol_obj : Solution
        Solution object

    Returns
    -------
    float or None
        Best bound (upper bound for MAX)

    """
    try:
        grb = getattr(solver_obj, "_solver_problem", None)
        if grb is not None:
            if hasattr(grb, "ObjBound"):
                return float(grb.ObjBound)
            if hasattr(grb, "ObjBoundC"):
                return float(grb.ObjBoundC)
    except Exception:
        pass

    try:
        bb = getattr(sol_obj, "best_bound", None)
        if bb is not None:
            return float(bb)
    except Exception:
        pass

    try:
        if hasattr(solver_obj, "get_best_bound"):
            return float(solver_obj.get_best_bound())
    except Exception:
        pass

    return None


def _read_bits_from_solution_obj(
    sol_obj, rid_list: list[str], nu_var_by_rxn: dict
) -> dict[str, int]:
    """
    Read binary NU values from solution.

    Parameters
    ----------
    sol_obj : Solution
        Solution object
    rid_list : list[str]
        List of reaction IDs
    nu_var_by_rxn : dict[str, str]
        Mapping from reaction ID to NU variable name

    Returns
    -------
    dict[str, int]
        Binary NU values (0 or 1) for each reaction

    """
    primals = getattr(sol_obj, "primals", {}) or {}
    out = {}
    for rid in rid_list:
        vname = nu_var_by_rxn.get(rid)
        if not vname:
            continue
        val = primals.get(vname)
        if val is None:
            continue
        out[rid] = 1 if float(val) > 0.5 else 0
    return out


def _add_nogood(slv, bits: dict[str, int], nu_var_by_rxn: dict, name: str) -> str:
    """
    Permanent no-good forbidding the full binary pattern 'bits'.

    Parameters
    ----------
    slv : SolverInterface
        Solver interface
    bits : dict[str, int]
        Binary pattern to exclude
    nu_var_by_rxn : dict[str, str]
        Mapping from reaction ID to NU variable name
    name : str
        Constraint name

    Returns
    -------
    str
        Name of added constraint

    """
    ones = [rid for rid, v in bits.items() if v == 1]
    zeros = [rid for rid, v in bits.items() if v == 0]
    expr = {}
    for rid in zeros:
        expr[nu_var_by_rxn[rid]] = expr.get(nu_var_by_rxn[rid], 0.0) + 1.0
    for rid in ones:
        expr[nu_var_by_rxn[rid]] = expr.get(nu_var_by_rxn[rid], 0.0) - 1.0
    rhs = 1.0 - len(ones)
    slv.add_constraint(
        name=name,
        expression_map=expr,
        lb=rhs,
        ub=float("inf"),
        update_problem=True,
    )
    return name


def _pattern_key(bits: dict[str, int], objective_reaction_ids: list[str]) -> str:
    """
    Create a unique string key for a binary pattern.

    Parameters
    ----------
    bits : dict[str, int]
        Binary pattern
    objective_reaction_ids : list[str]
        Ordered list of reaction IDs

    Returns
    -------
    str
        Binary string representation

    """
    return "".join("1" if bits.get(r, 0) == 1 else "0" for r in objective_reaction_ids)


# ============================================================================
# Main Backbone Scan Function
# ============================================================================


def persistent_variable_backbone_scan(
    thermo_model: ThermoModel,
    objective_reaction_ids: list[str],
    solver_prototype: SolverInterface,
    base_problem: AbstractOptimizationProblem | None = None,
    solver_config: SolverConfig | None = None,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
    cancellation_event: Event | None = None,
    cardinality_optimality_gap: int = 0,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], float]:
    """
    Two-run backbone analysis over the optimal set using OR constraints.

    Performs rigorous classification of reactions into:
    - Always-active (Core₀): NU=0 in all optimal solutions
    - Always-inactive (Core₁): NU=1 in all optimal solutions
    - Optional: can be either active or inactive

    The method uses OR general constraints (Gurobi 12.0+) for efficient
    core breaking, with automatic fallback to linear constraints.

    Parameters
    ----------
    thermo_model : ThermoModel
        The thermodynamic metabolic model
    objective_reaction_ids : list[str]
        Reaction IDs to analyze
    solver_prototype : SolverInterface
        Solver interface instance
    base_problem : AbstractOptimizationProblem, optional
        Base TFBA problem (if None, builds from scratch)
    solver_config : SolverConfig, optional
        Solver configuration (default: DEFAULT_MILP_CONFIG)
    progress_callback : callable, optional
        Progress callback: callback(progress_state: dict)
    cancellation_event : Event, optional
        Event to signal cancellation
    cardinality_optimality_gap : int, optional
        Allowed deviation from optimal parsimony (default: 0)

    Returns
    -------
    final_always_present : dict[str, dict]
        Always-active reactions
    final_always_absent : dict[str, dict]
        Always-inactive reactions
    final_optional : dict[str, dict]
        Optional reactions
    z_star : float
        Optimal parsimony value

    Examples
    --------
    >>> from stoika.analysis.parsimony.reaction_activity import (
    ...     persistent_variable_backbone_scan,
    ... )
    >>>
    >>> always_present, always_absent, optional, z_star = (
    ...     persistent_variable_backbone_scan(
    ...         thermo_model=model,
    ...         objective_reaction_ids=reaction_ids,
    ...         solver_prototype=solver,
    ...         cardinality_optimality_gap=0,
    ...     )
    ... )
    >>>
    >>> print(f"Always active: {len(always_present)}")
    >>> print(f"Always inactive: {len(always_absent)}")
    >>> print(f"Optional: {len(optional)}")

    Notes
    -----
    This method is more efficient than traditional backbone analysis when
    using Gurobi 12.0+ with OR general constraints. For other solvers or
    older Gurobi versions, it automatically falls back to linear constraints.

    The algorithm maintains accumulated no-good cuts to prevent rediscovering
    previously seen solutions, ensuring systematic exploration of the solution space.

    """
    from stoika.optim import (
        OptimizationObjective,
        ProblemBuilder,
    )

    # Progress tracking
    progress = {
        "phase": "init",
        "current_operation": "Preparing backbone scan",
        "start_time": time.time(),
        "overall_progress": 0.0,
    }

    def _emit(op=None, frac=None):
        if op:
            progress["current_operation"] = op
        if frac is not None:
            progress["overall_progress"] = max(0.0, min(1.0, frac))
        if progress_callback:
            try:
                progress_callback(progress.copy())
            except TypeError:
                progress_callback(progress["overall_progress"])

    _emit("Building base problem...")

    # Build or copy model
    if base_problem is None:
        builder = ProblemBuilder()
        master_problem = builder.build_tfba_problem(thermo_model)
    else:
        master_problem = base_problem.copy()

    # Add activity-witness Big-M constraints (structural-zero on FU/BU)
    new_witness = create_activity_witness_constraints(
        thermo_model, objective_reaction_ids
    )
    master_problem.constraints.extend(new_witness)

    # Objective: MAX ΣNU over targets
    nu_var_by_rxn: dict[str, str] = {}
    primary_obj_expr: dict[str, float] = {}
    for rid in objective_reaction_ids:
        try:
            rxn = thermo_model.reactions.get_by_id(rid)
            vname = rxn.not_use_variable_name
            nu_var_by_rxn[rid] = vname
            primary_obj_expr[vname] = 1.0
        except KeyError:
            logger.warning("Reaction '%s' not found for NU objective (skipping).", rid)

    master_problem.objective = OptimizationObjective(
        expression=primary_obj_expr, direction="max"
    )

    # Solve for z_star
    solver = type(solver_prototype)()
    active_cfg = solver_config or DEFAULT_MILP_CONFIG
    solver.build_problem_from_abstract(master_problem, config=active_cfg)

    _emit("Solving MAX ΣNU for Z*...")
    sol0 = solver.optimize()

    if (
        sol0.status not in ("optimal", "suboptimal", "objective_limit")
        or sol0.objective_value is None
    ):
        raise RuntimeError(
            f"Backbone: primary MAX ΣNU failed with status '{sol0.status}'."
        )

    ok, _ = validate_solution_feasibility(
        sol0,
        master_problem,
        thermo_model,
        DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE,
        DEFAULT_BINARY_VAR_TOLERANCE,
        DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD,
    )
    if not ok:
        raise RuntimeError("Backbone: primary solution did not pass validation.")

    z_star = float(sol0.objective_value)
    T = z_star - float(cardinality_optimality_gap)
    tol = 1e-6
    logger.info("[BACKBONE] z* = %.6f, T = z* - gap = %.6f", z_star, T)

    # Witness NU pattern
    witness_bits: dict[str, int] = {}
    for rid in objective_reaction_ids:
        vname = nu_var_by_rxn.get(rid)
        if not vname:
            continue
        val = sol0.primals.get(vname, 0.0)
        witness_bits[rid] = 1 if val > 0.5 else 0

    # Helper constants/functions
    # "time_limit_feasible" = TimeLimit hit AND SolCount > 0 (per the 2026-05-13
    # gurobi_interface.py relabel — see analysis/utils.py:31-37). The bare
    # "time_limit" now denotes TimeLimit with no incumbent and is *not* a
    # success status.
    SUCCESS = (
        "optimal",
        "feasible",
        "suboptimal",
        "time_limit_feasible",
        "objective_limit",
    )
    cut_seq = 0

    def _uniq(prefix: str) -> str:
        nonlocal cut_seq
        cut_seq += 1
        return f"{prefix}_{cut_seq}"

    # --- HELPER TO BUILD/RESET SOLVER ---
    def _build_scan_solver(problem_def, obj_expr, min_obj_val, initial_ws):
        """Create a fresh solver instance for a scan phase."""
        slv = type(solver_prototype)()
        slv.build_problem_from_abstract(problem_def, config=active_cfg)
        try:
            slv.set_threads(1)
            slv.set_parameter("LogToConsole", 0)
            slv.set_parameter("BestObjStop", min_obj_val)
            slv.set_parameter("Cutoff", -1)
            slv.set_objective_from_dict(obj_expr, direction="max")
            # Apply warm start if compatible
            ws_map = {
                nu_var_by_rxn[r]: float(v)
                for r, v in initial_ws.items()
                if r in nu_var_by_rxn
            }
            slv.set_warm_start(ws_map)
        except Exception:
            pass
        return slv

    # ========================================================================
    # Run A: Core₁ → always inactive (NU=1)
    # ========================================================================
    _emit("Run A: always-inactive (Core₁)...", frac=0.1)

    # 1. Initialize Solver for Run A (Fresh)
    scan_solver_A = _build_scan_solver(
        master_problem, primary_obj_expr, T, witness_bits
    )

    # 2. Add witness no-good to prevent immediate return of start point
    _add_nogood(scan_solver_A, witness_bits, nu_var_by_rxn, _uniq("nogood_witness_A"))

    seen_patterns_A: set[str] = set()
    seen_patterns_A.add(_pattern_key(witness_bits, objective_reaction_ids))

    core1: set[str] = {rid for rid, v in witness_bits.items() if v == 1}
    always_inactive: set[str] = set()

    if core1:
        _add_core1_break_or(scan_solver_A, core1, nu_var_by_rxn, cut_seq)

    while core1 and not (cancellation_event and cancellation_event.is_set()):
        # Existence pass
        solA = scan_solver_A.optimize()
        stA = (getattr(solA, "status", "") or "").lower()
        incA = getattr(solA, "objective_value", None)
        # Note: best_bound check requires care if solver doesn't provide it reliably

        feasible_in_optset = (
            (incA is not None) and (incA >= T - tol) and (stA in SUCCESS)
        )

        if not feasible_in_optset:
            # Proof pass (Try harder with cutoff)
            try:
                scan_solver_A.set_parameter("Cutoff", T)
            except Exception:
                pass

            solAp = scan_solver_A.optimize()
            stAp = (getattr(solAp, "status", "") or "").lower()
            incAp = getattr(solAp, "objective_value", None)
            bbAp = _best_bound_max_safe(scan_solver_A, solAp)

            # Reset cutoff
            try:
                scan_solver_A.set_parameter("Cutoff", -1)
            except Exception:
                pass

            if (
                stAp in ("infeasible", "infeasible_or_unbounded", "cutoff")
                or (stAp == "optimal" and (incAp is None or incAp < T - tol))
                or (bbAp is not None and bbAp < T - tol)
            ):
                # Core1 cannot be broken within the optimal set → always inactive
                always_inactive.update(core1)
                logger.info(
                    "[BACKBONE][Run A] Core1 proven always-inactive: %d reactions",
                    len(core1),
                )
                break
        else:
            # New optimal-set solution; add nogood and shrink Core1
            new_bits = _read_bits_from_solution_obj(
                solA, objective_reaction_ids, nu_var_by_rxn
            )
            if new_bits:
                key = _pattern_key(new_bits, objective_reaction_ids)
                if key not in seen_patterns_A:
                    _add_nogood(
                        scan_solver_A, new_bits, nu_var_by_rxn, _uniq("nogood_A")
                    )
                    seen_patterns_A.add(key)

                ones = {rid for rid, b in new_bits.items() if b == 1}
                new_core1 = core1 & ones

                if new_core1 != core1:
                    core1 = new_core1
                    if core1:
                        _add_core1_break_or(
                            scan_solver_A, core1, nu_var_by_rxn, cut_seq
                        )
                        logger.debug(
                            "[BACKBONE][Run A] Core1 shrunk to %d reactions", len(core1)
                        )
                else:
                    logger.warning(
                        "[BACKBONE][Run A] Core1 did not shrink; aborting to avoid cycling."
                    )
                    break
            else:
                subset = dict.fromkeys(core1, 1)
                _add_nogood(
                    scan_solver_A, subset, nu_var_by_rxn, _uniq("nogood_A_partial")
                )

    # ========================================================================
    # Run B: Core₀ → always active (NU=0)
    # ========================================================================
    _emit("Run B: always-active (Core₀)...", frac=0.5)

    # 1. Initialize Solver for Run B (FRESH - No cuts from Run A!)
    scan_solver_B = _build_scan_solver(
        master_problem, primary_obj_expr, T, witness_bits
    )

    # 2. Add witness no-good
    _add_nogood(scan_solver_B, witness_bits, nu_var_by_rxn, _uniq("nogood_witness_B"))

    seen_patterns_B: set[str] = set()
    seen_patterns_B.add(_pattern_key(witness_bits, objective_reaction_ids))

    core0: set[str] = {rid for rid, v in witness_bits.items() if v == 0}
    always_active: set[str] = set()

    if core0:
        _add_core0_break_or(scan_solver_B, core0, nu_var_by_rxn, cut_seq)

    while core0 and not (cancellation_event and cancellation_event.is_set()):
        solB = scan_solver_B.optimize()
        stB = (getattr(solB, "status", "") or "").lower()
        incB = getattr(solB, "objective_value", None)

        feasible_in_optset = (
            (incB is not None) and (incB >= T - tol) and (stB in SUCCESS)
        )

        if not feasible_in_optset:
            try:
                scan_solver_B.set_parameter("Cutoff", T)
            except Exception:
                pass

            solBp = scan_solver_B.optimize()
            stBp = (getattr(solBp, "status", "") or "").lower()
            incBp = getattr(solBp, "objective_value", None)
            bbBp = _best_bound_max_safe(scan_solver_B, solBp)

            try:
                scan_solver_B.set_parameter("Cutoff", -1)
            except Exception:
                pass

            if (
                stBp in ("infeasible", "infeasible_or_unbounded", "cutoff")
                or (stBp == "optimal" and (incBp is None or incBp < T - tol))
                or (bbBp is not None and bbBp < T - tol)
            ):
                always_active.update(core0)
                logger.info(
                    "[BACKBONE][Run B] Core0 proven always-active: %d reactions",
                    len(core0),
                )
                break

        else:
            new_bits = _read_bits_from_solution_obj(
                solB, objective_reaction_ids, nu_var_by_rxn
            )
            if new_bits:
                key = _pattern_key(new_bits, objective_reaction_ids)
                if key not in seen_patterns_B:
                    _add_nogood(
                        scan_solver_B, new_bits, nu_var_by_rxn, _uniq("nogood_B")
                    )
                    seen_patterns_B.add(key)

                zeros = {rid for rid, b in new_bits.items() if b == 0}
                new_core0 = core0 & zeros

                if new_core0 != core0:
                    core0 = new_core0
                    if core0:
                        _add_core0_break_or(
                            scan_solver_B, core0, nu_var_by_rxn, cut_seq
                        )
                        logger.debug(
                            "[BACKBONE][Run B] Core0 shrunk to %d reactions", len(core0)
                        )
                else:
                    logger.warning(
                        "[BACKBONE][Run B] Core0 did not shrink; aborting to avoid cycling."
                    )
                    break
            else:
                subset = dict.fromkeys(core0, 0)
                _add_nogood(
                    scan_solver_B, subset, nu_var_by_rxn, _uniq("nogood_B_partial")
                )

    # Collect results
    all_set = set(objective_reaction_ids)
    always_absent_ids = set(always_inactive)  # NU==1 in all optimal-set solutions
    always_present_ids = set(always_active)  # NU==0 in all optimal-set solutions
    optional_ids = all_set - always_absent_ids - always_present_ids

    logger.info(
        "[BACKBONE] Results: always-present=%d, always-absent=%d, optional=%d",
        len(always_present_ids),
        len(always_absent_ids),
        len(optional_ids),
    )

    final_always_present = {
        r: {"status": "always_present"} for r in sorted(always_present_ids)
    }
    final_always_absent = {
        r: {"status": "always_absent"} for r in sorted(always_absent_ids)
    }
    final_optional = {r: {"status": "optional"} for r in sorted(optional_ids)}

    _emit("Backbone scan complete.", frac=1.0)
    return final_always_present, final_always_absent, final_optional, z_star
