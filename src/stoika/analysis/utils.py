# src/stoika/analysis/utils.py
"""
Utility functions commonly used in analysis workflows.
Delegates specialized analysis (like IIS) to specific submodules.
"""

import logging
from pathlib import Path
import time
from typing import TYPE_CHECKING, Any, Callable

# --- New Analysis Imports ---
# We import the entry points from your new subpackage
from stoika.analysis.iis import extract_iis_info, print_enhanced_iis_diagnostics

# --- Configuration Imports ---
from stoika.solvers.config import (
    DEFAULT_MILP_CONFIG,
    SolverConfig,
)

if TYPE_CHECKING:
    from stoika.optim import AbstractOptimizationProblem
    from stoika.solvers import Solution, SolverInterface

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())

# Status-name contract — see the 2026-05-13 audit cycle in
# `stoika/solvers/gurobi_interface.py` (lines 603-614). The interface
# relabels Gurobi's raw ``TIME_LIMIT`` status based on whether a feasible
# incumbent exists:
#
#   * ``"time_limit_feasible"`` — TimeLimit hit AND ``SolCount > 0``
#     (incumbent available). Counted here as feasible-but-not-optimal.
#   * ``"time_limit"``           — TimeLimit hit AND ``SolCount == 0``
#     (no incumbent at all). NOT a success.
#
# Including bare ``"time_limit"`` in this set silently let no-incumbent
# timeouts through as "feasible-but-not-optimal", which produced the
# downstream class of bugs the audit cycle exposed.
FEASIBLE_NONOPTIMAL_STATUSES = {
    "suboptimal",
    "time_limit_feasible",
    "objective_limit",
}
SUCCESS_STATUSES = {"optimal", *FEASIBLE_NONOPTIMAL_STATUSES}


def solve_problem(
    problem: "AbstractOptimizationProblem",
    solver_prototype: "SolverInterface",
    solver_params: dict[str, Any] | None = None,
    solver_config: SolverConfig | None = None,
    output_dir_for_failed: Path | None = None,
    enable_iis_extraction: bool = True,
    on_solver_built: "Callable[[Any], None] | None" = None,
) -> "Solution":
    """
    Builds and solves an AbstractOptimizationProblem using a given solver.

    If the solve fails (infeasible), this function automatically delegates
    to `stoika.analysis.iis` to perform enhanced diagnostics.

    Args:
        problem: The AbstractOptimizationProblem to solve.
        solver_prototype: An initialized solver interface prototype.
        solver_params: Optional dictionary of solver parameters (legacy).
        solver_config: Solver configuration object (preferred).
        output_dir_for_failed: Optional Path to save LP files of failed solves.
        enable_iis_extraction: Whether to enable enhanced IIS extraction for failed solves.

    Returns:
        The Solution object. If infeasible, solution.iis_info will be populated.

    """
    start_time = time.time()

    # 1. Setup Solver Instance
    solver = type(solver_prototype)()

    # Determine if this is a MILP problem
    is_milp = any(v.type in ["binary", "integer"] for v in problem.variables)

    # Set up solver configuration
    active_solver_config = solver_config
    if active_solver_config is None:
        active_solver_config = DEFAULT_MILP_CONFIG if is_milp else DEFAULT_MILP_CONFIG
        logger.info(
            f"solve_problem: No SolverConfig, using DEFAULT {'MILP' if is_milp else 'LP'} config."
        )

    # Handle legacy solver_params
    if solver_params:
        logger.warning(
            "solve_problem: 'solver_params' argument is present. "
            "Merging into solver_config configuration."
        )
        temp_params_from_config = active_solver_config.get_solver_params(
            solver.get_solver_name(), is_milp
        )
        temp_params_from_config.update(solver_params)

    # 2. Build the problem
    try:
        solver.build_problem_from_abstract(problem, config=active_solver_config)
    except Exception as e:
        build_error = (
            f"Build failed before solve for '{problem.name}' "
            f"(vars={len(problem.variables)}, constraints={len(problem.constraints)}): {e}"
        )
        if "No problem loaded or built in the Gurobi solver instance" in str(e):
            build_error += (
                " | Hint: this usually indicates solver-interface build ordering "
                "during model assembly (e.g., SOS/objective/config application sequence)."
            )
        logger.exception(build_error)
        from stoika.solvers import Solution

        return Solution(
            status="build_failed",
            objective_value=None,
            primals={},
            duals={},
            reduced_costs={},
            failure_stage="build",
            error_message=build_error,
            diagnostics={
                "problem_name": problem.name,
                "num_variables": len(problem.variables),
                "num_constraints": len(problem.constraints),
            },
            internal_solution_object=None,
        )

    logger.info(
        f"Solving problem '{problem.name}': {len(problem.variables)} vars, {len(problem.constraints)} constraints"
    )

    # 2b. The caller's last chance to inspect the LIVE solver -- the exact
    # object about to optimize, with its parameters already applied. A profile
    # attestation belongs here and nowhere else: attesting a different solver
    # instance and then optimizing this one proves nothing. Raising aborts
    # before optimize, which is the point.
    if on_solver_built is not None:
        on_solver_built(solver)

    # 3. Solve the problem
    solution = solver.optimize()
    solve_time = time.time() - start_time

    # Store solve time in solution
    if hasattr(solution, "solve_time"):
        solution.solve_time = solve_time

    # 4. Enhanced Failure Handling & IIS
    if solution.status not in SUCCESS_STATUSES:
        if not getattr(solution, "failure_stage", None):
            solution.failure_stage = "solve"
        if not getattr(solution, "error_message", None):
            solution.error_message = (
                f"Solve failed for '{problem.name}' with status '{solution.status}'."
            )
        logger.warning(
            f"Problem '{problem.name}' solve failed with status: {solution.status}"
        )

        # A. IIS Extraction
        if enable_iis_extraction and solution.status == "infeasible":
            logger.info(
                "🚨 Problem is infeasible! Running enhanced diagnostic analysis..."
            )

            # --- DELEGATE TO NEW PACKAGE ---
            # extract_iis_info handles Gurobi/CPLEX/Heuristics + Analysis
            iis_info = extract_iis_info(solver, problem)

            # Attach to solution object
            if hasattr(solution, "iis_info"):
                solution.iis_info = iis_info

            # Optional: Print summary immediately to console logs
            # (Users often want to see this immediately when debugging scripts)
            if iis_info.get("extraction_successful"):
                logger.info(
                    f"IIS Analysis Complete: {len(iis_info['iis_constraints'])} conflicting constraints found."
                )

        # B. Save Failed Problem File
        if output_dir_for_failed:
            _save_failed_problem_file(solver, problem, solution, output_dir_for_failed)

    else:
        if solution.status in FEASIBLE_NONOPTIMAL_STATUSES:
            logger.warning(
                "Problem '%s' reached a feasible but non-optimal status: %s",
                problem.name,
                solution.status,
            )
        else:
            logger.info(
                f"Problem '{problem.name}' solved successfully with status: {solution.status}"
            )
        if solution.objective_value is not None:
            logger.info(f"Objective value: {solution.objective_value:.6g}")

    return solution


def _save_failed_problem_file(
    solver: "SolverInterface",
    problem: "AbstractOptimizationProblem",
    solution: "Solution",
    output_dir: Path,
) -> None:
    """Save problem file (LP/MPS) for failed optimizations to aid debugging."""
    try:
        if isinstance(output_dir, str):
            output_dir = Path(output_dir)

        output_dir.mkdir(parents=True, exist_ok=True)

        # Create safe filename
        safe_problem_name = "".join(
            c if c.isalnum() or c in ["_", "-"] else "_" for c in problem.name[:50]
        )
        problem_filename = f"failed_solve_{safe_problem_name}_{solution.status}.lp"
        output_filepath = output_dir / problem_filename

        # Write the problem file
        solver.write_to_file(str(output_filepath))
        logger.info(f"💾 Saved problem for failed solve to: {output_filepath}")

    except Exception as e_write:
        logger.exception(
            f"Could not write LP file for failed solve '{problem.name}': {e_write}"
        )


def print_solution_summary(solution: "Solution", problem_name: str = "Unknown") -> None:
    """
    Print a comprehensive summary of the solution.
    Delegates IIS printing to the specialized printer if applicable.
    """
    print(f"\n📊 Solution Summary for '{problem_name}'")
    print("=" * 60)
    print(f"Status: {solution.status.upper()}")

    if hasattr(solution, "solve_time"):
        print(f"Solve time: {solution.solve_time:.3f} seconds")

    if solution.objective_value is not None:
        print(f"Objective value: {solution.objective_value:.6g}")

    # Optimal Case
    if solution.status == "optimal" and solution.primals:
        print(f"Variables: {len(solution.primals)}")
        # We could add specific variable highlights here if needed

    # Infeasible/Failed Case
    elif solution.status == "infeasible":
        if hasattr(solution, "iis_info") and solution.iis_info:
            # --- DELEGATE TO NEW PRINTER ---
            print_enhanced_iis_diagnostics(solution.iis_info)
        else:
            print(
                "\n(No IIS information available. Enable 'enable_iis_extraction' to see conflicts.)"
            )

    print("=" * 60)
