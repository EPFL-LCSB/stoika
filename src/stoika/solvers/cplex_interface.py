# src/stoika/solvers/cplex_interface.py
"""
Implements the SolverInterface for CPLEX.
"""

from __future__ import annotations

from collections.abc import Sequence
import logging
import os
from pathlib import Path
import tempfile
from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
)

try:
    import cplex
    from cplex.exceptions import CplexError  # type: ignore[import-not-found]

    CPLEX_AVAILABLE = True
except ImportError:
    CPLEX_AVAILABLE = False
    cplex = None  # type: ignore
    CplexError = None  # type: ignore


from stoika.utils.exceptions import (
    SolverError,
)
from stoika.utils.numerics import EPSILON

from .config import SolverConfig
from ._sync_contract import declaration_snapshot, validate_sync
from .cplex_fva_worker import DEFAULT_FVA_SOLVER_PARAMS_CPLEX, _cplex_fva_worker_task
from .interface import SolverInterface
from .solution import Solution

# NOTE (2026-09-04): layer-2 types are imported under TYPE_CHECKING, never at
# runtime. `stoika.optim` (layer 2) reaches `stoika.solvers` (layer 3)
# via utils -> analysis, so a runtime import back the other way closed a cycle
# and made `import stoika.optim` fail outright. These names are needed only
# for annotations, so the layer boundary holds at import time too.
# Pinned by tests/unit/architecture/test_layer_import_independence.py.
if TYPE_CHECKING:
    from stoika.optim.problem import AbstractOptimizationProblem
    from stoika.optim.variables import VariableType

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


CPLEX_VAR_TYPES: dict[VariableType, str] = {
    "continuous": "C",
    "binary": "B",
    "integer": "I",
}
CPLEX_STATUS_MAP: dict[int, str] = {}

if CPLEX_AVAILABLE and cplex is not None:
    _dummy_instance_for_const: cplex.Cplex | None = None
    try:
        _dummy_instance_for_const = cplex.Cplex()
        CPLEX_VAR_TYPES = {
            "continuous": _dummy_instance_for_const.variables.type.continuous,
            "binary": _dummy_instance_for_const.variables.type.binary,
            "integer": _dummy_instance_for_const.variables.type.integer,
        }
        _status_obj = _dummy_instance_for_const.solution.status
        _temp_map = {
            _status_obj.optimal: "optimal",
            _status_obj.unbounded: "unbounded",
            _status_obj.infeasible: "infeasible",
            _status_obj.infeasible_or_unbounded: "infeasible_or_unbounded",
            _status_obj.optimal_tolerance: "optimal_tolerance",
            _status_obj.MIP_optimal: "optimal",
            _status_obj.MIP_unbounded: "unbounded",
            _status_obj.MIP_infeasible: "infeasible",
            _status_obj.MIP_infeasible_or_unbounded: "infeasible_or_unbounded",
            _status_obj.MIP_time_limit_feasible: "time_limit_feasible",
            _status_obj.MIP_time_limit_infeasible: "time_limit_infeasible",
            _status_obj.MIP_abort_feasible: "aborted_feasible",
        }
        CPLEX_STATUS_MAP.update(_temp_map)

    except Exception as e_const:
        logger.exception(
            f"Could not dynamically define CPLEX constants via dummy instance: {e_const}. Using fallbacks."
        )
        CPLEX_STATUS_MAP = {
            1: "optimal",
            101: "optimal",
            102: "optimal_tolerance",
            2: "unbounded",
            119: "unbounded",
            3: "infeasible",
            103: "infeasible",
            4: "infeasible_or_unbounded",
            114: "infeasible_or_unbounded",
            5: "optimal_tolerance",
            6: "numeric_error",
            10: "aborted_feasible",
            107: "time_limit_feasible",
            108: "time_limit_infeasible",
            105: "aborted_feasible",
        }
    finally:
        if _dummy_instance_for_const is not None:
            try:
                _dummy_instance_for_const.end()
            except Exception:
                logger.exception("Error ending dummy CPLEX instance for constants.")


class CplexInterface(SolverInterface):
    """
    Solver interface for IBM CPLEX Optimizer.
    """

    def __init__(self, model_name: str = "cplex_pytfa_model") -> None:
        super().__init__(model_name)
        if not CPLEX_AVAILABLE or cplex is None:
            msg = "CPLEX not found or cplex module is None. Please install CPLEX and its Python API."
            raise ImportError(msg)

        self._solver_problem: cplex.Cplex | None = cplex.Cplex()
        if self._solver_problem:
            self._solver_problem.set_problem_name(self.model_name)
            self._solver_problem.set_log_stream(None)
            self._solver_problem.set_error_stream(None)
            self._solver_problem.set_warning_stream(None)
            self._solver_problem.set_results_stream(None)
        else:
            msg = "Failed to initialize CPLEX Cplex() object."
            raise SolverError(msg, solver_name="cplex")

        self._var_map: dict[str, int] = {}
        self._constr_map: dict[str, int] = {}
        self._indicator_map: dict[str, int] = {}
        self._sync_snapshot: dict[str, Any] | None = None
        logger.info("CplexInterface initialized for model '%s'.", self.model_name)

    def _check_problem_loaded(self) -> None:
        if not self._problem_loaded or self._solver_problem is None:
            msg = "No problem loaded or built in the CPLEX solver instance."
            raise SolverError(msg, solver_name="cplex")

    def build_problem_from_abstract(
        self, abstract_problem: AbstractOptimizationProblem
    ) -> None:
        if not CPLEX_AVAILABLE or cplex is None:
            msg = "CPLEX is not available for building problem."
            raise ImportError(msg)

        self.clear_problem()

        if self._solver_problem is None:
            msg = "CPLEX problem object not initialized after clear_problem."
            raise SolverError(
                msg,
                solver_name="cplex",
            )

        self._solver_problem.set_problem_name(abstract_problem.name)

        var_names = [v.name for v in abstract_problem.variables]
        lbs = [v.lb for v in abstract_problem.variables]
        ubs = [v.ub for v in abstract_problem.variables]
        var_type_chars = [CPLEX_VAR_TYPES[v.type] for v in abstract_problem.variables]

        try:
            self._solver_problem.variables.add(
                names=var_names, lb=lbs, ub=ubs, types="".join(var_type_chars)
            )
            for name in var_names:
                self._var_map[name] = self._solver_problem.variables.get_indices(name)
        except CplexError as e:
            msg = f"CPLEX error adding variables: {e}"
            raise SolverError(msg, solver_name="cplex") from e

        for constr_def in abstract_problem.constraints:
            lin_expr_vars_indices = []
            lin_expr_coeffs = []
            for var_name, coeff in constr_def.expression.items():
                if var_name not in self._var_map:
                    msg = f"Variable '{var_name}' in constraint '{constr_def.name}' not found in var_map."
                    raise SolverError(
                        msg,
                        solver_name="cplex",
                    )
                lin_expr_vars_indices.append(self._var_map[var_name])
                lin_expr_coeffs.append(coeff)

            is_equality = abs(constr_def.lb - constr_def.ub) < EPSILON
            has_finite_lb = constr_def.lb > -float("inf")
            has_finite_ub = constr_def.ub < float("inf")

            try:
                if is_equality:
                    self._solver_problem.linear_constraints.add(
                        lin_expr=[
                            cplex.SparsePair(
                                ind=lin_expr_vars_indices, val=lin_expr_coeffs
                            )
                        ],
                        senses=["E"],
                        rhs=[constr_def.lb],
                        names=[constr_def.name],
                    )
                    self._constr_map[constr_def.name] = (
                        self._solver_problem.linear_constraints.get_indices(
                            constr_def.name
                        )
                    )
                elif has_finite_lb and has_finite_ub:
                    name_upper = f"{constr_def.name}_upper_range"
                    name_lower = f"{constr_def.name}_lower_range"
                    self._solver_problem.linear_constraints.add(
                        lin_expr=[
                            cplex.SparsePair(
                                ind=lin_expr_vars_indices, val=lin_expr_coeffs
                            )
                        ],
                        senses=["L"],
                        rhs=[constr_def.ub],
                        names=[name_upper],
                    )
                    self._solver_problem.linear_constraints.add(
                        lin_expr=[
                            cplex.SparsePair(
                                ind=lin_expr_vars_indices, val=lin_expr_coeffs
                            )
                        ],
                        senses=["G"],
                        rhs=[constr_def.lb],
                        names=[name_lower],
                    )
                    self._constr_map[constr_def.name] = (
                        self._solver_problem.linear_constraints.get_indices(name_upper)
                    )
                    self._constr_map[name_upper] = (
                        self._solver_problem.linear_constraints.get_indices(name_upper)
                    )
                    self._constr_map[name_lower] = (
                        self._solver_problem.linear_constraints.get_indices(name_lower)
                    )

                elif has_finite_ub:
                    self._solver_problem.linear_constraints.add(
                        lin_expr=[
                            cplex.SparsePair(
                                ind=lin_expr_vars_indices, val=lin_expr_coeffs
                            )
                        ],
                        senses=["L"],
                        rhs=[constr_def.ub],
                        names=[constr_def.name],
                    )
                    self._constr_map[constr_def.name] = (
                        self._solver_problem.linear_constraints.get_indices(
                            constr_def.name
                        )
                    )
                elif has_finite_lb:
                    self._solver_problem.linear_constraints.add(
                        lin_expr=[
                            cplex.SparsePair(
                                ind=lin_expr_vars_indices, val=lin_expr_coeffs
                            )
                        ],
                        senses=["G"],
                        rhs=[constr_def.lb],
                        names=[constr_def.name],
                    )
                    self._constr_map[constr_def.name] = (
                        self._solver_problem.linear_constraints.get_indices(
                            constr_def.name
                        )
                    )
                else:
                    logger.debug(
                        f"Constraint '{constr_def.name}' is fully unbounded. Skipping."
                    )
            except CplexError as e:
                msg = f"CPLEX error adding constraint '{constr_def.name}': {e}"
                raise SolverError(
                    msg,
                    solver_name="cplex",
                ) from e

        if abstract_problem.objective.is_quadratic:
            msg = (
                "CPLEX adapter does not currently support quadratic "
                "objectives (OptimizationObjective.quadratic_expression is "
                "non-empty). The L2 tiebreak introduced in Worker 19 "
                "(2026-05-19) for compute_stoichiometric_lump is implemented "
                "for the Gurobi adapter only. Use GurobiInterface as the "
                "solver_prototype, or extend cplex_interface.py to translate "
                "quadratic_expression via CPLEX's quadratic objective API."
            )
            raise SolverError(msg, solver_name="cplex")

        obj_coeffs_tuples = []
        for var_name, coeff in abstract_problem.objective.expression.items():
            if var_name not in self._var_map:
                msg = f"Variable '{var_name}' in objective not found."
                raise SolverError(
                    msg,
                    solver_name="cplex",
                )
            obj_coeffs_tuples.append((self._var_map[var_name], coeff))

        try:
            if obj_coeffs_tuples:
                self._solver_problem.objective.set_linear(obj_coeffs_tuples)
            else:
                self._solver_problem.objective.set_linear([])

            if abstract_problem.objective.direction == "max":
                self._solver_problem.objective.set_sense(
                    self._solver_problem.objective.sense.maximize
                )
            else:
                self._solver_problem.objective.set_sense(
                    self._solver_problem.objective.sense.minimize
                )
        except CplexError as e:
            msg = f"CPLEX error setting objective: {e}"
            raise SolverError(msg, solver_name="cplex") from e

        # Mark the model as loaded before optional SOS/indicator additions,
        # since those helpers call `_check_problem_loaded`.
        self._problem_loaded = True

        if (
            hasattr(abstract_problem, "sos_constraints")
            and abstract_problem.sos_constraints
        ):
            logger.info(
                "Adding %d SOS constraints to CPLEX model.",
                len(abstract_problem.sos_constraints),
            )
            for sos_def in abstract_problem.sos_constraints:
                self.add_sos_constraint(
                    name=sos_def.name or "sos",
                    sos_type=sos_def.sos_type,
                    variable_names=sos_def.variables,
                    weights=sos_def.weights,
                    update_problem=False,
                )

        # Add indicator constraints natively; drops the manual Big-M coefficients.
        if abstract_problem.indicator_constraints:
            logger.info(
                "Adding %d indicator constraint(s) to CPLEX model.",
                len(abstract_problem.indicator_constraints),
            )
            for ind_def in abstract_problem.indicator_constraints:
                self.add_indicator_constraint(
                    name=ind_def.name,
                    binary_variable=ind_def.binary_variable,
                    active_value=ind_def.active_value,
                    expression_map=ind_def.expression,
                    sense=ind_def.sense,
                    rhs=ind_def.rhs,
                    update_problem=False,
                )

        self._sync_snapshot = declaration_snapshot(abstract_problem)
        logger.info(
            f"CPLEX problem '{abstract_problem.name}' built from abstract problem."
        )

    def write_to_file(self, filepath: str) -> None:
        self._check_problem_loaded()
        if self._solver_problem is None:
            return

        path_obj = Path(filepath)
        suffix = path_obj.suffix.lower()
        filetype_map = {".lp": "LP", ".mps": "MPS", ".sav": "SAV"}
        cplex_filetype = filetype_map.get(suffix)

        if cplex_filetype is None:
            logger.warning(
                f"Unknown filetype for '{filepath}' based on suffix '{suffix}'. CPLEX might default or error. Trying generic write."
            )

        try:
            if cplex_filetype:
                self._solver_problem.write(filepath, filetype=cplex_filetype)
            else:
                self._solver_problem.write(filepath)
            logger.info("CPLEX model written to %s", filepath)
        except CplexError as e:
            msg = f"CPLEX error writing model to file '{filepath}': {e}"
            raise SolverError(
                msg,
                solver_name="cplex",
            ) from e

    def perform_fva_on_reactions(
        self,
        reaction_ids: list[str],
        processes: int | None = None,
        **kwargs: Any,
    ) -> dict[str, tuple[float | None, float | None]]:
        self._check_problem_loaded()
        if not CPLEX_AVAILABLE or cplex is None:
            msg = "CPLEX is not available for FVA."
            raise ImportError(msg)
        if self._solver_problem is None:
            msg = "CPLEX problem not loaded for FVA."
            raise SolverError(msg, solver_name="cplex")

        fva_results: dict[str, tuple[float | None, float | None]] = dict.fromkeys(
            reaction_ids, (None, None)
        )

        solver_params_for_worker = DEFAULT_FVA_SOLVER_PARAMS_CPLEX.copy()
        for k, v in kwargs.items():
            if "." in k or hasattr(cplex.parameters, k.split(".")[0]):
                solver_params_for_worker[k] = v
            else:
                logger.warning(f"Ignoring unknown FVA CPLEX parameter: {k}")

        with tempfile.TemporaryDirectory() as tmpdir:
            safe_model_name = "".join(
                c if c.isalnum() else "_" for c in self.model_name
            )
            tmp_model_filepath = os.path.join(tmpdir, f"{safe_model_name}_fva_base.sav")

            self.write_to_file(tmp_model_filepath)
            logger.info(
                f"FVA base model for CPLEX written to temporary file: {tmp_model_filepath}"
            )

            tasks = []
            for rxn_id in reaction_ids:
                if rxn_id not in self._var_map:
                    logger.warning(
                        f"Reaction ID (variable) '{rxn_id}' not in CPLEX variable map. Skipping for FVA."
                    )
                    fva_results[rxn_id] = (None, None)
                    continue
                tasks.append(
                    (rxn_id, "min", tmp_model_filepath, solver_params_for_worker)
                )
                tasks.append(
                    (rxn_id, "max", tmp_model_filepath, solver_params_for_worker)
                )

            if not tasks:
                logger.warning(
                    "No valid reaction IDs found for FVA after checking variable map."
                )
                return fva_results

            num_processes = processes if processes is not None else os.cpu_count()
            if num_processes is None:
                num_processes = 1
            num_processes = min(num_processes, len(tasks))
            if num_processes == 0 and len(tasks) > 0:
                num_processes = 1

            logger.info(
                f"Running CPLEX FVA with {num_processes} processes for {len(tasks)} tasks."
            )

            raw_results: list[float | None] = []
            if num_processes > 0:
                # SPAWN, never fork -- see the twin in gurobi_interface. CPLEX
                # owns its own runtime and licence state just as Gurobi does,
                # and this pool is likewise started from a process holding a
                # live one.
                from stoika.utils.spawn_pool import spawn_pool

                with spawn_pool(processes=num_processes,
                                purpose="CPLEX FVA") as pool:
                    raw_results = pool.starmap(_cplex_fva_worker_task, tasks)

            result_idx = 0
            for rxn_id in reaction_ids:
                if rxn_id not in self._var_map:
                    continue
                if result_idx + 1 < len(raw_results):
                    min_flux = raw_results[result_idx]
                    max_flux = raw_results[result_idx + 1]
                    fva_results[rxn_id] = (min_flux, max_flux)
                else:
                    logger.warning(
                        f"Not enough results from FVA workers for reaction {rxn_id}. Assigning (None,None)."
                    )
                    fva_results[rxn_id] = (None, None)
                result_idx += 2

        return fva_results

    def get_warm_start(self) -> dict[str, Any]:
        """
        Extracts a MILP warm start from the current CPLEX solution.
        Returns a dictionary of primal values for all variables.
        """
        self._check_problem_loaded()
        return self.get_primal_values()

    def set_warm_start(self, warm_start_basis: dict[str, Any]) -> None:
        """
        Applies a MILP warm start to the CPLEX model using MIP_starts.
        """
        self._check_problem_loaded()
        if self._solver_problem is None or not warm_start_basis:
            return

        try:
            var_names = list(warm_start_basis.keys())
            values = list(warm_start_basis.values())

            self._solver_problem.MIP_starts.add(
                cplex.SparsePair(ind=var_names, val=values),
                self._solver_problem.MIP_starts.effort_level.auto,
                "warm_start",
            )
            logger.info(f"Set warm start for {len(var_names)} variables.")
        except CplexError as e:
            logger.warning(f"CPLEX error setting warm start: {e}. This might be an LP.")
        except Exception as e:
            logger.error(f"Unexpected error setting warm start: {e}")

    def get_feasibility_tolerance(self, default: float = 1e-6) -> float:
        """Gets the solver's current feasibility tolerance."""
        self._check_problem_loaded()
        try:
            return self.get_parameter("simplex.tolerances.feasibility")
        except SolverError:
            return default

    def set_threads(self, num_threads: int) -> None:
        """Sets the number of threads for CPLEX."""
        self.set_parameter("threads", num_threads)

    def build_problem_from_file(
        self, filepath: str, config: SolverConfig | None = None
    ) -> None:
        """Builds a CPLEX problem from a file."""
        if not CPLEX_AVAILABLE:
            raise ImportError("CPLEX is not available.")
        try:
            self.clear_problem()
            assert self._solver_problem is not None
            self._solver_problem.read(filepath)
            self._solver_problem.set_log_stream(None)
            self._solver_problem.set_results_stream(None)

            self._var_map = {
                name: i
                for i, name in enumerate(self._solver_problem.variables.get_names())
            }
            self._constr_map = {
                name: i
                for i, name in enumerate(
                    self._solver_problem.linear_constraints.get_names()
                )
            }
            try:
                self._indicator_map = {
                    name: i
                    for i, name in enumerate(
                        self._solver_problem.indicator_constraints.get_names()
                    )
                }
            except CplexError:
                self._indicator_map = {}
            self._problem_loaded = True

            if config:
                is_milp = (
                    self._solver_problem.get_problem_type()
                    == self._solver_problem.problem_type.MIP
                )
                params = config.get_solver_params("cplex", is_milp=is_milp)
                for p_name, p_val in params.items():
                    self.set_parameter(p_name, p_val)

        except CplexError as e:
            raise SolverError(
                f"CPLEX failed to read model from {filepath}: {e}", solver_name="cplex"
            ) from e

    def set_objective_from_dict(
        self, objective_dict: dict[str, float], direction: str
    ) -> None:
        """Sets the objective from a simple dictionary."""
        self._sync_snapshot = None
        self._check_problem_loaded()
        assert self._solver_problem is not None

        obj_coeffs = []
        for var_name, coeff in objective_dict.items():
            if var_name in self._var_map:
                obj_coeffs.append((self._var_map[var_name], coeff))
            else:
                raise SolverError(
                    f"Variable '{var_name}' not found in model for objective.",
                    solver_name="cplex",
                )

        self._solver_problem.objective.set_linear(obj_coeffs)

        sense = (
            self._solver_problem.objective.sense.maximize
            if direction.lower() == "max"
            else self._solver_problem.objective.sense.minimize
        )
        self._solver_problem.objective.set_sense(sense)

    def add_variable(
        self,
        name: str,
        lb: float,
        ub: float,
        var_type: str = "continuous",
        *,
        update_problem: bool = True,
    ) -> Any:
        self._sync_snapshot = None
        if self._solver_problem is None:
            self.clear_problem()

        assert self._solver_problem is not None, (
            "Solver problem should be initialized by clear_problem"
        )

        cplex_type_char = CPLEX_VAR_TYPES.get(var_type, CPLEX_VAR_TYPES["continuous"])
        try:
            self._solver_problem.variables.add(
                names=[name], lb=[lb], ub=[ub], types=[cplex_type_char]
            )
            new_var_index = self._solver_problem.variables.get_indices(name)
            self._var_map[name] = new_var_index
            self._problem_loaded = True
            return new_var_index
        except CplexError as e:
            msg = f"CPLEX error adding variable '{name}': {e}"
            raise SolverError(msg, solver_name="cplex") from e

    def add_constraint(
        self,
        name: str,
        expression_map: dict[str, float],
        lb: float,
        ub: float,
        *,
        update_problem: bool = True,
    ) -> Any:
        self._sync_snapshot = None
        if self._solver_problem is None:
            self.clear_problem()
        assert self._solver_problem is not None, (
            "Solver problem should be initialized by clear_problem"
        )

        lin_expr_vars_indices = []
        lin_expr_coeffs = []
        for var_name, coeff in expression_map.items():
            if var_name not in self._var_map:
                msg = f"Variable '{var_name}' for constraint '{name}' not found. Add variable first."
                raise SolverError(
                    msg,
                    solver_name="cplex",
                )
            lin_expr_vars_indices.append(self._var_map[var_name])
            lin_expr_coeffs.append(coeff)

        constraint_indices_added = []
        is_equality = abs(lb - ub) < EPSILON
        has_finite_lb = lb > -float("inf")
        has_finite_ub = ub < float("inf")

        try:
            if is_equality:
                self._solver_problem.linear_constraints.add(
                    lin_expr=[
                        cplex.SparsePair(ind=lin_expr_vars_indices, val=lin_expr_coeffs)
                    ],
                    senses=["E"],
                    rhs=[lb],
                    names=[name],
                )
                idx = self._solver_problem.linear_constraints.get_indices(name)
                self._constr_map[name] = idx
                constraint_indices_added.append(idx)
            else:
                name_upper_suffix = "_upper_range_split"
                name_lower_suffix = "_lower_range_split"

                if has_finite_ub:
                    constr_name_ub = (
                        f"{name}{name_upper_suffix}" if has_finite_lb else name
                    )
                    self._solver_problem.linear_constraints.add(
                        lin_expr=[
                            cplex.SparsePair(
                                ind=lin_expr_vars_indices, val=lin_expr_coeffs
                            )
                        ],
                        senses=["L"],
                        rhs=[ub],
                        names=[constr_name_ub],
                    )
                    idx_ub = self._solver_problem.linear_constraints.get_indices(
                        constr_name_ub
                    )
                    self._constr_map[constr_name_ub] = idx_ub
                    constraint_indices_added.append(idx_ub)
                    if not has_finite_lb:
                        self._constr_map[name] = idx_ub

                if has_finite_lb:
                    constr_name_lb = (
                        f"{name}{name_lower_suffix}" if has_finite_ub else name
                    )
                    self._solver_problem.linear_constraints.add(
                        lin_expr=[
                            cplex.SparsePair(
                                ind=lin_expr_vars_indices, val=lin_expr_coeffs
                            )
                        ],
                        senses=["G"],
                        rhs=[lb],
                        names=[constr_name_lb],
                    )
                    idx_lb = self._solver_problem.linear_constraints.get_indices(
                        constr_name_lb
                    )
                    self._constr_map[constr_name_lb] = idx_lb
                    constraint_indices_added.append(idx_lb)
                    if not has_finite_ub:
                        self._constr_map[name] = idx_lb

                if has_finite_lb and has_finite_ub and name not in self._constr_map:
                    self._constr_map[name] = self._constr_map.get(
                        f"{name}{name_upper_suffix}",
                        constraint_indices_added[0] if constraint_indices_added else -1,
                    )

            self._problem_loaded = True
            return constraint_indices_added[0] if constraint_indices_added else None

        except CplexError as e:
            msg = f"CPLEX error adding constraint '{name}': {e}"
            raise SolverError(msg, solver_name="cplex") from e

    def add_sos_constraint(
        self,
        name: str,
        sos_type: int,
        variable_names: Sequence[str],
        weights: Sequence[float] | None = None,
        *,
        update_problem: bool = True,
    ) -> Any:
        self._sync_snapshot = None
        self._check_problem_loaded()
        if self._solver_problem is None:
            raise SolverError("CPLEX problem not initialized.", solver_name="cplex")

        if sos_type not in (1, 2):
            raise SolverError(f"Unsupported SOS type: {sos_type}", solver_name="cplex")

        inds = []
        for v in variable_names:
            if v not in self._var_map:
                raise SolverError(
                    f"Variable '{v}' not found for SOS '{name}'.",
                    solver_name="cplex",
                )
            inds.append(self._var_map[v])

        if weights is None:
            vals = list(range(1, len(inds) + 1))
        else:
            if len(weights) != len(inds):
                raise SolverError(
                    f"SOS '{name}' weights length != variables length.",
                    solver_name="cplex",
                )
            vals = list(weights)

        try:
            try:
                cplex_sos_type = (
                    self._solver_problem.SOS.type.SOS1
                    if sos_type == 1
                    else self._solver_problem.SOS.type.SOS2
                )
            except Exception:
                cplex_sos_type = sos_type

            self._solver_problem.SOS.add(
                type=cplex_sos_type,
                SOS=[cplex.SparsePair(ind=inds, val=vals)],
                name=[name],
            )

            return name
        except CplexError as e:
            raise SolverError(
                f"CPLEX error adding SOS '{name}': {e}",
                solver_name="cplex",
            ) from e

    def add_indicator_constraint(
        self,
        name: str,
        binary_variable: str,
        active_value: Literal[0, 1],
        expression_map: dict[str, float],
        sense: Literal["<=", ">=", "=="],
        rhs: float,
        *,
        update_problem: bool = True,
    ) -> Any:
        self._sync_snapshot = None
        self._check_problem_loaded()
        if self._solver_problem is None:
            raise SolverError("CPLEX problem not initialized.", solver_name="cplex")

        if binary_variable not in self._var_map:
            raise SolverError(
                f"Binary variable '{binary_variable}' for indicator '{name}' "
                "not found in CPLEX var_map.",
                solver_name="cplex",
            )

        lin_ind: list[int] = []
        lin_val: list[float] = []
        for var_name, coeff in expression_map.items():
            if var_name not in self._var_map:
                raise SolverError(
                    f"Variable '{var_name}' for indicator '{name}' not found "
                    "in CPLEX var_map.",
                    solver_name="cplex",
                )
            lin_ind.append(self._var_map[var_name])
            lin_val.append(float(coeff))

        sense_map = {"<=": "L", ">=": "G", "==": "E"}
        if sense not in sense_map:
            raise SolverError(
                f"Unsupported indicator sense {sense!r} for '{name}'.",
                solver_name="cplex",
            )
        cplex_sense = sense_map[sense]

        # CPLEX `complemented`: 0 => enforce when indvar == 1; 1 => when indvar == 0.
        complemented = 0 if int(active_value) == 1 else 1

        try:
            # Returns the new constraint index as a non-negative int. Some older
            # CPLEX Python APIs return None — fall back to querying by name.
            ret = self._solver_problem.indicator_constraints.add(
                lin_expr=cplex.SparsePair(ind=lin_ind, val=lin_val),
                sense=cplex_sense,
                rhs=float(rhs),
                indvar=self._var_map[binary_variable],
                complemented=complemented,
                name=name,
            )
            if isinstance(ret, int):
                idx = ret
            else:
                idx = self._solver_problem.indicator_constraints.get_indices(name)
            self._indicator_map[name] = idx
            return idx
        except CplexError as e:
            raise SolverError(
                f"CPLEX error adding indicator constraint '{name}': {e}",
                solver_name="cplex",
            ) from e

    def remove_constraint(self, constraint_name: str) -> None:
        """Removes a single constraint by name from the solver model."""
        self._sync_snapshot = None
        self._check_problem_loaded()
        if self._solver_problem is None:
            raise SolverError("CPLEX problem not initialized.", solver_name="cplex")

        # Indicator constraints live in their own table in CPLEX.
        if constraint_name in self._indicator_map:
            try:
                self._solver_problem.indicator_constraints.delete(constraint_name)
            except CplexError as e:
                raise SolverError(
                    f"CPLEX error removing indicator constraint "
                    f"'{constraint_name}': {e}",
                    solver_name="cplex",
                ) from e
            self._indicator_map.pop(constraint_name, None)
            return

        # Check if the constraint exists in our map
        if constraint_name not in self._constr_map:
            # If it's not in the map, it might not exist or be untracked.
            # Safe to return silently or warn?
            # Let's try to remove by name directly if CPLEX has it
            try:
                self._solver_problem.linear_constraints.delete(constraint_name)
            except CplexError:
                pass
            return

        try:
            # If it's a split ranged constraint, we need to remove all parts
            name_upper = f"{constraint_name}_upper_range_split"
            name_lower = f"{constraint_name}_lower_range_split"

            to_delete = []

            # Check for split parts first
            if name_upper in self._constr_map:
                to_delete.append(name_upper)
            if name_lower in self._constr_map:
                to_delete.append(name_lower)

            # Also check for original name in map
            if constraint_name in self._constr_map:
                # If mapped to a specific index that isn't one of the split names
                # or simply verify. CPLEX delete can take names.
                to_delete.append(constraint_name)

            # Remove duplicates and execute delete
            # Note: CPLEX delete by name handles the index lookup
            unique_names_to_delete = list(set(to_delete))
            if unique_names_to_delete:
                self._solver_problem.linear_constraints.delete(unique_names_to_delete)

            # Clean up map
            self._constr_map.pop(constraint_name, None)
            self._constr_map.pop(name_upper, None)
            self._constr_map.pop(name_lower, None)

        except CplexError as e:
            raise SolverError(
                f"CPLEX error removing constraint '{constraint_name}': {e}",
                solver_name="cplex",
            ) from e

    def set_objective(
        self,
        expression_map: dict[str, float],
        direction: str,
        *,
        update_problem: bool = True,
    ) -> None:
        self._sync_snapshot = None
        if self._solver_problem is None:
            self.clear_problem()
        assert self._solver_problem is not None, (
            "Solver problem should be initialized by clear_problem"
        )

        obj_coeffs_tuples = []
        for var_name, coeff in expression_map.items():
            if var_name not in self._var_map:
                try:
                    var_idx_lookup = self._solver_problem.variables.get_indices(
                        var_name
                    )
                    self._var_map[var_name] = var_idx_lookup
                    obj_coeffs_tuples.append((var_idx_lookup, coeff))
                except CplexError:
                    msg = f"Variable '{var_name}' for objective not found in CPLEX model or map."
                    raise SolverError(
                        msg,
                        solver_name="cplex",
                    )
            else:
                obj_coeffs_tuples.append((self._var_map[var_name], coeff))

        try:
            num_vars = self._solver_problem.variables.get_num()
            if num_vars > 0:
                self._solver_problem.objective.set_linear(
                    [(i, 0.0) for i in range(num_vars)]
                )

            if obj_coeffs_tuples:
                self._solver_problem.objective.set_linear(obj_coeffs_tuples)

            if direction.lower() == "max":
                self._solver_problem.objective.set_sense(
                    self._solver_problem.objective.sense.maximize
                )
            else:
                self._solver_problem.objective.set_sense(
                    self._solver_problem.objective.sense.minimize
                )
            self._problem_loaded = True
        except CplexError as e:
            msg = f"CPLEX error setting objective: {e}"
            raise SolverError(msg, solver_name="cplex") from e

    def optimize(self) -> Solution:
        self._check_problem_loaded()
        if self._solver_problem is None:
            msg = "CPLEX problem not initialized for optimize."
            raise SolverError(msg)

        try:
            self._solver_problem.solve()
        except CplexError as e:
            logger.exception("CPLEX optimization error:", exc_info=e)
            status_str = "error"
            try:
                status_code = self._solver_problem.solution.get_status()
                status_str = CPLEX_STATUS_MAP.get(
                    status_code, f"unknown_cplex_status_{status_code}"
                )
            except Exception:
                pass
            return Solution(
                status=status_str, internal_solution_object=self._solver_problem
            )

        status_code = self._solver_problem.solution.get_status()
        status = CPLEX_STATUS_MAP.get(
            status_code, f"unknown_cplex_status_{status_code}"
        )
        obj_val: float | None = None
        primals: dict[str, float] = {}
        duals: dict[str, float] = {}
        reduced_costs: dict[str, float] = {}

        try:
            if (
                self._solver_problem.solution.get_solution_type()
                != self._solver_problem.solution.type.none
            ):
                obj_val = self._solver_problem.solution.get_objective_value()

                if status_code in [
                    self._solver_problem.solution.status.optimal,
                    self._solver_problem.solution.status.MIP_optimal,
                    self._solver_problem.solution.status.optimal_tolerance,
                    self._solver_problem.solution.status.MIP_time_limit_feasible,
                    self._solver_problem.solution.status.MIP_abort_feasible,
                    cplex.callbacks.SolutionStatus.optimal,
                    cplex.callbacks.SolutionStatus.feasible,
                ]:
                    primal_values_raw = self._solver_problem.solution.get_values()
                    for name, idx in self._var_map.items():
                        if 0 <= idx < len(primal_values_raw):
                            primals[name] = primal_values_raw[idx]
                        else:
                            logger.warning(
                                f"Variable index {idx} for '{name}' out of bounds for primals ({len(primal_values_raw)} values)."
                            )

                    if (
                        self._solver_problem.get_problem_type()
                        == self._solver_problem.problem_type.LP
                        and status_code == self._solver_problem.solution.status.optimal
                    ):
                        try:
                            dual_values_raw = (
                                self._solver_problem.solution.get_dual_values()
                            )
                            for (
                                name,
                                idx,
                            ) in self._constr_map.items():
                                if name.endswith(("_upper_range", "_lower_range")):
                                    if 0 <= idx < len(dual_values_raw):
                                        duals[name] = dual_values_raw[idx]
                                elif 0 <= idx < len(dual_values_raw):
                                    duals[name] = dual_values_raw[idx]
                        except CplexError:
                            logger.warning(
                                "Could not retrieve dual values from CPLEX for LP (might be normal if e.g. presolve changed problem)."
                            )

                        try:
                            rc_values_raw = (
                                self._solver_problem.solution.get_reduced_costs()
                            )
                            for name, idx in self._var_map.items():
                                if 0 <= idx < len(rc_values_raw):
                                    reduced_costs[name] = rc_values_raw[idx]
                        except CplexError:
                            logger.warning(
                                "Could not retrieve reduced costs from CPLEX for LP."
                            )
        except CplexError as e:
            logger.exception(f"CPLEX error extracting solution details: {e}")
            status = CPLEX_STATUS_MAP.get(
                self._solver_problem.solution.get_status(), "error_extracting_solution"
            )

        return Solution(
            status=status,
            objective_value=obj_val,
            primals=primals,
            duals=duals,
            reduced_costs=reduced_costs,
            internal_solution_object=self._solver_problem,
        )

    def get_variable_primal(self, variable_name: str) -> float | None:
        if self._solver_problem is None:
            return None
        if variable_name not in self._var_map:
            logger.warning(
                f"Variable '{variable_name}' not found in CPLEX model for primal value."
            )
            return None
        try:
            sol_type = self._solver_problem.solution.get_solution_type()
            if sol_type != self._solver_problem.solution.type.none:
                sol_status = self._solver_problem.solution.get_status()
                if sol_status in [
                    self._solver_problem.solution.status.optimal,
                    self._solver_problem.solution.status.MIP_optimal,
                    self._solver_problem.solution.status.optimal_tolerance,
                    self._solver_problem.solution.status.MIP_time_limit_feasible,
                    self._solver_problem.solution.status.MIP_abort_feasible,
                    cplex.callbacks.SolutionStatus.optimal,
                    cplex.callbacks.SolutionStatus.feasible,
                ]:
                    return self._solver_problem.solution.get_values(
                        self._var_map[variable_name]
                    )
                logger.debug(
                    f"Cannot get primal for '{variable_name}': solution status is '{self._solver_problem.solution.get_status_string()}' ({sol_status})"
                )
                return None
            logger.debug(
                f"Cannot get primal for '{variable_name}': no solution available (type: {sol_type})."
            )
            return None
        except CplexError as e:
            logger.warning(f"CPLEX error getting primal for '{variable_name}': {e}")
        return None

    def get_primal_values(self) -> dict[str, float]:
        if self._solver_problem is None:
            return {}
        primals = {}
        try:
            sol_type = self._solver_problem.solution.get_solution_type()
            if sol_type != self._solver_problem.solution.type.none:
                sol_status = self._solver_problem.solution.get_status()
                if sol_status in [
                    self._solver_problem.solution.status.optimal,
                    self._solver_problem.solution.status.MIP_optimal,
                    self._solver_problem.solution.status.optimal_tolerance,
                    self._solver_problem.solution.status.MIP_time_limit_feasible,
                    self._solver_problem.solution.status.MIP_abort_feasible,
                    cplex.callbacks.SolutionStatus.optimal,
                    cplex.callbacks.SolutionStatus.feasible,
                ]:
                    raw_values = self._solver_problem.solution.get_values()
                    for name, idx in self._var_map.items():
                        if 0 <= idx < len(raw_values):
                            primals[name] = raw_values[idx]
        except CplexError as e:
            msg = f"CPLEX error getting primal values: {e}"
            raise SolverError(msg, solver_name="cplex") from e
        return primals

    def get_dual_values(self) -> dict[str, float]:
        if self._solver_problem is None:
            return {}
        duals = {}
        try:
            if (
                self._solver_problem.get_problem_type()
                == self._solver_problem.problem_type.LP
                and self._solver_problem.solution.get_status()
                == self._solver_problem.solution.status.optimal
            ):
                raw_duals = self._solver_problem.solution.get_dual_values()
                processed_original_ranged_names = set()
                for name, idx in self._constr_map.items():
                    original_name_if_split = ""
                    if name.endswith("_upper_range_split"):
                        original_name_if_split = name[: -len("_upper_range_split")]
                    elif name.endswith("_lower_range_split"):
                        original_name_if_split = name[: -len("_lower_range_split")]

                    if (
                        original_name_if_split
                        and original_name_if_split in processed_original_ranged_names
                    ):
                        continue

                    if original_name_if_split:
                        processed_original_ranged_names.add(original_name_if_split)
                        name_upper = f"{original_name_if_split}_upper_range_split"
                        name_lower = f"{original_name_if_split}_lower_range_split"
                        if name_upper in self._constr_map and 0 <= self._constr_map[
                            name_upper
                        ] < len(raw_duals):
                            duals[name_upper] = raw_duals[self._constr_map[name_upper]]
                        if name_lower in self._constr_map and 0 <= self._constr_map[
                            name_lower
                        ] < len(raw_duals):
                            duals[name_lower] = raw_duals[self._constr_map[name_lower]]
                    elif 0 <= idx < len(raw_duals):
                        duals[name] = raw_duals[idx]

        except CplexError as e:
            logger.warning(
                f"CPLEX error getting dual values: {e}. May not be available."
            )
        return duals

    def get_reduced_costs(self) -> dict[str, float]:
        if self._solver_problem is None:
            return {}
        rcs = {}
        try:
            if (
                self._solver_problem.get_problem_type()
                == self._solver_problem.problem_type.LP
                and self._solver_problem.solution.get_status()
                == self._solver_problem.solution.status.optimal
            ):
                raw_rcs = self._solver_problem.solution.get_reduced_costs()
                for name, idx in self._var_map.items():
                    if 0 <= idx < len(raw_rcs):
                        rcs[name] = raw_rcs[idx]
        except CplexError as e:
            logger.warning(
                f"CPLEX error getting reduced costs: {e}. May not be available."
            )
        return rcs

    def get_objective_value(self) -> float | None:
        if self._solver_problem is None:
            return None
        try:
            sol_type = self._solver_problem.solution.get_solution_type()
            if sol_type != self._solver_problem.solution.type.none:
                return self._solver_problem.solution.get_objective_value()
        except CplexError as e:
            logger.warning(f"CPLEX error getting objective value: {e}")
        return None

    def get_status(self) -> str:
        if not CPLEX_AVAILABLE or self._solver_problem is None:
            return "unloaded"
        try:
            status_str = self._solver_problem.solution.get_status_string()
            if status_str is None:
                if (
                    self._solver_problem.variables.get_num() > 0
                    or self._solver_problem.linear_constraints.get_num() > 0
                ):
                    return "loaded"
                return "empty"

            status_code = self._solver_problem.solution.get_status()
            return CPLEX_STATUS_MAP.get(
                status_code, f"unknown_cplex_status_{status_code}"
            )
        except CplexError:
            return "error_getting_status"

    def get_solver_name(self) -> str:
        return "cplex"

    def set_parameter(self, param_name: str, value: Any) -> None:
        if self._solver_problem is None:
            self._solver_problem = cplex.Cplex()
            self._solver_problem.set_problem_name(self.model_name)
            self._solver_problem.set_log_stream(None)
            self._solver_problem.set_error_stream(None)
            self._solver_problem.set_warning_stream(None)
            self._solver_problem.set_results_stream(None)

        try:
            param_path = param_name.split(".")
            param_obj = self._solver_problem.parameters
            for p_item in param_path[:-1]:
                param_obj = getattr(param_obj, p_item)
            getattr(param_obj, param_path[-1]).set(value)
        except (CplexError, AttributeError) as e:
            msg = f"CPLEX error setting parameter '{param_name}': {e}"
            raise SolverError(
                msg,
                solver_name="cplex",
            ) from e

    def get_parameter(self, param_name: str) -> Any:
        if self._solver_problem is None:
            msg = "CPLEX problem not fully initialized by building or adding components, cannot get instance-specific parameter."
            raise SolverError(
                msg,
                solver_name="cplex",
            )
        try:
            param_path = param_name.split(".")
            param_obj = self._solver_problem.parameters
            for p_item in param_path[:-1]:
                param_obj = getattr(param_obj, p_item)
            return getattr(param_obj, param_path[-1]).get()
        except (CplexError, AttributeError) as e:
            msg = f"CPLEX error getting parameter '{param_name}': {e}"
            raise SolverError(
                msg,
                solver_name="cplex",
            ) from e

    def clear_problem(self) -> None:
        self._sync_snapshot = None
        if self._solver_problem:
            try:
                if CPLEX_AVAILABLE and cplex:
                    if self._solver_problem.variables.get_num() > 0:
                        self._solver_problem.variables.delete()
                    if self._solver_problem.linear_constraints.get_num() > 0:
                        self._solver_problem.linear_constraints.delete()
                    if self._solver_problem.quadratic_constraints.get_num() > 0:
                        self._solver_problem.quadratic_constraints.delete()
                    if self._solver_problem.SOS.get_num() > 0:
                        self._solver_problem.SOS.delete()
                    if self._solver_problem.indicator_constraints.get_num() > 0:
                        self._solver_problem.indicator_constraints.delete()

                    if self._solver_problem.variables.get_num() > 0:
                        self._solver_problem.objective.set_linear(
                            [
                                (i, 0.0)
                                for i in range(self._solver_problem.variables.get_num())
                            ]
                        )
                    else:
                        self._solver_problem.objective.set_linear([])
                    self._solver_problem.objective.set_sense(
                        self._solver_problem.objective.sense.minimize
                    )
                    self._solver_problem.set_problem_name(self.model_name)
                else:
                    if self._solver_problem:
                        self._solver_problem.end()  # type: ignore
                    self._solver_problem = None

            except CplexError as e_clear:
                logger.warning(
                    f"Error during CPLEX problem content clearing: {e_clear}. "
                    "Will re-initialize Cplex object for a full clear."
                )
                if self._solver_problem:
                    self._solver_problem.end()
                if CPLEX_AVAILABLE and cplex:
                    self._solver_problem = cplex.Cplex()
                    self._solver_problem.set_problem_name(self.model_name)
                    self._solver_problem.set_log_stream(None)
                    self._solver_problem.set_error_stream(None)
                    self._solver_problem.set_warning_stream(None)
                    self._solver_problem.set_results_stream(None)
                else:
                    self._solver_problem = None

        if self._solver_problem is None and CPLEX_AVAILABLE and cplex:
            self._solver_problem = cplex.Cplex()
            self._solver_problem.set_problem_name(self.model_name)
            self._solver_problem.set_log_stream(None)
            self._solver_problem.set_error_stream(None)
            self._solver_problem.set_warning_stream(None)
            self._solver_problem.set_results_stream(None)

        self._var_map = {}
        self._constr_map = {}
        self._indicator_map = {}
        self._problem_loaded = False
        logger.debug("CplexInterface problem cleared/re-initialized.")

    def change_variable_bounds(
        self,
        variable_name: str,
        lb: float | None = None,
        ub: float | None = None,
        *,
        update_problem: bool = True,
    ) -> None:
        self._check_problem_loaded()
        if self._solver_problem is None:
            msg = "CPLEX problem not initialized."
            raise SolverError(msg)
        if variable_name not in self._var_map:
            msg = f"Variable '{variable_name}' not found in CPLEX model map."
            raise SolverError(
                msg,
                solver_name="cplex",
            )

        var_idx = self._var_map[variable_name]

        try:
            if lb is not None:
                self._solver_problem.variables.set_lower_bounds(var_idx, lb)
            if ub is not None:
                self._solver_problem.variables.set_upper_bounds(var_idx, ub)
        except CplexError as e:
            msg = f"CPLEX error changing bounds for variable '{variable_name}': {e}"
            raise SolverError(
                msg,
                solver_name="cplex",
            ) from e

    def get_variable_bounds(self, variable_name: str) -> tuple[float, float]:
        self._check_problem_loaded()
        if self._solver_problem is None:
            msg = "CPLEX problem not initialized."
            raise SolverError(msg)

        if variable_name not in self._var_map:
            msg = f"Variable '{variable_name}' not found in CPLEX model map."
            raise SolverError(msg, solver_name="cplex")

        var_idx = self._var_map[variable_name]
        try:
            lb = self._solver_problem.variables.get_lower_bounds(var_idx)
            ub = self._solver_problem.variables.get_upper_bounds(var_idx)
            return (lb, ub)
        except CplexError as e:
            msg = f"CPLEX error getting bounds for variable '{variable_name}': {e}"
            raise SolverError(msg, solver_name="cplex") from e

    def change_constraint_bounds(
        self,
        constraint_name: str,
        lb: float | None = None,
        ub: float | None = None,
        *,
        update_problem: bool = True,
    ) -> None:
        self._sync_snapshot = None
        self._check_problem_loaded()
        if self._solver_problem is None:
            msg = "CPLEX problem not initialized."
            raise SolverError(msg)

        name_upper_suffix = "_upper_range_split"
        name_lower_suffix = "_lower_range_split"

        sense_to_set: str | None = None
        rhs_to_set: float | None = None

        is_originally_split_range = (
            f"{constraint_name}{name_upper_suffix}" in self._constr_map
            and f"{constraint_name}{name_lower_suffix}" in self._constr_map
        )

        try:
            if is_originally_split_range:
                idx_upper = self._constr_map[f"{constraint_name}{name_upper_suffix}"]
                idx_lower = self._constr_map[f"{constraint_name}{name_lower_suffix}"]

                if lb is not None and ub is not None and abs(lb - ub) < EPSILON:
                    self._solver_problem.linear_constraints.set_senses(idx_upper, "E")
                    self._solver_problem.linear_constraints.set_rhs(idx_upper, lb)
                    self._solver_problem.linear_constraints.delete(idx_lower)
                    self._constr_map[constraint_name] = idx_upper
                    del self._constr_map[f"{constraint_name}{name_upper_suffix}"]
                    del self._constr_map[f"{constraint_name}{name_lower_suffix}"]
                else:
                    if ub is not None:
                        self._solver_problem.linear_constraints.set_senses(
                            idx_upper, "L"
                        )
                        self._solver_problem.linear_constraints.set_rhs(idx_upper, ub)
                    if lb is not None:
                        self._solver_problem.linear_constraints.set_senses(
                            idx_lower, "G"
                        )
                        self._solver_problem.linear_constraints.set_rhs(idx_lower, lb)
            elif constraint_name in self._constr_map:
                constr_idx = self._constr_map[constraint_name]

                if lb is not None and ub is not None and abs(lb - ub) < EPSILON:
                    sense_to_set = "E"
                    rhs_to_set = lb
                elif ub is not None and (lb is None or lb <= -cplex.infinity):  # type: ignore
                    sense_to_set = "L"
                    rhs_to_set = ub
                elif lb is not None and (ub is None or ub >= cplex.infinity):  # type: ignore
                    sense_to_set = "G"
                    rhs_to_set = lb
                elif lb is not None and ub is not None:
                    logger.warning(
                        f"Changing non-ranged constraint '{constraint_name}' to a true range [{lb}, {ub}] "
                        "requires adding a new constraint. This method will only set one side or convert to equality."
                    )
                    current_sense = self._solver_problem.linear_constraints.get_senses(
                        constr_idx
                    )
                    current_rhs = self._solver_problem.linear_constraints.get_rhs(
                        constr_idx
                    )
                    if current_sense == "L" and lb > current_rhs:
                        sense_to_set = "G"
                        rhs_to_set = lb
                    elif (current_sense == "G" and ub < current_rhs) or ub is not None:
                        sense_to_set = "L"
                        rhs_to_set = ub
                    elif lb is not None:
                        sense_to_set = "G"
                        rhs_to_set = lb

                if sense_to_set is not None and rhs_to_set is not None:
                    self._solver_problem.linear_constraints.set_senses(
                        constr_idx, sense_to_set
                    )
                    self._solver_problem.linear_constraints.set_rhs(
                        constr_idx, rhs_to_set
                    )
            else:
                msg = f"Constraint '{constraint_name}' not found in CPLEX model map."
                raise SolverError(
                    msg,
                    solver_name="cplex",
                )

        except CplexError as e:
            msg = f"CPLEX error changing bounds for constraint '{constraint_name}': {e}"
            raise SolverError(
                msg,
                solver_name="cplex",
            ) from e

    def change_objective_coefficient(
        self,
        variable_name: str,
        coefficient: float,
        *,
        update_problem: bool = True,
    ) -> None:
        self._sync_snapshot = None
        self._check_problem_loaded()
        if self._solver_problem is None:
            msg = "CPLEX problem not initialized."
            raise SolverError(msg)
        if variable_name not in self._var_map:
            msg = f"Variable '{variable_name}' not found for objective coefficient change."
            raise SolverError(
                msg,
                solver_name="cplex",
            )

        var_idx = self._var_map[variable_name]
        try:
            self._solver_problem.objective.set_linear(var_idx, coefficient)
        except CplexError as e:
            msg = (
                f"CPLEX error changing objective coefficient for '{variable_name}': {e}"
            )
            raise SolverError(
                msg,
                solver_name="cplex",
            ) from e

    def change_objective_direction(
        self, direction: str, *, update_problem: bool = True
    ) -> None:
        self._sync_snapshot = None
        self._check_problem_loaded()
        if self._solver_problem is None:
            msg = "CPLEX problem not initialized."
            raise SolverError(msg)
        if direction.lower() not in ["min", "max"]:
            msg = "Objective direction must be 'min' or 'max'."
            raise ValueError(msg)

        new_sense = (
            self._solver_problem.objective.sense.maximize
            if direction.lower() == "max"
            else self._solver_problem.objective.sense.minimize
        )
        try:
            self._solver_problem.objective.set_sense(new_sense)
        except CplexError as e:
            msg = f"CPLEX error changing objective direction: {e}"
            raise SolverError(msg, solver_name="cplex") from e

    def sync_from_abstract(self, abstract_problem: AbstractOptimizationProblem) -> None:
        """Synchronize variable bounds only, after a complete declaration guard.

        All row/objective/indicator/SOS definitions must match the last abstract
        build. Unsupported edits fail before native writes. Use explicit update
        APIs or rebuild for other operations; raw native edits are not tracked.
        """
        self._check_problem_loaded()
        snapshot = validate_sync(
            abstract_problem, getattr(self, "_sync_snapshot", None), backend="cplex"
        )
        if set(self._var_map) != {v.name for v in abstract_problem.variables}:
            raise SolverError(
                "Native variable map differs from the abstract snapshot; rebuild required.",
                solver_name="cplex",
            )
        variables = list(abstract_problem.variables)
        indices = [self._var_map[v.name] for v in variables]
        self._sync_snapshot = None
        try:
            if indices:
                self._solver_problem.variables.set_lower_bounds(
                    list(zip(indices, [v.lb for v in variables], strict=True))
                )
                self._solver_problem.variables.set_upper_bounds(
                    list(zip(indices, [v.ub for v in variables], strict=True))
                )
        except CplexError as error:
            raise SolverError(
                f"CPLEX synchronization failed; rebuild before reuse: {error}",
                solver_name="cplex",
            ) from error
        self._sync_snapshot = snapshot
