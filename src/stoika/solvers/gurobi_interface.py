# src/stoika/solvers/gurobi_interface.py
"""Implements the SolverInterface for Gurobi."""

from __future__ import annotations

from collections.abc import Sequence
import json
import logging
import os
import tempfile
import time
from typing import TYPE_CHECKING, Any, Literal, cast

from .config import DEFAULT_MILP_CONFIG, SolverConfig
from .gurobi_fva_worker import _gurobi_fva_worker_task
from ._sync_contract import declaration_snapshot, row_kind, validate_sync

if TYPE_CHECKING:
    from stoika.optim.problem import AbstractOptimizationProblem
    import gurobipy as gp

try:
    import gurobipy as gp_runtime
    from gurobipy import GRB as GRB_RUNTIME

    GUROBI_AVAILABLE = True
    gp = gp_runtime  # type: ignore[assignment]
    GRB = GRB_RUNTIME  # type: ignore[assignment]
except ImportError:
    GUROBI_AVAILABLE = False

    # Define placeholders for MyPy if gurobipy is not installed
    class _GRBPlaceholder:
        CONTINUOUS = "C"
        BINARY = "B"
        INTEGER = "I"
        LOADED = 1
        OPTIMAL = 2
        INFEASIBLE = 3
        INF_OR_UNBD = 4
        UNBOUNDED = 5
        CUTOFF = 6
        ITERATION_LIMIT = 7
        NODE_LIMIT = 8
        TIME_LIMIT = 9
        SOLUTION_LIMIT = 10
        INTERRUPTED = 11
        NUMERIC = 12
        SUBOPTIMAL = 13
        INPROGRESS = 14
        USER_OBJ_LIMIT = 15
        MAXIMIZE = -1
        MINIMIZE = 1
        LESS_EQUAL = "<"
        GREATER_EQUAL = ">"
        EQUAL = "="
        GENCONSTR_INDICATOR = 0

        class Attr:
            LB = "LB"
            UB = "UB"

    GRB = cast("Any", _GRBPlaceholder)
    gp = cast("Any", None)


from stoika.utils.exceptions import SolverError
from stoika.utils.numerics import EPSILON

from .interface import SolverInterface
from .solution import Solution

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())

# ---------------------------------------------------------------------------
# LP-format reserved keywords. A variable or constraint whose *exact* name is
# one of these collides with an LP section/keyword token: Gurobi's LP WRITER
# emits the name unescaped, but its own LP READER then mis-parses it as a
# section header and fails ("Incomplete constraint" -> "Unable to read file").
# This bit the honeybee-gut models, which carry a reaction literally named
# ``St`` (sulfur transport) — ``St`` is the LP abbreviation for "Subject To",
# so every spawned scan/VVA worker that read the master problem from disk
# crashed, the crash was swallowed, and reactions were silently dropped.
#
# We round-trip-protect by renaming any colliding Var/Constr to
# ``_LPKW_SAFE_PREFIX + name`` *only in the on-disk file*: write_to_file()
# applies the alias, writes, then restores the live names; build_problem_from_file()
# strips the prefix after reading so callers always see the original names.
# The transform is a deterministic, reversible identity for the overwhelming
# majority of models (those with no keyword-colliding names), so it cannot
# regress the working E. coli / yeast paths. MPS uses the same code path
# harmlessly (the alias is a valid name there too).
_LPKW_SAFE_PREFIX = "LPKWSAFE_"
_LP_RESERVED_KEYWORDS = frozenset(
    {
        # objective section
        "max", "maximize", "maximise", "min", "minimize", "minimise",
        # constraints section
        "subject", "to", "such", "that", "st", "s.t.", "st.",
        # bounds / variable-type sections
        "bounds", "bound", "binary", "binaries", "bin", "general", "generals",
        "gen", "integer", "integers", "int", "semi-continuous", "semis",
        "semi", "sos",
        # bound literals / terminators
        "free", "infinity", "inf", "end",
    }
)


def _is_lp_reserved(name: str) -> bool:
    """True if ``name`` collides exactly (case-insensitively) with an LP keyword."""
    return name.lower() in _LP_RESERVED_KEYWORDS


# ---------------------------------------------------------------------------
# Optional per-solve MILP trace (2026-08-06).
#
# ``optimize()`` is the single choke point every LP/MILP in this codebase
# passes through — the analysis layer builds problems and calls it directly,
# not via any shared helper — so instrumenting it here is the only way to get
# a *uniform* solve counter across methods that expose wildly different native
# statistics (``n_milp_solves`` exists on 4 of the 14 methods of a
# separate benchmark).
#
# Contract: when ``STOIKA_MILP_TRACE_DIR`` is set, every optimize() call
# appends one JSON object per line to ``<dir>/milp_trace_<pid>.jsonl``. Because
# ProcessPoolExecutor uses *spawn* and spawn inherits the environment,
# grandchild worker processes trace themselves into their own pid-tagged file —
# the case a worker-side monkeypatch cannot reach. When the variable is unset
# the whole feature is one dict lookup and nothing else.
#
# Tracing NEVER raises into the solve: a broken trace (unwritable dir, missing
# Gurobi attribute) is swallowed and the Solution is returned regardless.
MILP_TRACE_ENV_VAR = "STOIKA_MILP_TRACE_DIR"

GUROBI_VAR_TYPES = {
    "continuous": GRB.CONTINUOUS,
    "binary": GRB.BINARY,
    "integer": GRB.INTEGER,
}


def _gurobi_sense(sense: str) -> Any:
    """Map portable sense strings to Gurobi sense constants."""
    if sense == "<=":
        return GRB.LESS_EQUAL
    if sense == ">=":
        return GRB.GREATER_EQUAL
    if sense == "==":
        return GRB.EQUAL
    msg = f"Unsupported indicator-constraint sense: {sense!r}"
    raise ValueError(msg)


GUROBI_STATUS_MAP = {
    GRB.OPTIMAL: "optimal",
    GRB.INFEASIBLE: "infeasible",
    GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    GRB.CUTOFF: "cutoff",
    GRB.ITERATION_LIMIT: "iteration_limit",
    GRB.NODE_LIMIT: "node_limit",
    GRB.TIME_LIMIT: "time_limit",
    GRB.SOLUTION_LIMIT: "solution_limit",
    GRB.INTERRUPTED: "interrupted",
    GRB.NUMERIC: "numeric_error",
    GRB.USER_OBJ_LIMIT: "objective_limit",
    GRB.UNBOUNDED: "unbounded",
    GRB.SUBOPTIMAL: "suboptimal",
    GRB.LOADED: "loaded",
}


class GurobiInterface(SolverInterface):
    """
    Solver interface for Gurobi Optimizer.
    """

    def __init__(
        self: "GurobiInterface", model_name: str = "gurobi_pytfa_model"
    ) -> None:
        super().__init__(model_name)
        if not GUROBI_AVAILABLE:
            msg = "GurobiPy not found. Please install Gurobi and gurobipy."
            raise ImportError(msg)
        self._solver_problem: gp.Model = gp.Model(name=self.model_name)
        self._solver_problem.setParam(
            "OutputFlag", DEFAULT_MILP_CONFIG.output_verbosity_level or 0
        )
        self._var_map: dict[str, gp.Var] = {}
        self._constr_map: dict[str, gp.Constr] = {}
        self._indicator_map: dict[str, Any] = {}
        # Track constraint types for efficient updates
        self._ranged_constraints: set[str] = set()
        self._sync_snapshot: dict[str, Any] | None = None
        logger.info("GurobiInterface initialized for model '%s'.", self.model_name)

    def _check_problem_loaded(self: "GurobiInterface") -> None:
        if not self._problem_loaded or self._solver_problem is None:
            msg = "No problem loaded or built in the Gurobi solver instance."
            raise SolverError(
                msg,
                solver_name="gurobi",
            )

    def build_problem_from_abstract(
        self: "GurobiInterface",
        abstract_problem: AbstractOptimizationProblem,
        config: SolverConfig | None = None,
    ) -> None:
        if not GUROBI_AVAILABLE:
            msg = "GurobiPy is not available."
            raise ImportError(msg)

        self.clear_problem()
        self._solver_problem.ModelName = abstract_problem.name
        self._solver_problem.setParam("OutputFlag", 0)

        # Add variables
        for var_def in abstract_problem.variables:
            gurobi_type = GUROBI_VAR_TYPES.get(var_def.type, GRB.CONTINUOUS)
            try:
                var = self._solver_problem.addVar(
                    lb=var_def.lb,
                    ub=var_def.ub,
                    vtype=gurobi_type,
                    name=var_def.name,
                )
                self._var_map[var_def.name] = var
            except gp.GurobiError as e:
                msg = f"Gurobi error adding variable '{var_def.name}': {e}"
                raise SolverError(msg, solver_name="gurobi") from e

        # Add constraints
        for constr_def in abstract_problem.constraints:
            expr = gp.LinExpr()
            for var_name, coeff in constr_def.expression.items():
                if var_name not in self._var_map:
                    msg = (
                        f"Variable '{var_name}' in constraint '{constr_def.name}' "
                        "not found in solver model."
                    )
                    raise SolverError(msg, solver_name="gurobi")
                expr.addTerms(coeff, self._var_map[var_name])

            try:
                constr: Any
                if abs(constr_def.lb - constr_def.ub) < EPSILON:  # Equality
                    constr = self._solver_problem.addConstr(
                        expr == constr_def.lb, name=constr_def.name
                    )
                elif constr_def.lb > -float("inf") and constr_def.ub < float(
                    "inf"
                ):  # Ranged
                    constr = self._solver_problem.addRange(
                        expr, constr_def.lb, constr_def.ub, name=constr_def.name
                    )
                    self._ranged_constraints.add(constr_def.name)
                elif constr_def.ub < float("inf"):  # expr <= ub
                    constr = self._solver_problem.addConstr(
                        expr <= constr_def.ub, name=constr_def.name
                    )
                elif constr_def.lb > -float("inf"):  # expr >= lb
                    constr = self._solver_problem.addConstr(
                        expr >= constr_def.lb, name=constr_def.name
                    )
                else:
                    logger.warning(
                        "Constraint %s is unbounded, skipping.", constr_def.name
                    )
                    continue
                self._constr_map[constr_def.name] = constr
            except gp.GurobiError as e:
                msg = f"Gurobi error adding constraint '{constr_def.name}': {e}"
                raise SolverError(msg, solver_name="gurobi") from e

        # Set objective. Always start with the linear part; if a
        # quadratic part is present (Worker 19, 2026-05-19 — for L2
        # tiebreak in compute_stoichiometric_lump), promote to QuadExpr.
        lin_expr = gp.LinExpr()
        for var_name, coeff in abstract_problem.objective.expression.items():
            if var_name not in self._var_map:
                msg = f"Variable '{var_name}' in objective not found in solver model."
                raise SolverError(msg, solver_name="gurobi")
            lin_expr.addTerms(coeff, self._var_map[var_name])

        obj_expr: gp.LinExpr | gp.QuadExpr
        if abstract_problem.objective.is_quadratic:
            quad_expr = gp.QuadExpr(lin_expr)
            for (v1, v2), q_coeff in (
                abstract_problem.objective.quadratic_expression.items()
            ):
                if v1 not in self._var_map:
                    msg = (
                        f"Variable {v1!r} in quadratic objective term "
                        f"({v1!r}, {v2!r}) not found in solver model."
                    )
                    raise SolverError(msg, solver_name="gurobi")
                if v2 not in self._var_map:
                    msg = (
                        f"Variable {v2!r} in quadratic objective term "
                        f"({v1!r}, {v2!r}) not found in solver model."
                    )
                    raise SolverError(msg, solver_name="gurobi")
                quad_expr.add(
                    self._var_map[v1] * self._var_map[v2] * float(q_coeff),
                )
            obj_expr = quad_expr
        else:
            obj_expr = lin_expr

        gurobi_direction = (
            GRB.MAXIMIZE
            if abstract_problem.objective.direction == "max"
            else GRB.MINIMIZE
        )
        try:
            self._solver_problem.setObjective(obj_expr, sense=gurobi_direction)
        except gp.GurobiError as e:
            msg = f"Gurobi error setting objective: {e}"
            raise SolverError(msg, solver_name="gurobi") from e

        # Mark the model as loaded before optional SOS/config operations.
        # Those paths may call helpers that validate `_problem_loaded`.
        self._solver_problem.update()
        self._problem_loaded = True

        # Add indicator constraints natively — avoids user-chosen Big-M and
        # dramatically improves the dynamic range of the constraint matrix.
        if abstract_problem.indicator_constraints:
            logger.info(
                "Adding %d indicator constraint(s) to Gurobi model.",
                len(abstract_problem.indicator_constraints),
            )
            for ind_def in abstract_problem.indicator_constraints:
                try:
                    self.add_indicator_constraint(
                        name=ind_def.name,
                        binary_variable=ind_def.binary_variable,
                        active_value=ind_def.active_value,
                        expression_map=ind_def.expression,
                        sense=ind_def.sense,
                        rhs=ind_def.rhs,
                        update_problem=False,
                    )
                except gp.GurobiError as e:
                    msg = (
                        f"Gurobi error adding indicator constraint "
                        f"'{ind_def.name}': {e}"
                    )
                    raise SolverError(msg, solver_name="gurobi") from e

        # Add SOS constraints
        if (
            hasattr(abstract_problem, "sos_constraints")
            and abstract_problem.sos_constraints
        ):
            logger.info(
                f"Adding {len(abstract_problem.sos_constraints)} SOS constraints to Gurobi model."
            )
            for sos_def in abstract_problem.sos_constraints:
                try:
                    self.add_sos_constraint(
                        name=sos_def.name or f"sos_{len(sos_def.variables)}",
                        sos_type=sos_def.sos_type,
                        variable_names=sos_def.variables,
                        weights=sos_def.weights,
                        update_problem=False,
                    )
                    if sos_def.name:
                        logger.debug(
                            f"  Added SOS{sos_def.sos_type} constraint: {sos_def.name}"
                        )
                except KeyError as e:
                    msg = f"Variable name '{e.args[0]}' in SOS constraint '{sos_def.name}' not found in the model."
                    raise SolverError(msg, solver_name="gurobi")
                except gp.GurobiError as e:
                    msg = f"Gurobi error adding SOS constraint '{sos_def.name}': {e}"
                    raise SolverError(msg, solver_name="gurobi") from e

        # Apply config
        if config:
            is_milp = any(
                v.type in ["binary", "integer"] for v in abstract_problem.variables
            )
            params_to_set = config.get_solver_params(
                solver_name="gurobi", is_milp=is_milp
            )

            if params_to_set:
                logger.info(
                    f"Applying SolverConfig to Gurobi problem '{abstract_problem.name}': {params_to_set}"
                )
                for name, value in params_to_set.items():
                    try:
                        self.set_parameter(name, value)
                    except Exception as e:
                        logger.warning(
                            f"SolverConfig: Could not set Gurobi param {name}={value}: {e}"
                        )
        else:
            is_milp = any(
                v.type in ["binary", "integer"] for v in abstract_problem.variables
            )
            default_config_to_use = DEFAULT_MILP_CONFIG if is_milp else DEFAULT_MILP_CONFIG
            params_to_set = default_config_to_use.get_solver_params(
                solver_name="gurobi", is_milp=is_milp
            )
            if params_to_set:
                logger.info(
                    f"Applying DEFAULT SolverConfig ({'MILP' if is_milp else 'LP'}) to Gurobi problem '{abstract_problem.name}': {params_to_set}"
                )
                for name, value in params_to_set.items():
                    try:
                        self.set_parameter(name, value)
                    except Exception as e:
                        logger.warning(
                            f"SolverConfig (default): Could not set {name}={value}: {e}"
                        )

        self._solver_problem.update()
        self._sync_snapshot = declaration_snapshot(abstract_problem)
        logger.info(
            "Gurobi problem '%s' built from abstract problem.", abstract_problem.name
        )

    def add_variable(
        self: "GurobiInterface",
        name: str,
        lb: float,
        ub: float,
        var_type: str = "continuous",
        *,
        update_problem: bool = True,
    ) -> Any:
        self._sync_snapshot = None
        if not self._problem_loaded or self._solver_problem is None:
            if self._solver_problem is None:
                self._solver_problem = gp.Model(name=self.model_name)
                self._solver_problem.setParam("OutputFlag", 0)
            self._problem_loaded = True

        gurobi_type = GUROBI_VAR_TYPES.get(var_type, GRB.CONTINUOUS)
        try:
            var = self._solver_problem.addVar(
                lb=lb, ub=ub, vtype=gurobi_type, name=name
            )
            self._var_map[name] = var
            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            msg = f"Gurobi error adding variable '{name}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e
        return var

    def add_constraint(
        self: "GurobiInterface",
        name: str,
        expression_map: dict[str, float],
        lb: float,
        ub: float,
        *,
        update_problem: bool = True,
    ) -> Any:
        self._sync_snapshot = None
        self._check_problem_loaded()
        expr = gp.LinExpr()
        for var_name, coeff in expression_map.items():
            if var_name not in self._var_map:
                msg = f"Variable '{var_name}' for constraint '{name}' not found."
                raise SolverError(msg, solver_name="gurobi")
            expr.addTerms(coeff, self._var_map[var_name])

        constr = None
        try:
            if abs(lb - ub) < EPSILON:
                constr = self._solver_problem.addConstr(expr == lb, name=name)
            elif lb > -float("inf") and ub < float("inf"):
                constr = self._solver_problem.addRange(expr, lb, ub, name=name)
                self._ranged_constraints.add(name)
            elif ub < float("inf"):
                constr = self._solver_problem.addConstr(expr <= ub, name=name)
            elif lb > -float("inf"):
                constr = self._solver_problem.addConstr(expr >= lb, name=name)
            else:
                logger.warning(
                    "Constraint %s is effectively unbounded, not adding to Gurobi.",
                    name,
                )
                return None

            self._constr_map[name] = constr
            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            msg = f"Gurobi error adding constraint '{name}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e
        return constr

    def add_sos_constraint(
        self: "GurobiInterface",
        name: str,
        sos_type: int,
        variable_names: Sequence[str],
        weights: Sequence[float] | None = None,
        *,
        update_problem: bool = True,
    ) -> Any:
        self._sync_snapshot = None
        self._check_problem_loaded()
        if sos_type not in (1, 2):
            raise SolverError(f"Unsupported SOS type: {sos_type}", solver_name="gurobi")

        try:
            sos_vars = []
            for v in variable_names:
                if v not in self._var_map:
                    raise SolverError(
                        f"Variable '{v}' not found for SOS '{name}'.",
                        solver_name="gurobi",
                    )
                sos_vars.append(self._var_map[v])

            if weights is not None and len(weights) != len(sos_vars):
                raise SolverError(
                    f"SOS '{name}' weights length != variables length.",
                    solver_name="gurobi",
                )

            self._solver_problem.addSOS(
                sos_type, sos_vars, list(weights) if weights else []
            )
            if update_problem:
                self._solver_problem.update()
            return name
        except gp.GurobiError as e:
            raise SolverError(
                f"Gurobi error adding SOS '{name}': {e}",
                solver_name="gurobi",
            ) from e

    def add_indicator_constraint(
        self: "GurobiInterface",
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
        if binary_variable not in self._var_map:
            raise SolverError(
                f"Binary variable '{binary_variable}' for indicator '{name}' "
                "not found in the Gurobi model.",
                solver_name="gurobi",
            )

        bin_var = self._var_map[binary_variable]
        lhs = gp.LinExpr()
        for var_name, coeff in expression_map.items():
            if var_name not in self._var_map:
                raise SolverError(
                    f"Variable '{var_name}' for indicator '{name}' not found "
                    "in the Gurobi model.",
                    solver_name="gurobi",
                )
            lhs.addTerms(coeff, self._var_map[var_name])

        try:
            gen_constr = self._solver_problem.addGenConstrIndicator(
                bin_var,
                int(active_value),
                lhs,
                _gurobi_sense(sense),
                float(rhs),
                name=name,
            )
            self._indicator_map[name] = gen_constr
            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            raise SolverError(
                f"Gurobi error adding indicator constraint '{name}': {e}",
                solver_name="gurobi",
            ) from e
        return gen_constr

    def remove_constraint(self: "GurobiInterface", constraint_name: str) -> None:
        self._sync_snapshot = None
        self._check_problem_loaded()
        constr = self._constr_map.get(constraint_name)
        if constr is None:
            # Maybe it's an indicator constraint
            gen_constr = self._indicator_map.get(constraint_name)
            if gen_constr is None:
                return
            try:
                self._solver_problem.remove(gen_constr)
                self._solver_problem.update()
                self._indicator_map.pop(constraint_name, None)
            except gp.GurobiError as e:
                raise SolverError(
                    f"Gurobi error removing indicator constraint "
                    f"'{constraint_name}': {e}",
                    solver_name="gurobi",
                ) from e
            return
        try:
            self._solver_problem.remove(constr)
            self._solver_problem.update()
            self._constr_map.pop(constraint_name, None)
            self._ranged_constraints.discard(constraint_name)
        except gp.GurobiError as e:
            raise SolverError(
                f"Gurobi error removing constraint '{constraint_name}': {e}",
                solver_name="gurobi",
            ) from e

    def set_objective(
        self: "GurobiInterface",
        expression_map: dict[str, float],
        direction: str,
        *,
        update_problem: bool = True,
    ) -> None:
        self._sync_snapshot = None
        self._check_problem_loaded()
        obj_expr = gp.LinExpr()
        for var_name, coeff in expression_map.items():
            if var_name not in self._var_map:
                msg = f"Variable '{var_name}' for objective not found."
                raise SolverError(msg, solver_name="gurobi")
            obj_expr.addTerms(coeff, self._var_map[var_name])

        gurobi_direction = GRB.MAXIMIZE if direction == "max" else GRB.MINIMIZE
        try:
            self._solver_problem.setObjective(obj_expr, sense=gurobi_direction)
            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            msg = f"Gurobi error setting objective: {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    def _append_milp_trace(
        self: "GurobiInterface",
        trace_dir: str,
        t_start: float,
        wall_sec: float,
        solution: "Solution | None",
    ) -> None:
        """Append one JSON line describing the solve that just finished.

        Called only when :data:`MILP_TRACE_ENV_VAR` is set. Every attribute
        read is defensive: the record is diagnostics, never a dependency of
        the solve.
        """
        gm = self._solver_problem
        rec: dict[str, Any] = {
            "t_start_unix": t_start,
            "wall_sec": wall_sec,
            "gurobi_runtime": None,
            "status": solution.status if solution is not None else "exception",
            "is_mip": None,
            "n_vars": None,
            "n_bin": None,
            "n_constrs": None,
            "obj": None,
            # The BOUND, not just the incumbent.  Without it a trace cannot
            # say how far from optimal a time-limited solve stopped, which is
            # the difference between "a longer limit would close this" and "a
            # longer limit is wasted" -- and, on a `status="optimal"` record,
            # it is what makes an INVALID bound visible at all.  The interface
            # already retrieves ObjBound below; it simply was not written here.
            "best_bound": None,
            "mip_gap_abs": None,
        }
        for key, attr in (
            ("gurobi_runtime", "Runtime"),
            ("is_mip", "IsMIP"),
            ("n_vars", "NumVars"),
            ("n_bin", "NumBinVars"),
            ("n_constrs", "NumConstrs"),
        ):
            try:
                rec[key] = getattr(gm, attr)
            except Exception:  # noqa: BLE001, S110 — attr undefined on some exits
                pass
        rec["is_mip"] = None if rec["is_mip"] is None else bool(rec["is_mip"])
        if solution is not None and solution.objective_value is not None:
            rec["obj"] = float(solution.objective_value)
        try:
            rec["best_bound"] = float(gm.ObjBound)
        except Exception:  # noqa: BLE001, S110 — undefined without an incumbent
            pass
        if rec["obj"] is not None and rec["best_bound"] is not None:
            rec["mip_gap_abs"] = abs(rec["best_bound"] - rec["obj"])

        path = os.path.join(trace_dir, f"milp_trace_{os.getpid()}.jsonl")
        os.makedirs(trace_dir, exist_ok=True)
        # Line-buffered append: one json.dumps per solve, no shared handle, so
        # concurrent workers never interleave (each writes its own pid file).
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, default=str) + "\n")

    def optimize(self: "GurobiInterface") -> Solution:
        # Fast path: one dict lookup when tracing is off, then the untouched
        # 2026-05 implementation. See MILP_TRACE_ENV_VAR above.
        trace_dir = os.environ.get(MILP_TRACE_ENV_VAR)
        if not trace_dir:
            return self._optimize_impl()

        solution: Solution | None = None
        t_start = time.time()
        try:
            solution = self._optimize_impl()
            return solution
        finally:
            wall_sec = time.time() - t_start
            try:
                self._append_milp_trace(trace_dir, t_start, wall_sec, solution)
            except Exception:  # noqa: BLE001 — tracing must never fail a solve
                logger.debug("MILP trace write failed", exc_info=True)

    def slim_optimize(
        self: "GurobiInterface", error_value: float | None = None
    ) -> float | None:
        """Solve and return the objective value ALONE. No primals, no duals.

        ``optimize()`` always extracts the full primal vector, and on an
        optimal LP also the duals and reduced costs. That is the right default
        for this project: the evidence contract wants the assignment so the
        objective can be recomputed from it and the row residual measured, and
        an answer nobody can check is not an answer. But it is O(N) on every
        solve, and there are loops where it buys nothing -- a variability
        analysis pushes one variable and reads one number, 2N times.

        Measured cost of the extraction it skips, one worker, primal simplex:
        1.26x per endpoint on iJO1366 and 1.29x on Recon3D.

        WHEN NOT TO USE THIS. A value returned here has NOT been checked. The
        objective is whatever the solver reported; nothing recomputes it from an
        assignment, nothing measures a row residual or a bound violation, and
        nothing establishes the integrality scope. The panel figures in this
        repository do not use it, and a result quoted in a manuscript should not
        come from it. It exists because the cost is real and a caller who
        knowingly does not need the assignment should not be made to pay it.

        :param error_value: returned instead of raising when the solve does not
            reach a usable status. ``None`` means return ``None``.
        :returns: the objective value, or ``error_value`` when the status is not
            one the solver considers usable.
        """
        if self._solver_problem is None:
            msg = "No problem has been built; call build_problem_from_abstract first."
            raise SolverError(msg)
        self._solver_problem.optimize()
        status = self.get_status()
        if status not in ("optimal", "suboptimal", "time_limit", "objective_limit"):
            return error_value
        try:
            return float(self.get_objective_value())
        except (AttributeError, SolverError):
            return error_value

    def _optimize_impl(self: "GurobiInterface") -> Solution:
        self._check_problem_loaded()
        try:
            self._solver_problem.optimize()
        except gp.GurobiError as e:
            logger.exception("Gurobi optimization error:", exc_info=e)
            try:
                status_code = self._solver_problem.Status
            except gp.GurobiError:
                status_code = -1
            return Solution(
                status=GUROBI_STATUS_MAP.get(status_code, "error"),
                objective_value=None,
                primals={},
                duals={},
                reduced_costs={},
                internal_solution_object=self._solver_problem,
            )

        status = self.get_status()
        obj_val = self.get_objective_value()
        primals = {}
        duals = {}
        reduced_costs = {}

        if status in ["optimal", "suboptimal", "time_limit", "objective_limit"]:
            primals = self.get_primal_values()
            try:
                if status == "optimal" and not self._solver_problem.IsMIP:
                    duals = self.get_dual_values()
                    reduced_costs = self.get_reduced_costs()
            except SolverError as e:
                logger.warning("Could not retrieve duals or reduced costs: %s", e)

        # v8 (2026-05-12): retrieve the MILP best dual bound (Gurobi
        # exposes it as `model.ObjBound` after the solve completes). This
        # was previously not plumbed through the Solution adapter — the
        # caller at persistent_scan.py:1947 did
        # `getattr(sol, "best_bound", None)` which always returned None
        # and rendered as "n/a" in the master-MILP non-optimal warning.
        # Only available on MILPs; LP solves expose `ObjVal` only.
        best_bound: float | None = None
        try:
            if self._solver_problem.IsMIP and self._solver_problem.SolCount > 0:
                # ObjBound is the tightest bound proved by the
                # branch-and-bound tree at termination. On status=optimal
                # this equals ObjVal; on time_limit / objective_limit it
                # is the dual bound on the (yet-unseen) true optimum.
                best_bound = float(self._solver_problem.ObjBound)
        except (gp.GurobiError, AttributeError) as _e:
            # ObjBound is undefined on infeasible / unbounded / no-incumbent
            # exits; treat as None and let the caller decide what to do.
            logger.debug("Could not retrieve ObjBound (status=%s): %s", status, _e)

        # Audit cycle 2026-05-13 (legacy-thermo-audit branch): distinguish
        # "time_limit with valid incumbent" from "time_limit no incumbent".
        # Downstream consumers (e.g. find_alternative_activity_states) treat
        # the first as a usable iter-1 outcome (the incumbent establishes
        # z*; subsequent BestObjStop iterations proceed from there) and the
        # second as a true search failure.
        if status == "time_limit":
            try:
                if self._solver_problem.SolCount > 0:
                    status = "time_limit_feasible"
            except gp.GurobiError:
                pass

        return Solution(
            status=status,
            objective_value=obj_val,
            primals=primals,
            duals=duals,
            reduced_costs=reduced_costs,
            best_bound=best_bound,
            internal_solution_object=self._solver_problem,
        )

    def get_variable_primal(
        self: "GurobiInterface", variable_name: str
    ) -> float | None:
        self._check_problem_loaded()
        if variable_name not in self._var_map:
            logger.warning(
                "Variable '%s' not found in Gurobi model for primal value.",
                variable_name,
            )
            return None
        try:
            if (
                self._solver_problem.Status
                in [GRB.OPTIMAL, GRB.SUBOPTIMAL, GRB.USER_OBJ_LIMIT, GRB.TIME_LIMIT]
                and self._solver_problem.SolCount > 0
            ):
                return float(self._var_map[variable_name].X)
        except gp.GurobiError as e:
            logger.warning(
                "Gurobi error getting primal for variable '%s': %s. Status: %s",
                variable_name,
                e,
                self._solver_problem.Status,
            )
        return None

    def get_primal_values(self: "GurobiInterface") -> dict[str, float]:
        """The full primal assignment, fetched in ONE call into the solver.

        This used to read ``var_obj.X`` once per variable. Each of those is a
        separate crossing into Gurobi's C layer, so the cost was linear in the
        model with a large constant: measured on a frozen iJO1366 TFA problem
        (14,699 variables) it was 17.54 ms against 4.98 ms for gurobipy's own
        batch ``getAttr`` and 12.29 ms for optlang -- i.e. this layer, whose
        entire purpose is to be the thin native path, was the SLOWEST of the
        three at returning a solution.

        ``Model.getAttr(name, objects)`` does the same fetch in a single call.
        The variable objects are passed explicitly, in ``_var_map`` order, so
        the returned mapping is identical key-for-key to what the loop
        produced -- including any LP-reserved-name aliasing -- rather than
        relying on the model's own column order agreeing with it.

        Two behaviours DID change, both narrowing a way to get a wrong answer:

        * Conditions that made a per-element read fail -- a value that is not
          available, an element still pending an update, an object belonging
          to another model -- raised ``AttributeError`` from ``obj.X`` and now
          raise ``gurobipy.GurobiError`` from ``getAttr``. Both are caught
          here, so the failure is reported as a ``SolverError`` instead of an
          ``AttributeError`` escaping the interface.
        * A per-element object from a DIFFERENT model used to return that
          other model's value silently; the batched call rejects it.
        """
        self._check_problem_loaded()
        try:
            if (
                self._solver_problem.Status
                in [GRB.OPTIMAL, GRB.SUBOPTIMAL, GRB.USER_OBJ_LIMIT, GRB.TIME_LIMIT]
                and self._solver_problem.SolCount > 0
            ):
                # list(), never a generator: getAttr returns [] for a
                # generator with no error at all, and zip(strict=True) would
                # then raise ValueError out of a solve.
                columns = list(self._var_map.values())
                return dict(
                    zip(self._var_map,
                        self._solver_problem.getAttr("X", columns),
                        strict=True)
                )
        except (gp.GurobiError, AttributeError, ValueError) as e:
            msg = f"Gurobi error getting primal values: {e}"
            raise SolverError(msg, solver_name="gurobi") from e
        return {}

    def get_dual_values(self: "GurobiInterface") -> dict[str, float]:
        self._check_problem_loaded()
        duals = {}
        try:
            if (
                self._solver_problem.Status == GRB.OPTIMAL
                and not self._solver_problem.IsMIP
            ):
                # one batch fetch, not one crossing per row -- see
                # get_primal_values for the measurement that motivated this.
                # The old loop mutated `duals` entry by entry, so a failure
                # part-way returned a TRUNCATED dual vector that looked
                # complete; the batch either returns all of it or none.
                rows = list(self._constr_map.values())  # list(), not a generator
                duals = dict(
                    zip(self._constr_map,
                        self._solver_problem.getAttr("Pi", rows),
                        strict=True)
                )
        except (gp.GurobiError, ValueError):
            logger.warning(
                "Gurobi error getting dual values. Problem might be MIP, not solved "
                "to optimality, or infeasible/unbounded."
            )
        except AttributeError:
            # Reachable only if _constr_map ever held a non-Constr; the
            # "not available" conditions it used to catch now arrive as
            # gp.GurobiError above.
            logger.warning(
                "Dual values (Pi) could not be read for this model's rows."
            )
        return duals

    def get_reduced_costs(self: "GurobiInterface") -> dict[str, float]:
        self._check_problem_loaded()
        rcs = {}
        try:
            if (
                self._solver_problem.Status == GRB.OPTIMAL
                and not self._solver_problem.IsMIP
            ):
                # one batch fetch, not one crossing per variable. An LP solve
                # pays this path AND get_dual_values AND get_primal_values, so
                # the per-element form cost an LP caller 2N + M crossings.
                # All-or-nothing for the same reason as get_dual_values.
                columns = list(self._var_map.values())  # list(), not a generator
                rcs = dict(
                    zip(self._var_map,
                        self._solver_problem.getAttr("RC", columns),
                        strict=True)
                )
        except (gp.GurobiError, ValueError):
            logger.warning(
                "Gurobi error getting reduced costs. Problem might be MIP, not solved "
                "to optimality, or infeasible/unbounded."
            )
        except AttributeError:
            # See get_dual_values: this branch no longer catches the
            # "not available" conditions, which are gp.GurobiError now.
            logger.warning(
                "Reduced costs (RC) could not be read for this model's columns."
            )
        return rcs

    def get_objective_value(self: "GurobiInterface") -> float | None:
        self._check_problem_loaded()
        try:
            if self._solver_problem.SolCount > 0:
                return float(self._solver_problem.ObjVal)
        except gp.GurobiError as e:
            logger.warning(
                "Gurobi error getting objective value: %s. Status: %s",
                e,
                self._solver_problem.Status,
            )
        return None

    def get_status(self: "GurobiInterface") -> str:
        if self._solver_problem is None:
            return "unloaded"
        try:
            status_code = self._solver_problem.Status
            return GUROBI_STATUS_MAP.get(
                status_code, f"unknown_gurobi_status_{status_code}"
            )
        except gp.GurobiError:
            return "not_solved"

    def write_to_file(self: "GurobiInterface", filepath: str) -> None:
        self._check_problem_loaded()
        # Round-trip-protect any Var/Constr whose name collides with an LP
        # reserved keyword (e.g. a reaction literally named "St"): alias it for
        # the on-disk file, then restore the live name. Does nothing for clean models.
        renamed = self._alias_lp_reserved_names()
        try:
            self._solver_problem.write(filepath)
            logger.info("Gurobi model written to %s", filepath)
        except gp.GurobiError as e:
            msg = f"Gurobi error writing model to file '{filepath}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e
        finally:
            self._restore_lp_reserved_names(renamed)

    def _alias_lp_reserved_names(self: "GurobiInterface") -> list[tuple[Any, str]]:
        """Rename Vars/Constrs whose name is an LP reserved keyword to a safe
        aliased form for serialisation. Returns ``[(obj, original_name), ...]``
        so :meth:`_restore_lp_reserved_names` can put the live names back.
        Returns an empty list (and does nothing) when no name collides."""
        renamed: list[tuple[Any, str]] = []
        try:
            for v in self._solver_problem.getVars():
                nm = v.VarName
                if _is_lp_reserved(nm):
                    v.VarName = _LPKW_SAFE_PREFIX + nm
                    renamed.append((v, nm))
            for c in self._solver_problem.getConstrs():
                nm = c.ConstrName
                if _is_lp_reserved(nm):
                    c.ConstrName = _LPKW_SAFE_PREFIX + nm
                    renamed.append((c, nm))
        except gp.GurobiError as e:  # pragma: no cover - defensive
            logger.warning("LP-keyword aliasing skipped (Gurobi error): %s", e)
            self._restore_lp_reserved_names(renamed)
            return []
        if renamed:
            self._solver_problem.update()
            logger.info(
                "Aliased %d LP-keyword-colliding name(s) for serialisation "
                "(e.g. %r); originals restored in-memory after write.",
                len(renamed),
                renamed[0][1],
            )
        return renamed

    def _restore_lp_reserved_names(
        self: "GurobiInterface", renamed: list[tuple[Any, str]]
    ) -> None:
        """Restore the original (pre-alias) names recorded by
        :meth:`_alias_lp_reserved_names` on the live model."""
        if not renamed:
            return
        for obj, original in renamed:
            try:
                if hasattr(obj, "VarName"):
                    obj.VarName = original
                else:
                    obj.ConstrName = original
            except gp.GurobiError:  # pragma: no cover - defensive
                pass
        self._solver_problem.update()

    def _dealias_lp_reserved_names(self: "GurobiInterface") -> None:
        """Strip the ``_LPKW_SAFE_PREFIX`` from any Var/Constr name on a model
        just read from disk, restoring the original (keyword-colliding) names.
        Reverses :meth:`_alias_lp_reserved_names`. Does nothing when nothing is aliased
        (the common case), so it never touches clean models."""
        if self._solver_problem is None:
            return
        changed = False
        try:
            for v in self._solver_problem.getVars():
                if v.VarName.startswith(_LPKW_SAFE_PREFIX):
                    v.VarName = v.VarName[len(_LPKW_SAFE_PREFIX):]
                    changed = True
            for c in self._solver_problem.getConstrs():
                if c.ConstrName.startswith(_LPKW_SAFE_PREFIX):
                    c.ConstrName = c.ConstrName[len(_LPKW_SAFE_PREFIX):]
                    changed = True
        except gp.GurobiError as e:  # pragma: no cover - defensive
            logger.warning("LP-keyword de-aliasing skipped (Gurobi error): %s", e)
            return
        if changed:
            self._solver_problem.update()

    def get_solver_name(self: "GurobiInterface") -> str:
        return "gurobi"

    def set_parameter(self: "GurobiInterface", param_name: str, value: Any) -> None:
        if self._solver_problem is None:
            msg = "Gurobi model not initialized to set parameter."
            raise SolverError(msg, solver_name="gurobi")
        try:
            self._solver_problem.setParam(param_name, value)
        except gp.GurobiError as e:
            msg = f"Gurobi error setting parameter '{param_name}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    def get_version(self: "GurobiInterface") -> tuple[int, ...]:
        """The Gurobi library version, for run provenance.

        Recorded alongside the effective parameter readback: a tolerance means
        nothing without the solver that interpreted it.
        """
        try:
            return tuple(gp.gurobi.version())
        except Exception as e:  # noqa: BLE001
            msg = f"Gurobi error reading the library version: {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    def get_parameter(self: "GurobiInterface", param_name: str) -> Any:
        if self._solver_problem is None:
            msg = "Gurobi model not initialized to get parameter."
            raise SolverError(msg, solver_name="gurobi")
        try:
            return self._solver_problem.getParamInfo(param_name)[2]
        except gp.GurobiError as e:
            msg = f"Gurobi error getting parameter '{param_name}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    def clear_problem(self: "GurobiInterface") -> None:
        self._sync_snapshot = None
        if self._solver_problem is not None:
            pass
        self._solver_problem = gp.Model(name=self.model_name)
        self._solver_problem.setParam(
            "OutputFlag", DEFAULT_MILP_CONFIG.output_verbosity_level or 0
        )
        self._var_map = {}
        self._constr_map = {}
        self._indicator_map = {}
        self._ranged_constraints = set()
        self._problem_loaded = False
        logger.debug("GurobiInterface problem cleared and re-initialized.")

    def change_variable_bounds(
        self: "GurobiInterface",
        variable_name: str,
        lb: float | None = None,
        ub: float | None = None,
        *,
        update_problem: bool = True,
    ) -> None:
        self._check_problem_loaded()
        if variable_name not in self._var_map:
            msg = f"Variable '{variable_name}' not found in Gurobi model."
            raise SolverError(msg, solver_name="gurobi")
        var = self._var_map[variable_name]
        try:
            if lb is not None:
                var.setAttr(GRB.Attr.LB, lb)
            if ub is not None:
                var.setAttr(GRB.Attr.UB, ub)
            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            msg = f"Gurobi error changing bounds for variable '{variable_name}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    # --- NEW METHOD ADDED HERE ---
    def get_variable_bounds(self, variable_name: str) -> tuple[float, float]:
        self._check_problem_loaded()
        if variable_name not in self._var_map:
            msg = f"Variable '{variable_name}' not found in Gurobi model."
            raise SolverError(msg, solver_name="gurobi")

        var = self._var_map[variable_name]
        try:
            return (var.LB, var.UB)
        except gp.GurobiError as e:
            msg = f"Gurobi error getting bounds for variable '{variable_name}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    def change_constraint_bounds(
        self: "GurobiInterface",
        constraint_name: str,
        lb: float | None = None,
        ub: float | None = None,
        *,
        update_problem: bool = True,
    ) -> None:
        self._sync_snapshot = None
        self._check_problem_loaded()
        if constraint_name not in self._constr_map:
            msg = f"Constraint '{constraint_name}' not found in Gurobi model."
            raise SolverError(msg, solver_name="gurobi")
        constr = self._constr_map[constraint_name]
        try:
            if lb is not None and ub is not None and abs(lb - ub) < EPSILON:
                constr.Sense = GRB.EQUAL
                constr.RHS = lb
            elif ub is not None and (lb is None or lb == -float("inf")):
                constr.Sense = GRB.LESS_EQUAL
                constr.RHS = ub
            elif lb is not None and (ub is None or ub == float("inf")):
                constr.Sense = GRB.GREATER_EQUAL
                constr.RHS = lb
            else:
                logger.warning(
                    "Modifying both bounds of a Gurobi constraint ('%s') to a new "
                    "range is not straightforwardly supported by direct attribute "
                    "changes. This may not work as expected for existing ranged "
                    "constraints.",
                    constraint_name,
                )
                if lb is not None:
                    constr.RHS = lb
                if ub is not None:
                    constr.RHS = ub

            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            msg = (
                f"Gurobi error changing bounds for constraint '{constraint_name}': {e}"
            )
            raise SolverError(msg, solver_name="gurobi") from e

    def change_objective_coefficient(
        self: "GurobiInterface",
        variable_name: str,
        coefficient: float,
        *,
        update_problem: bool = True,
    ) -> None:
        self._check_problem_loaded()
        if variable_name not in self._var_map:
            msg = f"Variable '{variable_name}' not found for objective coefficient change."
            raise SolverError(msg, solver_name="gurobi")
        var = self._var_map[variable_name]
        try:
            var.Obj = coefficient
            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            msg = f"Gurobi error changing objective coefficient for '{variable_name}': {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    def change_objective_direction(
        self: "GurobiInterface", direction: str, *, update_problem: bool = True
    ) -> None:
        self._check_problem_loaded()
        if direction.lower() not in ["min", "max"]:
            msg = "Objective direction must be 'min' or 'max'."
            raise ValueError(msg)
        gurobi_direction = GRB.MAXIMIZE if direction.lower() == "max" else GRB.MINIMIZE
        try:
            self._solver_problem.ModelSense = gurobi_direction
            if update_problem:
                self._solver_problem.update()
        except gp.GurobiError as e:
            msg = f"Gurobi error changing objective direction: {e}"
            raise SolverError(msg, solver_name="gurobi") from e

    def perform_fva_on_reactions(
        self: "GurobiInterface",
        reaction_ids: list[str],
        processes: int | None = None,
        solver_config: SolverConfig | None = None,
        **kwargs: Any,
    ) -> dict[str, tuple[float | None, float | None]]:
        self._check_problem_loaded()
        if not GUROBI_AVAILABLE:
            msg = "GurobiPy is not available for FVA."
            raise ImportError(msg)

        fva_results: dict[str, tuple[float | None, float | None]] = dict.fromkeys(
            reaction_ids, (None, None)
        )

        active_solver_config = (
            solver_config if solver_config is not None else DEFAULT_MILP_CONFIG
        )
        worker_gurobi_params = active_solver_config.get_solver_params(
            solver_name="gurobi", is_milp=False
        )

        for k, v in kwargs.items():
            if hasattr(self._solver_problem.Params, k):
                worker_gurobi_params[k] = v

        # Use the LP format rather than MPS: indicator (general) constraints are
        # serialized via the "General Constraints" section in Gurobi's LP writer,
        # whereas MPS silently drops them.
        with tempfile.NamedTemporaryFile(suffix=".lp", delete=False) as tmp_lp_file:
            tmp_model_filepath = tmp_lp_file.name

        try:
            self.write_to_file(tmp_model_filepath)
            logger.info(
                f"FVA base model written to temporary file: {tmp_model_filepath}"
            )
            tasks = []
            for rxn_id in reaction_ids:
                tasks.append((rxn_id, "min", tmp_model_filepath, worker_gurobi_params))
                tasks.append((rxn_id, "max", tmp_model_filepath, worker_gurobi_params))
            num_processes = processes if processes is not None else os.cpu_count()
            num_processes = (
                min(num_processes, len(tasks))
                if num_processes is not None
                else len(tasks)
            )
            if num_processes == 0 and len(tasks) > 0:
                num_processes = 1

            logger.info(
                f"Running Gurobi FVA with {num_processes} process(es) for {len(tasks)} tasks."
            )
            raw_results: list[float | None] = []
            if num_processes > 0:
                # SPAWN, never fork. This pool is started from a process that
                # holds a live Gurobi environment in ``self._solver_problem``,
                # and fork clones that environment into every child --  a
                # deadlock, then a segfault. ``multiprocessing``
                # defaults to fork on Linux, which is where the long runs
                # execute, so the context is passed rather than assumed.
                # The workers already rebuild their own model from the LP file
                # written above, so they need nothing from the parent.
                from stoika.utils.spawn_pool import spawn_pool

                with spawn_pool(processes=num_processes,
                                purpose="Gurobi FVA") as pool:
                    raw_results = pool.starmap(_gurobi_fva_worker_task, tasks)

            result_idx = 0
            for rxn_id in reaction_ids:
                if result_idx + 1 < len(raw_results):
                    min_flux, max_flux = (
                        raw_results[result_idx],
                        raw_results[result_idx + 1],
                    )
                    fva_results[rxn_id] = (min_flux, max_flux)
                else:
                    logger.warning(
                        f"Not enough results from FVA workers for reaction {rxn_id}. Assigning (None,None)."
                    )
                    fva_results[rxn_id] = (None, None)
                result_idx += 2
        except Exception as e:
            logger.error(f"Error during Gurobi FVA execution: {e}", exc_info=True)
        finally:
            if os.path.exists(tmp_model_filepath):
                try:
                    os.remove(tmp_model_filepath)
                    logger.debug(f"Removed temp FVA file: {tmp_model_filepath}")
                except OSError as e:
                    logger.warning(
                        f"Could not remove temp FVA file {tmp_model_filepath}: {e}"
                    )
        return fva_results

    def get_warm_start(self) -> dict[str, Any]:
        """
        Extracts a MILP warm start from the current Gurobi solution.
        Returns a dictionary of primal values for all variables.
        """
        self._check_problem_loaded()
        warm_start = {}
        try:
            if self._solver_problem.SolCount > 0:
                warm_start = {
                    var.VarName: var.X for var in self._solver_problem.getVars()
                }
        except gp.GurobiError as e:
            logger.warning(
                f"Gurobi error getting warm start: {e}. Returning empty start."
            )
        return warm_start

    def set_warm_start(self, warm_start_basis: dict[str, Any]) -> None:
        """
        Applies a MILP warm start to the Gurobi model by setting the .Start attribute
        for each variable.
        """
        self._check_problem_loaded()
        vars_set = 0
        for name, value in warm_start_basis.items():
            if name in self._var_map:
                try:
                    self._var_map[name].Start = value
                    vars_set += 1
                except (gp.GurobiError, AttributeError) as e:
                    logger.debug(f"Could not set warm start for var '{name}': {e}")
        logger.info(f"Set warm start for {vars_set}/{len(self._var_map)} variables.")

    def get_feasibility_tolerance(self, default: float = 1e-6) -> float:
        """Gets the solver's current feasibility tolerance."""
        self._check_problem_loaded()
        try:
            return self._solver_problem.getParamInfo("FeasibilityTol")[2]
        except (gp.GurobiError, IndexError):
            return default

    def set_threads(self, num_threads: int) -> None:
        """Sets the number of threads for Gurobi."""
        self.set_parameter("Threads", num_threads)

    def build_problem_from_file(
        self, filepath: str, config: SolverConfig | None = None
    ) -> None:
        """Builds a Gurobi problem from a file."""
        if not GUROBI_AVAILABLE:
            raise ImportError("GurobiPy is not available.")
        try:
            self.clear_problem()
            self._solver_problem = gp.read(filepath)
            self._solver_problem.setParam("OutputFlag", 0)
            # Undo the LP-keyword aliasing applied by write_to_file (if any), so
            # callers see the original variable/constraint names.
            self._dealias_lp_reserved_names()
            self._var_map = {v.VarName: v for v in self._solver_problem.getVars()}
            self._constr_map = {
                c.ConstrName: c for c in self._solver_problem.getConstrs()
            }
            # Rehydrate any indicator constraints that were present in the file.
            try:
                self._indicator_map = {
                    g.GenConstrName: g
                    for g in self._solver_problem.getGenConstrs()
                    if getattr(g, "GenConstrType", None) == GRB.GENCONSTR_INDICATOR
                }
            except (gp.GurobiError, AttributeError):
                self._indicator_map = {}
            self._problem_loaded = True

            if config:
                is_milp = self._solver_problem.IsMIP > 0
                params = config.get_solver_params("gurobi", is_milp=is_milp)
                for p_name, p_val in params.items():
                    self.set_parameter(p_name, p_val)

        except gp.GurobiError as e:
            raise SolverError(
                f"Gurobi failed to read model from {filepath}: {e}",
                solver_name="gurobi",
            ) from e

    def set_objective_from_dict(
        self,
        objective_dict: dict[str, float],
        direction: str,
        skip_missing: bool = False,
    ) -> None:
        """
        Sets the objective from a simple dictionary.

        Parameters
        ----------
        objective_dict : dict[str, float]
            Mapping ``variable_name -> coefficient``.
        direction : str
            ``"max"`` or ``"min"``.
        skip_missing : bool, default False
            When True, variables in ``objective_dict`` that don't exist
            in the loaded model are silently dropped with a debug log
            instead of raising. Useful when the caller's objective list
            is built from a superset of reactions (e.g. all internal
            reactions including those topology preprocessing folded into
            enzyme-subset representatives, or those ProblemBuilder
            elided as fixed-bound dead-ends). The dropped variables
            implicitly contribute 0 to the objective in every feasible
            solution to a clean MILP, so dropping them from the explicit
            objective is correctness-preserving.

        """
        self._sync_snapshot = None
        self._check_problem_loaded()
        obj_expr = gp.LinExpr()
        missing: list[str] = []
        for var_name, coeff in objective_dict.items():
            if var_name in self._var_map:
                obj_expr.addTerms(coeff, self._var_map[var_name])
            elif skip_missing:
                missing.append(var_name)
            else:
                raise SolverError(
                    f"Variable '{var_name}' not found in model for objective.",
                    solver_name="gurobi",
                )

        if missing:
            logger.debug(
                "set_objective_from_dict: %d variables missing from MILP, "
                "dropped from objective (skip_missing=True). Examples: %s",
                len(missing),
                missing[:5],
            )

        sense = GRB.MAXIMIZE if direction.lower() == "max" else GRB.MINIMIZE
        self._solver_problem.setObjective(obj_expr, sense)
        self._solver_problem.update()

    def sync_from_abstract(self, abstract_problem: AbstractOptimizationProblem) -> None:
        """Synchronize bounds, ordinary row bounds/senses and a linear objective.

        Names, domains, row coefficients, indicators, SOS and quadratic terms
        must match the last abstract build. Range/free row-class transitions
        require rebuilding. Unsupported edits are rejected before native writes.
        Native handles edited outside this adapter are outside this contract.
        """
        self._check_problem_loaded()
        snapshot = validate_sync(
            abstract_problem, getattr(self, "_sync_snapshot", None), backend="gurobi"
        )
        expected_rows = {
            name for name, kind in snapshot["row_kinds"].items() if kind != "free"
        }
        if (set(self._var_map) != {v.name for v in abstract_problem.variables}
                or set(self._constr_map) != expected_rows
                or set(self._indicator_map) != {c.name for c in abstract_problem.indicator_constraints}):
            raise SolverError(
                "Native object maps differ from the abstract snapshot; rebuild required.",
                solver_name="gurobi",
            )

        # Preflight all range slack references before the first native write.
        # addRange emits expr + slack = ub, 0 <= slack <= ub-lb. Updating the
        # existing slack avoids orphan columns and the old range-to-simple trap.
        ranged = []
        ordinary = []
        for definition in abstract_problem.constraints:
            kind = row_kind(definition.lb, definition.ub)
            if kind == "free":
                continue
            native = self._constr_map[definition.name]
            if kind == "range":
                row = self._solver_problem.getRow(native)
                slack_terms = [
                    (row.getVar(i), row.getCoeff(i))
                    for i in range(row.size())
                    if row.getVar(i).VarName not in self._var_map
                ]
                if len(slack_terms) != 1 or slack_terms[0][1] != 1.0:
                    raise SolverError(
                        "Unrecognized native range slack; rebuild required.",
                        solver_name="gurobi",
                    )
                ranged.append((native, slack_terms[0][0], definition))
            else:
                sense, rhs = {
                    "equality": (GRB.EQUAL, definition.lb),
                    "upper": (GRB.LESS_EQUAL, definition.ub),
                    "lower": (GRB.GREATER_EQUAL, definition.lb),
                }[kind]
                ordinary.append((native, sense, rhs))

        # A backend failure can leave partial updates: invalidate the contract
        # until rebuild. The atomic promise is for validation rejection, not
        # a transaction/rollback guarantee for native runtime failures.
        self._sync_snapshot = None
        try:
            variables = list(abstract_problem.variables)
            native_vars = [self._var_map[v.name] for v in variables]
            self._solver_problem.setAttr("LB", native_vars, [v.lb for v in variables])
            self._solver_problem.setAttr("UB", native_vars, [v.ub for v in variables])
            for native, sense, rhs in ordinary:
                native.Sense, native.RHS = sense, rhs
            for native, slack, definition in ranged:
                native.RHS = definition.ub
                slack.LB, slack.UB = 0.0, definition.ub - definition.lb
            objective = abstract_problem.objective
            self._solver_problem.setAttr(
                "Obj", native_vars,
                [objective.expression.get(v.name, 0.0) for v in variables],
            )
            self._solver_problem.ModelSense = (
                GRB.MAXIMIZE if objective.direction == "max" else GRB.MINIMIZE
            )
            self._solver_problem.update()
        except gp.GurobiError as error:
            raise SolverError(
                f"Gurobi synchronization failed; rebuild before reuse: {error}",
                solver_name="gurobi",
            ) from error
        self._sync_snapshot = snapshot
        logger.info("Supported fields synchronized for solver model '%s'.", self.model_name)
