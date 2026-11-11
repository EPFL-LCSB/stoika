# src/stoika/solvers/config.py
import copy
import logging
from typing import (
    Any,
    Literal,
)  # No change here for dataclasses vs pydantic

from pydantic import BaseModel, Field  # **** CHANGE HERE ****

logger = logging.getLogger(__name__)

NumericEmphasisLevel = Literal[0, 1, 2, 3]
LPMethodType = Literal[
    "auto",
    "primal",
    "dual",
    "barrier",
    "concurrent",
    "sifting",
    "concurrent_deterministic",
]


# **** CHANGE @dataclass to class SolverConfig(BaseModel): ****
class SolverConfig(BaseModel):  # **** INHERIT FROM PYDANTIC BASEMODEL ****
    """
    A configuration object for solver parameters.
    Aims to provide a solver-agnostic way to specify common settings,
    while also allowing for solver-specific overrides.
    """

    # Common agnostic parameters
    # For Pydantic, provide default values directly or use Field(default=...) or Field(default_factory=...)
    time_limit_sec: float | None = None
    output_verbosity_level: int | None = 0

    # LP specific agnostic parameters
    lp_optimality_tolerance: float | None = None
    lp_feasibility_tolerance: float | None = None
    lp_method: LPMethodType | None = "auto"

    # MILP specific agnostic parameters
    milp_gap_relative: float | None = None
    milp_gap_absolute: float | None = None
    milp_integer_feasibility_tolerance: float | None = None

    numeric_emphasis_level: NumericEmphasisLevel | None = None

    # v8 (2026-05-12): Persistent solver-log capture.
    # When set to a path-like string, every Gurobi/CPLEX solve performed
    # with this config writes a node-level branch-and-bound log to the
    # given file. Designed to be wired in the workflow entry point as
    # `<outdir>/gurobi_solver.log` so each run automatically captures
    # B&B node counts, incumbent objective trace, MIP gap evolution, and
    # presolve statistics — exactly the live progress signal that was
    # invisible while OutputFlag=0 silently suppressed stdout.
    #
    # When set, ``get_solver_params`` also forces OutputFlag=1 for
    # Gurobi: per Gurobi docs, "All solver output is disabled when
    # OutputFlag=0" — including the LogFile output. Caller doesn't need
    # to remember to bump it.
    #
    # None = no log file (current default behaviour preserved).
    solver_log_file: str | None = None

    solver_specific_params: dict[str, dict[str, Any]] = Field(default_factory=dict)

    # The get_solver_params method can remain as is.
    def get_solver_params(self, solver_name: str, is_milp: bool) -> dict[str, Any]:
        # ... (implementation as before)
        params: dict[str, Any] = {}
        solver_name_lower = solver_name.lower()

        # Apply common parameters with solver-specific names
        if self.output_verbosity_level is not None:
            if solver_name_lower == "gurobi":
                params["OutputFlag"] = self.output_verbosity_level
            elif solver_name_lower == "cplex":
                # For CPLEX, verbosity is often controlled by multiple parameters
                # or by redirecting streams. This is a simplified approach.
                # For LP log (simplex):
                # params["simplex.display"] = self.output_verbosity_level
                # For MIP log:
                # params["mip.display"] = self.output_verbosity_level
                # A general approach if solver logs to console:
                if self.output_verbosity_level == 0:
                    # Try to silence. Exact parameters depend on CPLEX version if not using streams.
                    # This might be handled by setting log streams to None in CplexInterface
                    pass  # Placeholder - often silencing is done by stream redirection

        if self.time_limit_sec is not None:
            if solver_name_lower in ["gurobi", "cplex"]:  # CPLEX uses "timelimit"
                params[
                    "TimeLimit" if solver_name_lower == "gurobi" else "timelimit"
                ] = self.time_limit_sec

        if self.numeric_emphasis_level is not None:
            if solver_name_lower == "gurobi":
                params["NumericFocus"] = self.numeric_emphasis_level
            elif solver_name_lower == "cplex":  # CPLEX parameter name
                params["emphasis.numerical"] = (
                    1 if self.numeric_emphasis_level >= 1 else 0  # CPLEX uses 0 or 1
                )

        if is_milp:
            if self.milp_gap_relative is not None:
                if solver_name_lower == "gurobi":
                    params["MIPGap"] = self.milp_gap_relative
                elif solver_name_lower == "cplex":
                    params["mip.tolerances.mipgap"] = self.milp_gap_relative

            if self.milp_gap_absolute is not None:
                if solver_name_lower == "gurobi":
                    params["MIPGapAbs"] = self.milp_gap_absolute
                elif solver_name_lower == "cplex":
                    params["mip.tolerances.absmipgap"] = self.milp_gap_absolute

            if self.milp_integer_feasibility_tolerance is not None:
                if solver_name_lower == "gurobi":
                    params["IntFeasTol"] = self.milp_integer_feasibility_tolerance
                elif solver_name_lower == "cplex":
                    params["mip.tolerances.integrality"] = (
                        self.milp_integer_feasibility_tolerance
                    )

            # MILP often uses the general feasibility/optimality tolerances for node LPs
            milp_feas_tol_to_use = self.lp_feasibility_tolerance
            milp_opt_tol_to_use = self.lp_optimality_tolerance

            if milp_feas_tol_to_use is not None:
                if solver_name_lower == "gurobi":
                    params["FeasibilityTol"] = milp_feas_tol_to_use
                elif (
                    solver_name_lower == "cplex"
                ):  # CPLEX: applies to LP subproblems in MIP
                    params["simplex.tolerances.feasibility"] = milp_feas_tol_to_use

            if milp_opt_tol_to_use is not None:
                if solver_name_lower == "gurobi":
                    params["OptimalityTol"] = milp_opt_tol_to_use
                elif (
                    solver_name_lower == "cplex"
                ):  # CPLEX: applies to LP subproblems in MIP
                    params["simplex.tolerances.optimality"] = milp_opt_tol_to_use

        else:  # LP
            if self.lp_optimality_tolerance is not None:
                if solver_name_lower == "gurobi":
                    params["OptimalityTol"] = self.lp_optimality_tolerance
                elif solver_name_lower == "cplex":
                    params["simplex.tolerances.optimality"] = (
                        self.lp_optimality_tolerance
                    )

            if self.lp_feasibility_tolerance is not None:
                if solver_name_lower == "gurobi":
                    params["FeasibilityTol"] = self.lp_feasibility_tolerance
                elif solver_name_lower == "cplex":
                    params["simplex.tolerances.feasibility"] = (
                        self.lp_feasibility_tolerance
                    )

            if self.lp_method and self.lp_method != "auto":
                if solver_name_lower == "gurobi":
                    method_map_gurobi = {
                        "primal": 0,
                        "dual": 1,
                        "barrier": 2,
                        "concurrent": 3,
                        "concurrent_deterministic": 4,
                        "sifting": 5,
                    }
                    if self.lp_method in method_map_gurobi:
                        params["Method"] = method_map_gurobi[self.lp_method]
                elif solver_name_lower == "cplex":
                    method_map_cplex = {  # CPLEX parameter values for lpmethod
                        "primal": 1,
                        "dual": 2,
                        "barrier": 4,
                        "sifting": 5,
                        "concurrent": 6,
                        # "auto" is 0, "network" is 3
                    }
                    if self.lp_method in method_map_cplex:
                        params["lpmethod"] = method_map_cplex[self.lp_method]

        # v8 (2026-05-12): persistent solver-log file wiring.
        # When solver_log_file is set, route Gurobi/CPLEX log output to
        # the named path. For Gurobi we MUST also bump OutputFlag to 1
        # (silent OutputFlag=0 suppresses ALL output, including LogFile).
        # For CPLEX we set the log filename via the standard parameter
        # name `mip.display` is unrelated — CPLEX uses `set_log_stream`
        # in the API surface rather than a parameter; the closest
        # parameter is `output.clonelog` for log persistence. Leaving
        # CPLEX side as a future extension; today this lands the Gurobi
        # path which is the production solver.
        if self.solver_log_file:
            if solver_name_lower == "gurobi":
                params["LogFile"] = str(self.solver_log_file)
                # Override the silent default so the log actually
                # populates. User can still mute stdout via the file
                # handle if they want (Gurobi writes both streams when
                # OutputFlag=1).
                params["OutputFlag"] = 1
            elif solver_name_lower == "cplex":
                # CPLEX log persistence is API-driven (set_log_stream
                # accepts an open file handle); not a parameter knob.
                # The interface layer can read solver_log_file from
                # the config and configure the stream itself. Leaving
                # the parameter dict untouched here.
                pass

        if solver_name_lower in self.solver_specific_params:
            params.update(self.solver_specific_params[solver_name_lower])

        return {k: v for k, v in params.items() if v is not None}

    def model_copy(
        self,
        *,
        update: dict[str, Any] | None = None,
        deep: bool = False,
    ) -> "SolverConfig":
        """
        Override model_copy to ensure all mutable nested structures get deep copied.

        Pydantic's default deep copy doesn't recursively copy nested dictionaries
        within dict/list fields, so we handle this explicitly.
        """
        # Call parent's model_copy
        copied = super().model_copy(update=update, deep=deep)

        # If deep=True, ensure all mutable nested structures are deeply copied
        if deep:
            # Access model_fields from the class, not the instance
            for field_name in self.__class__.model_fields:
                field_value = getattr(copied, field_name)
                # Deep copy dicts and lists to avoid shared references
                if isinstance(field_value, (dict, list)):
                    setattr(copied, field_name, copy.deepcopy(field_value))

        return copied


# --- Predefined Configurations ---
#
# (2026-05-28 consolidation) Two canonical configs. The only essential
# distinction is the OBJECTIVE TYPE:
#
#   DEFAULT_MILP_CONFIG -- every general / continuous / LP solve. No
#       absolute MIP gap: MIPGapAbs on a continuous objective causes
#       degenerate first-incumbent termination (Gurobi stops as soon as
#       bound-incumbent < the absolute gap, which is trivially true for a
#       small continuous objective).
#   BINARY_MILP_CONFIG  -- sum-of-binaries objectives (cardinality scans,
#       MIN/DiME enumeration, certified-superset Stages 1/2/4). Adds
#       MIPGapAbs = 0.99 -- the classical "no finer integer between
#       incumbent and bound" integer-optimality stop.
#
# Both share: time=300s, MIPGap=1e-6, IntFeasTol=1e-9, LP tols=1e-9,
# NumericFocus=1 (the v8 master-MILP A/B winner; the witness Big-M layer
# moved per-probe, so NF=2 is no longer needed), Gurobi
# {IntegralityFocus:1, Presolve:2, ScaleFlag:2}.
#
# IntFeasTol = 1e-9 is Gurobi's HARD MINIMUM, not a tuned choice — setting
# 1e-10 raises. It therefore cannot be lowered to widen the margin against
# the activity-witness structural zero. The other two terms in that coupling
# rule (``IntFeasTol · M_j ≤ ε``) BOTH move, contrary to what this note used
# to say: ε is one lever, and ``M_j`` is the other — it is the reaction's own
# flux bound, so ``utils.model_bounds.clamp_loaded_bounds`` (default-on in
# the reduction and dynamic workflows) takes it from 1000 to 100
# and the leak from 1.001e-6 to 1.01e-7. IntegralityFocus = 1 keeps the
# residual Big-M trickle in check. See the coupling rule and the 2026-08-08
# decision in ``stoika.utils.numerics``.
#
# NumericFocus = 1 here is the shipped instruction and it is now the only one:
# ``alternative_states`` used to tell callers to pair the witness with
# NumericFocus = 2 on the grounds that ε widens the matrix range. Measured, it
# does not — the range of the built e_coli_core problem is set by the ΔG-side
# ``TD_FEAS`` rows (18.6 decades) and the ``CC_DGSTD`` rows (29.8), both
# ε-independent — and that instruction has been withdrawn.
#
# PRESOLVE DEFAULT CHANGED 2 -> 0 on 2026-09-14. Both values have a measured
# wrong-answer case in this repository, so this is a choice between failure
# modes, not a free win:
#
#   Presolve = 2 returns a WRONG OPTIMUM LABELLED OPTIMAL. Three independent
#   instances: the e_coli_core ``max Σ NU`` below (z* 36/29 against a true
#   38/35); the DiME master of another workflow (311 against a true 313); and the yETFL yeast
#   thermodynamic MILP, where it proves -0.0 with ObjBound equal to the
#   incumbent and MIPGap exactly 0.0 where Presolve=0 proves 0.09911. In every
#   case the status, the gap and the bound all say "proved". NOTHING inside a
#   single run distinguishes it from a correct answer; it takes solving the same
#   model twice under two settings to see it.
#
#   Presolve = 0 returns a FALSE INFEASIBLE at affine provider call index 62 of
#   the structured-dynamic path of another workflow, where Presolve=1, Presolve=2 and that path's own
#   production bundle are all proof-complete.
#
# The default moves to 0 because the two failure modes are not equally
# recoverable. A false infeasible is LOUD: the caller gets no answer, sees it,
# and can retry or escalate. A wrong optimum carrying a matching bound is
# SILENT and is consumed as a result. Between a setting that sometimes refuses
# to answer and one that sometimes answers wrongly without saying so, a library
# default should be the first.
#
# The one path with measured evidence AGAINST 0 is unaffected: the structured
# dynamic policy builds its own ``SolverProfile`` parameters and never reads
# this config, so its production bundle keeps Presolve=2 and its documented
# ladder. Callers that want presolve back can pass it explicitly.
#
# ScaleFlag = 2 is LEFT AT 2 and is a separate open question: it costs a
# thermodynamic variability analysis 2.7x on iJO1366 (85.3 s against 31.1 s with
# it unset) and no correctness evidence either way was gathered here.
#
# Presolve = 2 is NOT innocent at every ε. Measured 2026-08-08 on e_coli_core:
# with ε = 1e-6 exactly, this config returns a wrong ``max Σ NU`` labelled
# "optimal" (z* = 36 unclamped / 29 clamped against a true 38 / 35, for three
# Gurobi seeds), which ``Presolve=0``, ``NumericFocus=3`` or
# ``FeasibilityTol=1e-7`` each repair and which no other ε on a 12-point grid
# from 1e-8 to 1e-4 reproduces. The shipped witness ε avoids that point; the
# interaction itself is unexplained and deserves its own investigation, since
# nothing about it is specific to the witness layer.
#
# ``Aggregate`` IS DELIBERATELY NOT SET, and this note exists so it does not get
# added from a stale reference. A 2026-08-08 measurement reported that Gurobi's
# presolve aggregation discards the activity-witness row ``F − ε·FU ≥ 0``
# because ε is a tiny coefficient, and recommended ``Aggregate = 0`` here.
# Re-measured 2026-08-09 (an unpublished measurement script) with a
# protocol that PINS ``NU_r = 0`` and ``BU_r = 0`` so ``FU_r = 1`` is forced,
# then minimises ``F_r``: the minimum comes back at exactly ε on 20/20
# e_coli_core and 8/8 iML1515 probes, at ε ∈ {1e-8, 1e-6, 1e-5}, with Aggregate
# at 1 AND at 0. Zero rows dropped in any arm. The original table's shortfall
# was solutions with ``FU_r = 0``, which satisfy the row exactly (0 ≥ 0) and
# were being scored as violations; ``Aggregate`` changes branching, so it
# changed that count without changing enforcement.
#
# Setting it would also not be free: ``max`` biomass on iML1515 goes
# 3.683 → 9.873 s (2.68x) and ``max Σ NU`` 15.785 → 20.671 s (1.31x), and
# because ``get_solver_params`` applies ``solver_specific_params`` regardless of
# ``is_milp``, the LP path pays too (1.198 → 1.397 s). See
# ``utils.numerics`` for the full withdrawal.

DEFAULT_MILP_CONFIG = SolverConfig(
    output_verbosity_level=0,
    time_limit_sec=300,
    milp_gap_relative=1e-6,
    milp_integer_feasibility_tolerance=1e-9,
    lp_optimality_tolerance=1e-9,
    lp_feasibility_tolerance=1e-9,
    numeric_emphasis_level=1,
    solver_specific_params={
        "gurobi": {"IntegralityFocus": 1, "Presolve": 0, "ScaleFlag": 2},
    },
)

BINARY_MILP_CONFIG = DEFAULT_MILP_CONFIG.model_copy(
    update={"milp_gap_absolute": 0.99},
    deep=True,
)
