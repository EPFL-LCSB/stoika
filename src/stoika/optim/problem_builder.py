# src/stoika/optim/problem_builder.py

import logging
import math
from typing import TYPE_CHECKING, Any, Literal, cast

from stoika.thermo.units import JOULES_PER_CAL, R_GAS_KJ_PER_MOL_K
from stoika.utils.exceptions import ThermodynamicDataError
from stoika.utils.numerics import (
    BIGM,
    BIGM_DG,
    BIGM_DG_LARGE,
    BIGM_DG_LARGE_THRESHOLD,
    DG_UNC_CI_FACTOR,
    EPSILON,
)

from .constraints import IndicatorConstraint, OptimizationConstraint
from .objective import ObjectiveDirection, OptimizationObjective
from .problem import AbstractOptimizationProblem
from .variables import OptimizationVariable, VariableType

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel
    from stoika.core.reaction import StoikaReaction
    from stoika.core.thermo_model import ThermoModel

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


# ---------------------------------------------------------------------------
# Formulation choice for thermodynamic on/off coupling
#
# Two equivalent ways to express ``binary == k ⇒ linear inequality`` in
# stoika's TFBA model:
#
# - ``"bigm"`` (default): emit ordinary linear constraints using a per-element
#   tight Big-M. The Big-M values are derived from each reaction's own
#   ``upper_bound`` / ``lower_bound`` (post-FVA-tightening) and DG bounds, so
#   the matrix coefficients stay close to the natural problem scale rather
#   than being inflated by a single global Big-M.
#
# - ``"indicator"``: emit native ``IndicatorConstraint`` objects, letting the
#   solver (Gurobi, CPLEX) choose its own internal reformulation. Keeps the
#   LP relaxation as tight as possible at the cost of forfeiting branching
#   and cutting-plane control over the on/off switches.
#
# Empirical guidance (notebook 09 of algorithmic_complexity study):
# - Big-M wins for K-alternative enumeration / variability analyses, where
#   incumbent-finding speed and amortized cut generation across many solves
#   matter more than root-LP tightness.
# - Indicators win for single-solve workloads dominated by root-LP
#   conditioning (e.g. one-shot infeasibility proofs on a fresh model).
#
# We default to ``"bigm"`` because variability-style workloads dominate the
# stoika pipeline. Callers can opt back into indicators per-build via
# ``ProblemBuilder(formulation="indicator")`` or
# ``builder.build_tfba_problem(model, formulation="indicator")``.
# ---------------------------------------------------------------------------
FormulationType = Literal["bigm", "indicator"]
DEFAULT_FORMULATION: FormulationType = "bigm"


# ---------------------------------------------------------------------------
# Correlated Δ_r G'° uncertainty — variable and row names
#
# ``Z_CC_<k>``   one shared standardised deviate per direction of the rank-
#                reduced Component-Contribution covariance. Bounded
#                ``±ci_factor`` (widened by any relaxation slack).
# ``W_CC_<rxn>`` the *independent* per-reaction residual carrying a non-zero
#                σ floor. Emitted only when the floor is non-zero, which is no
#                longer the default: an independent term lets a closed loop
#                manufacture driving force, which is the defect the shared
#                block exists to remove.
# ``G_CC_<c>``   one auxiliary column per Component-Contribution coordinate the
#                model touches, defined once by ``CC_COORD_<c>`` and referenced
#                by every reaction whose ``x_r`` touches coordinate ``c``.
# ``CC_COORD_<c>``
#                ``G_CC_c - Σ_k W[c,k] Z_CC_k = 0``.
# ``CC_DGSTD_<rxn>``
#                the coupling equality
#                ``DGSTD_j - Σ_c x_r,j[c] G_CC_c - Σ_d direct_j[d] Z_CC_d
#                  - slack_j W_CC_j = μ_j``.
#
# The two-level form is the whole cost story. Writing the same map flat —
# ``DGSTD_j - Σ_k U[j,k] Z_CC_k = μ_j``, which is what
# ``ReactionUncertaintyBasis.U`` holds and what this builder emits when a basis
# arrives without a factorization — put 683 568 of iML1515's 740 462 constraint
# nonzeros into this one block (92 %) and cost 63x the scalar path's per-reaction
# solve time, because the rank-revealing QR that compresses 2726 columns to 914
# rotates every row dense. ``x_r`` has a median of 4 nonzeros and ``W`` is
# triangular over the 370 coordinates the model touches, so the factored form is
# 78 899 nonzeros and 4.6x faster per reaction (31.6 s -> 6.9 s).
#
# Those 683 568 are the *pre-sparsification* measurement, on the basis of the
# day (reaction space, k = 914). The basis changed with the encoding, so writing
# today's basis flat is 343 337 nonzeros on the same model, not 683 568. Neither
# the row form nor the count is on its own enough to reproduce the old MILP.
# Same linear map, same covariance, same loop law: see thermo/cc_basis.py.
#
# The ``DGSTD_<rxn>`` column keeps its ``[μ ± ci_factor·σ]`` bounds. Those
# bounds are the reaction's own marginal interval and are unchanged by this
# work; what changes is that the columns can no longer move independently, so
# ``Σ_j n_j DGSTD_j`` around a closed loop is pinned to ``Σ_j n_j μ_j``.
# Keeping the box also means a box on ``z`` (rather than the ellipsoid the
# covariance really describes) can never make a reaction *wider* than before —
# it is an outer approximation in ``z`` space, intersected with the exact
# marginal box in ``DGSTD`` space.
# ---------------------------------------------------------------------------
CC_Z_PREFIX = "Z_CC_"
CC_W_PREFIX = "W_CC_"
CC_G_PREFIX = "G_CC_"
CC_COUPLING_PREFIX = "CC_DGSTD_"
CC_COORD_PREFIX = "CC_COORD_"

#: Coupling coefficients below this (kJ/mol) are dropped from the row. They are
#: floating-point debris from the QR, not directions: at 1e-12 kJ/mol a
#: coefficient cannot move a Δ_r G'° that is quoted to 1e-6.
CC_COEFF_TOL: float = 1e-12

#: How the shared block is written into the MILP. See ``ProblemBuilder``.
CCSharedBlockForm = Literal["coordinate", "flat"]
DEFAULT_CC_SHARED_BLOCK: CCSharedBlockForm = "coordinate"


def _is_proton_or_water(met: Any) -> tuple[bool, bool]:
    """``(is_proton, is_water)`` for one metabolite.

    Identification mirrors ``thermo.transport.identity_key`` and
    ``thermo.calculations._is_proton`` so it works on BiGG-, SEED-, and
    .mat-imported metabolites alike. Two call sites depend on giving the same
    answer — the ``LC`` pin and the ``GIBBS`` exclusion — and they have to agree
    metabolite for metabolite, so they read it from here.
    """
    formula = (getattr(met, "formula", None) or "").strip().upper()
    seed_id_ann = ""
    annotation = getattr(met, "annotation", None)
    if isinstance(annotation, dict):
        raw_sid = annotation.get("seed_id") or annotation.get("seed.compound")
        if isinstance(raw_sid, (list, tuple)) and raw_sid:
            raw_sid = raw_sid[0]
        if isinstance(raw_sid, str):
            seed_id_ann = raw_sid

    met_id = getattr(met, "id", None) or ""
    id_base = met_id.rsplit("_", 1)[0].lower() if "_" in met_id else ""
    is_h2o = formula == "H2O" or seed_id_ann == "cpd00001" or id_base == "h2o"
    is_proton = formula == "H" or seed_id_ann == "cpd00067" or id_base == "h"
    return is_proton, is_h2o


def _substitute_net(expr: dict, net_map: dict, where: str) -> dict:
    """Replace every net-flux coefficient by its forward/reverse expansion.

    ``c * v_j`` becomes ``c * f_j - c * r_j``. Coefficients accumulate, so a
    term that already mentions ``f_j`` or ``r_j`` directly is added to rather
    than overwritten.
    """
    out: dict = {}
    for name, coeff in expr.items():
        if name in net_map:
            f_n, r_n = net_map[name]
            out[f_n] = out.get(f_n, 0.0) + coeff
            out[r_n] = out.get(r_n, 0.0) - coeff
        else:
            out[name] = out.get(name, 0.0) + coeff
    return out


class ProblemBuilder:
    """
    Builds AbstractOptimizationProblem instances.

    Augmentation:
    - If model carries model._extra_optim_constraints (list of dicts with
      {name, expression, lb, ub, ...}), they are injected into the resulting
      AbstractOptimizationProblem constraints.

    Parameters
    ----------
    formulation:
        How thermodynamic on/off coupling is encoded. ``"bigm"`` (default)
        emits ordinary linear constraints with per-reaction tight Big-M
        coefficients derived from the reaction's own (FVA-tightened) bounds.
        ``"indicator"`` emits native indicator constraints. See module-level
        notes for the empirical guidance behind the default.
    """

    def __init__(
        self,
        formulation: FormulationType = DEFAULT_FORMULATION,
        dg_unc_ci_factor: float | None = None,
        cc_shared_block: "CCSharedBlockForm" = DEFAULT_CC_SHARED_BLOCK,
    ) -> None:
        if formulation not in ("bigm", "indicator"):
            msg = (
                f"Invalid formulation {formulation!r}; expected 'bigm' or 'indicator'."
            )
            raise ValueError(msg)
        if cc_shared_block not in ("coordinate", "flat"):
            msg = (
                f"Invalid cc_shared_block {cc_shared_block!r}; expected "
                "'coordinate' or 'flat'."
            )
            raise ValueError(msg)
        self.formulation: FormulationType = formulation
        #: How the correlated Δ_r G'° block is written into the MILP.
        #: ``"coordinate"`` factors it through the reactions' own
        #: Component-Contribution coordinates; ``"flat"`` writes the *current*
        #: basis's ``U`` out row by row. Both encode the same covariance and
        #: both close the loop law; on iML1515 the block is 78 899 nonzeros
        #: coordinate against 343 337 flat (4.35x).
        #:
        #: ``"flat"`` is the other encoding of **today's** basis, which is what
        #: the equivalence check compares against. It is *not* the
        #: pre-sparsification encoding and cannot be used to reproduce it: that
        #: one wrote a different matrix -- the rank-revealing QR in reaction
        #: space, k = 914, rotated dense, 683 568 nonzeros. Today's basis is
        #: 1741 x 2393. Reproducing the pre-sparsification MILP needs the old
        #: basis as well as the flat row form, so reaching for this flag alone
        #: gets neither the old numbers nor the old cost.
        self.cc_shared_block: CCSharedBlockForm = cc_shared_block
        #: Half-width of the DGSTD bracket in units of σ. ``None`` defers to the
        #: model's own ``dg_unc_ci_factor``, then to ``DG_UNC_CI_FACTOR`` (1.96).
        #: It stopped being cosmetic once a correlated basis started narrowing
        #: brackets systematically — a 0.72σ shift on one reaction was measured
        #: to close 31 others — so it is a knob rather than a constant.
        self.dg_unc_ci_factor: float | None = (
            None if dg_unc_ci_factor is None else float(dg_unc_ci_factor)
        )

    def _resolve_ci_factor(self, model: Any) -> float:
        """Model setting wins over builder setting wins over the constant."""
        from_model = getattr(model, "dg_unc_ci_factor", None)
        if from_model is not None:
            return float(from_model)
        if self.dg_unc_ci_factor is not None:
            return self.dg_unc_ci_factor
        return DG_UNC_CI_FACTOR

    def build_fba_problem(
        self: "ProblemBuilder",
        model: "BaseMetabolicModel",
        representation: str = "explicit_net",
    ) -> AbstractOptimizationProblem:
        """Build the FBA problem.

        ``representation`` selects how the net flux of each reaction is carried.

        ``"explicit_net"`` (default, unchanged) gives every reaction three
        columns -- forward, reverse and net -- and an equality row
        ``v_j - f_j + r_j = 0`` defining the third from the first two.

        ``"signed_net"`` gives every reaction ONE column, carrying the net flux
        directly with its own signed bounds ``[lb_j, ub_j]``. There are no
        directional columns and no defining rows, so the problem has N columns
        and |S| nonzeros where the split forms have 2N and 2|S|. This is the
        textbook statement of FBA. It exists to make the cost of splitting
        measurable: COBRApy splits too (optlang gives every reaction a forward
        and a reverse variable), so no comparison between the two frameworks can
        say what splitting itself costs. Splitting buys the ability to price the
        two directions differently -- which thermodynamic directionality needs
        and plain FBA does not.

        ``"expression_net"`` carries the net flux as the EXPRESSION
        ``f_j - r_j`` instead of as a column. The net column and its defining
        row disappear; every place that referenced ``v_j`` -- mass balance, the
        objective and any extra linear constraint -- is rewritten by exact
        substitution. This is coordinate substitution, not an approximation:
        the two problems have the same net-flux projection.

        The one subtlety is the net bound. ``lb_j <= f_j - r_j <= ub_j`` is
        implied by the directional boxes ``f_j in [0, max(0, ub_j)]`` and
        ``r_j in [0, max(0, -lb_j)]`` **only when** ``lb_j <= 0 <= ub_j``. For a
        reaction with a strictly positive lower bound the directional box gives
        only ``f_j - r_j >= 0``, which is weaker than ``>= lb_j``; symmetrically
        for a strictly negative upper bound. Those reactions therefore keep an
        explicit ``NET_BOUND_`` row. Dropping it to reach a smaller row count
        would enlarge the feasible set.

        A reaction whose net flux is referenced by an extra constraint the
        builder cannot rewrite is not eligible; the caller is told rather than
        silently given a different problem.
        """
        from stoika.core.base_metabolic_model import BaseMetabolicModel

        if not isinstance(model, BaseMetabolicModel):
            msg = "Input model must be a BaseMetabolicModel instance or derived."
            raise TypeError(msg)
        if representation not in ("explicit_net", "expression_net", "signed_net"):
            msg = (f"Unknown representation {representation!r}; expected "
                   f"'explicit_net', 'expression_net' or 'signed_net'.")
            raise ValueError(msg)

        compact = representation == "expression_net"
        signed = representation == "signed_net"
        variables: list[OptimizationVariable] = []
        constraints: list[OptimizationConstraint] = []
        #: reaction id -> (forward name, reverse name), the substitution map
        net_map: dict[str, tuple[str, str]] = {}

        for rxn in model.reactions:
            if signed:
                # one column, the net flux itself, with the reaction's own
                # bounds. No directional columns, no defining row.
                variables.append(
                    OptimizationVariable(
                        name=rxn.id,
                        lb=rxn.lower_bound,
                        ub=rxn.upper_bound,
                        type="continuous",
                    )
                )
                continue
            f_var_name = rxn.forward_variable_name
            f_ub = max(
                0.0, rxn.upper_bound if rxn.upper_bound != float("inf") else BIGM
            )
            r_var_name = rxn.reverse_variable_name
            r_ub = max(
                0.0, -rxn.lower_bound if rxn.lower_bound != -float("inf") else BIGM
            )
            # In the compact representation the directional LOWER bounds carry
            # the net bound, which is why no extra row is needed for it:
            #   lb >= 0 : f in [lb, ub],  r pinned to 0  -> f - r = f in [lb, ub]
            #   ub <= 0 : f pinned to 0,  r in [-ub,-lb] -> f - r = -r in [lb, ub]
            #   lb < 0 < ub : both lower bounds are 0 and the box already gives
            #                 f - r in [lb, ub]
            # In the explicit representation the NET_FLUX_DEF row plus the net
            # variable's own bounds do that job, so the lower bounds stay at 0
            # and the lifted feasible set is left exactly as it was.
            f_lb = max(0.0, rxn.lower_bound) if compact else 0.0
            r_lb = max(0.0, -rxn.upper_bound) if compact else 0.0
            if f_lb == float("inf"):
                f_lb = 0.0
            if r_lb == float("inf"):
                r_lb = 0.0
            variables.append(
                OptimizationVariable(
                    name=f_var_name, lb=f_lb, ub=max(f_ub, f_lb),
                    type="continuous"
                )
            )
            variables.append(
                OptimizationVariable(
                    name=r_var_name, lb=r_lb, ub=max(r_ub, r_lb),
                    type="continuous"
                )
            )

            if compact:
                net_map[rxn.id] = (f_var_name, r_var_name)
                # A finite net bound is now carried by the directional lower
                # bounds above. A row is emitted only where that cannot express
                # it -- an infinite bound on the binding side.
                lo, hi = rxn.lower_bound, rxn.upper_bound
                needs_row = (lo > 0.0 and lo == float("inf")) or \
                            (hi < 0.0 and hi == float("-inf"))
                if needs_row:
                    constraints.append(
                        OptimizationConstraint(
                            name=f"NET_BOUND_{rxn.id}",
                            expression={f_var_name: 1.0, r_var_name: -1.0},
                            lb=lo, ub=hi,
                        )
                    )
            else:
                variables.append(
                    OptimizationVariable(
                        name=rxn.id,
                        lb=rxn.lower_bound,
                        ub=rxn.upper_bound,
                        type="continuous",
                    )
                )
                constraints.append(
                    OptimizationConstraint(
                        name=f"NET_FLUX_DEF_{rxn.id}",
                        expression={rxn.id: 1.0, f_var_name: -1.0,
                                    r_var_name: 1.0},
                        lb=0.0,
                        ub=0.0,
                    )
                )

        # Mass balance is built by walking each reaction's OWN sparse
        # stoichiometry once, so the work is O(nonzeros).
        #
        # It used to ask every reaction for every metabolite, which is
        # O(metabolites x reactions): 61.9 million dict lookups on Recon3D to
        # place 40,776 nonzeros, a factor of 1,517 in wasted work. Measured at
        # a constant 0.27 s per million lookups across three models spanning a
        # 13x size range, that single loop was 98 % of this package's whole
        # end-to-end gap against COBRApy on the largest of them.
        #
        # Rows are still emitted in `model.metabolites` order, so the problem is
        # byte-for-byte the one the old code built.
        by_met: dict[str, dict[str, float]] = {}
        for rxn_loop in model.reactions:
            for met_obj, stoich_coeff in rxn_loop.metabolites.items():
                if abs(stoich_coeff) <= EPSILON:
                    continue
                expr = by_met.setdefault(met_obj.id, {})
                if compact:
                    f_n, r_n = net_map[rxn_loop.id]
                    expr[f_n] = expr.get(f_n, 0.0) + stoich_coeff
                    expr[r_n] = expr.get(r_n, 0.0) - stoich_coeff
                else:
                    expr[rxn_loop.id] = stoich_coeff

        for met in model.metabolites:
            expr = by_met.get(met.id)
            if expr:
                constraints.append(
                    OptimizationConstraint(
                        name=f"stoich_{met.id}",
                        expression=expr,
                        lb=0.0,
                        ub=0.0,
                    )
                )

        # Inject any extra variables first (e.g. binary catabolite-repression
        # indicators), then constraints that may reference them.
        self._inject_extra_optim_variables(model, variables)
        self._inject_extra_optim_constraints(model, constraints)

        obj_expr = dict(model._objective_expression_terms.items())
        if compact:
            obj_expr = _substitute_net(obj_expr, net_map, "objective")
            # every extra constraint that mentions a net flux must be rewritten
            for c in constraints:
                if c.name.startswith(("stoich_", "NET_BOUND_")):
                    continue
                if any(k in net_map for k in c.expression):
                    c.expression = _substitute_net(
                        dict(c.expression), net_map, c.name)

        obj_direction = cast("ObjectiveDirection", model.objective_direction)
        objective = OptimizationObjective(expression=obj_expr, direction=obj_direction)

        return AbstractOptimizationProblem(
            name=f"fba_{model.id}",
            variables_init=variables,
            constraints_init=constraints,
            objective=objective,
        )

    def build_tfba_problem(
        self,
        model: "ThermoModel",
        formulation: FormulationType | None = None,
        representation: str = "explicit_net",
    ) -> AbstractOptimizationProblem:
        """
        Build a TFBA AbstractOptimizationProblem from a ThermoModel.

        Parameters
        ----------
        model:
            The thermodynamic model to encode.
        formulation:
            Per-call override for the on/off coupling encoding. If ``None``
            (default), uses ``self.formulation`` which is set on the
            ``ProblemBuilder`` constructor. Pass ``"bigm"`` to force a
            big-M reformulation with per-element tight M values, or
            ``"indicator"`` to emit native indicator constraints.
        representation:
            How the net flux of each reaction is carried, mirroring
            :meth:`build_fba_problem`.

            ``"explicit_net"`` (default, unchanged) gives every reaction a
            forward column, a reverse column, a NET column with a row defining
            it, and THREE use-binaries -- forward, backward, and an explicit
            not-used binary whose row pins the net flux to zero. The three-way
            partition is an exact statement that a reaction is forward, or
            backward, or carrying nothing, which is what the activity-witness
            and reaction-classification work needs.

            ``"compact"`` drops the net column, its defining row, the not-used
            binary and its coupling rows, leaving two columns and two binaries
            per reaction with the net flux carried as the expression ``f - r``.
            The mutual-exclusion row weakens from "exactly one of three" to "at
            most one direction", which is what pyTFA encodes -- a reaction at
            zero flux simply has both direction binaries off. On iJO1366 this
            is 5,166 fewer columns and 5,792 fewer rows.

            The compact form exists so a comparison against pyTFA can hold the
            FORMULATION fixed and vary only the implementation. It is NOT the
            default, and it cannot represent the not-used state as an integer
            variable, so anything that reads NU must use ``explicit_net``.
        """
        if representation not in ("explicit_net", "compact"):
            msg = (f"Invalid representation {representation!r}; expected "
                   f"'explicit_net' or 'compact'.")
            raise ValueError(msg)
        from stoika.core.thermo_model import ThermoModel

        if not isinstance(model, ThermoModel):
            msg = "Input model must be a ThermoModel instance."
            raise TypeError(msg)

        if formulation is None:
            formulation = self.formulation
        if formulation not in ("bigm", "indicator"):
            msg = (
                f"Invalid formulation {formulation!r}; expected 'bigm' or 'indicator'."
            )
            raise ValueError(msg)

        # If thermo data is dirty or not loaded, prepare it (unless preserved).
        if getattr(model, "_preserve_thermo_during_build", False):
            logger.info("Skipping prepare_thermo_data due to preservation flag")
        elif model._thermo_problem_dirty or not model._thermo_data_loaded:
            logger.info(
                f"ThermoModel {model.id} thermo data is marked dirty or not loaded. "
                "Calling prepare_thermo_data(). This will recalculate dG'° and dG'f values."
            )
            try:
                thermo_db_units = getattr(model, "thermo_db_units", "kj/mol")
                model.prepare_thermo_data(assume_input_dgf_units=thermo_db_units)
                logger.info(
                    f"Thermo data preparation completed for {model.id} during TFBA build."
                )
            except Exception as e:
                logger.error(
                    f"Failed to prepare thermo data for {model.id}: {e}", exc_info=True
                )
                # The charge-vector liveness gate is the one exception, and it
                # has to be: this ``except`` is exactly where the old opt-in
                # charge refusal was lost. A caller asked for it, the builder
                # re-prepared without the flag, and the exception died here, so
                # the build completed on a model with no electrochemistry at
                # all. The declaration now lives on the model
                # (``allow_uninformative_charge_vector``), so a model whose
                # owner declared the arm never reaches this branch -- and one
                # that did not must not get a built problem out of a swallowed
                # refusal. Every other failure keeps the historical
                # non-raising behaviour.
                if getattr(e, "charge_annotation_failure", False):
                    raise
                # Intentionally not raising here; caller may still want to attempt build.

        variables: list[OptimizationVariable] = []
        constraints: list[OptimizationConstraint] = []
        indicators: list[IndicatorConstraint] = []

        logger.info(
            f"Building TFBA problem for {model.id} using formulation={formulation!r} "
            "(per-element tight Big-M derived from FVA-tightened reaction/DG bounds)."
            if formulation == "bigm"
            else f"Building TFBA problem for {model.id} using formulation={formulation!r} "
            "(native indicator constraints; solver chooses its own reformulation)."
        )

        compact = representation == "compact"
        net_map: dict[str, tuple[str, str]] = {}
        self._add_split_flux_variables_and_mass_balance(
            model, variables, constraints, compact=compact, net_map=net_map)
        dgr_units, _, rt = self._calculate_rt_constant(model)
        ci_factor = self._resolve_ci_factor(model)
        cc_index = self._add_cc_shared_uncertainty_variables(
            model, variables, ci_factor, constraints
        )
        self._add_thermo_use_fbn_variables_and_constraints(
            model,
            variables,
            constraints,
            indicators,
            rt,
            dgr_units,
            formulation,
            compact=compact,
            ci_factor=ci_factor,
            cc_index=cc_index,
            cc_factorization=self._cc_factorization(model, constraints),
        )

        # NEW: inject extra variables (e.g. binary catabolite-repression
        # indicators) then extra constraints (e.g. yield total-carbon uptake
        # bound, repression coupling + sum cap) that may reference them.
        self._inject_extra_optim_variables(model, variables)
        self._inject_extra_optim_constraints(model, constraints)

        obj_expr = dict(model._objective_expression_terms.items())
        if compact:
            # the net column does not exist in this representation, so every
            # reference to it -- in the objective and in any injected extra
            # constraint -- becomes the expression f - r
            obj_expr = _substitute_net(obj_expr, net_map, "objective")
            for c in constraints:
                if c.name.startswith(("stoich_", "NET_BOUND_")):
                    continue
                if any(k in net_map for k in c.expression):
                    c.expression = _substitute_net(
                        dict(c.expression), net_map, c.name)
        obj_direction = cast("ObjectiveDirection", model.objective_direction)
        objective = OptimizationObjective(expression=obj_expr, direction=obj_direction)

        return AbstractOptimizationProblem(
            name=f"tfba_{model.id}",
            variables_init=variables,
            constraints_init=constraints,
            indicator_constraints_init=indicators,
            objective=objective,
        )

    # ------------------------ NEW: Extra constraints injection ------------------------

    def _inject_extra_optim_constraints(
        self,
        model: Any,
        constraints: list[OptimizationConstraint],
    ) -> None:
        """
        Inject model._extra_optim_constraints into the constraint list.

        Expected format on model:
            model._extra_optim_constraints = [
                {
                    "name": "SOME_NAME",
                    "expression": {"VAR_A": 1.0, "VAR_B": -2.0, ...},
                    "lb": 0.0,          # optional
                    "ub": 10.0,         # optional
                    "meta": {...}       # optional, ignored here
                },
                ...
            ]

        Notes:
        - We only accept dict constraints with a non-empty name and dict expression.
        - If lb/ub are omitted, they default to -inf/+inf (i.e., no bound).
        - If only one of lb/ub provided, the constraint becomes one-sided.
        - Duplicate names are allowed but discouraged; we will suffix to keep unique.

        """
        extra = getattr(model, "_extra_optim_constraints", None)
        if not extra:
            return

        if not isinstance(extra, list):
            logger.warning(
                f"model._extra_optim_constraints is {type(extra)}; expected list. Skipping injection."
            )
            return

        existing_names = {c.name for c in constraints if getattr(c, "name", None)}
        injected = 0

        for idx, item in enumerate(extra, start=1):
            if not isinstance(item, dict):
                logger.warning(f"Extra constraint #{idx} is not a dict; skipping.")
                continue

            name = item.get("name")
            expr = item.get("expression")

            if not isinstance(name, str) or not name.strip():
                logger.warning(
                    f"Extra constraint #{idx} missing valid 'name'; skipping."
                )
                continue
            if not isinstance(expr, dict) or not expr:
                logger.warning(
                    f"Extra constraint '{name}' missing valid non-empty 'expression'; skipping."
                )
                continue

            lb = item.get("lb", -float("inf"))
            ub = item.get("ub", float("inf"))

            # Ensure unique name in the abstract problem
            final_name = name
            if final_name in existing_names:
                k = 2
                while f"{name}__{k}" in existing_names:
                    k += 1
                final_name = f"{name}__{k}"

            try:
                constraints.append(
                    OptimizationConstraint(
                        name=final_name,
                        expression={str(k): float(v) for k, v in expr.items()},
                        lb=None if lb is None else float(lb),
                        ub=None if ub is None else float(ub),
                    )
                )
                existing_names.add(final_name)
                injected += 1
            except Exception as e:
                logger.warning(
                    f"Failed to inject extra constraint '{name}': {e}", exc_info=True
                )

        if injected:
            logger.info(
                f"Injected {injected} extra optimization constraint(s) into problem build."
            )

    def _inject_extra_optim_variables(
        self,
        model: Any,
        variables: list[OptimizationVariable],
    ) -> None:
        """
        Inject model._extra_optim_variables into the variable list.

        This is the variable-side complement of
        ``_inject_extra_optim_constraints``. It lets callers add *new*
        decision variables (typically binary indicators) that do not
        correspond to a reaction split-flux or thermo variable, so that an
        accompanying entry in ``_extra_optim_constraints`` can reference
        them. The canonical use is ReMIND-style binary catabolite
        repression: one indicator per primary-carbon exchange, coupled to
        that exchange's reverse (uptake) flux and capped by a sum
        constraint.

        Expected format on model:
            model._extra_optim_variables = [
                {
                    "name": "cr_EX_glc__D_e",
                    "lb": 0.0,             # optional (default 0.0)
                    "ub": 1.0,             # optional (default 1.0)
                    "type": "binary",      # optional (default "continuous")
                    "meta": {...}          # optional, ignored here
                },
                ...
            ]

        Notes:
        - Only dict entries with a non-empty 'name' are accepted.
        - A name that already exists in the variable list is skipped (the
          existing definition wins) — extra variables never shadow the
          structural flux/thermo variables.
        """
        extra = getattr(model, "_extra_optim_variables", None)
        if not extra:
            return

        if not isinstance(extra, list):
            logger.warning(
                f"model._extra_optim_variables is {type(extra)}; expected list. Skipping injection."
            )
            return

        existing_names = {v.name for v in variables if getattr(v, "name", None)}
        injected = 0

        for idx, item in enumerate(extra, start=1):
            if not isinstance(item, dict):
                logger.warning(f"Extra variable #{idx} is not a dict; skipping.")
                continue

            name = item.get("name")
            if not isinstance(name, str) or not name.strip():
                logger.warning(f"Extra variable #{idx} missing valid 'name'; skipping.")
                continue
            if name in existing_names:
                logger.warning(
                    f"Extra variable '{name}' collides with an existing structural "
                    "variable; skipping (structural definition wins)."
                )
                continue

            var_type = item.get("type", "continuous")
            lb = item.get("lb", 0.0)
            ub = item.get("ub", 1.0)

            try:
                variables.append(
                    OptimizationVariable(
                        name=name,
                        lb=0.0 if lb is None else float(lb),
                        ub=1.0 if ub is None else float(ub),
                        type=cast("VariableType", var_type),
                    )
                )
                existing_names.add(name)
                injected += 1
            except Exception as e:
                logger.warning(
                    f"Failed to inject extra variable '{name}': {e}", exc_info=True
                )

        if injected:
            logger.info(
                f"Injected {injected} extra optimization variable(s) into problem build."
            )

    # ------------------------ NEW: Formulation-dispatching emitters ------------------------

    @staticmethod
    def _resolve_flux_bounds(
        rxn: "StoikaReaction",
    ) -> tuple[float, float, float, float]:
        """
        Resolve effective flux bounds for a reaction, clamping ±inf to ±BIGM.

        Returns
        -------
        (forward_ub, reverse_ub, lb_net, ub_net)
            - ``forward_ub`` upper bound on the forward split-flux variable
              (max(0, rxn.upper_bound) with inf → BIGM)
            - ``reverse_ub`` upper bound on the reverse split-flux variable
              (max(0, -rxn.lower_bound) with inf → BIGM)
            - ``lb_net``, ``ub_net`` the same bounds but signed, for the
              net-flux variable used in NU_NET_FLUX coupling.

        These match the bounds the split-flux / net-flux ``OptimizationVariable``
        objects already use, so the per-element Big-M values derived from them
        are exactly tight to the variable bounds — no coefficient is larger
        than the natural problem scale, even after FVA bound-tightening has
        shrunk individual reactions.
        """
        ub_net = rxn.upper_bound if rxn.upper_bound != float("inf") else BIGM
        lb_net = rxn.lower_bound if rxn.lower_bound != -float("inf") else -BIGM
        forward_ub = max(0.0, ub_net)
        reverse_ub = max(0.0, -lb_net)
        return forward_ub, reverse_ub, lb_net, ub_net

    def _emit_flux_use_coupling(
        self,
        rxn: "StoikaReaction",
        f_var_name: str,
        r_var_name: str,
        constraints: list[OptimizationConstraint],
        indicators: list[IndicatorConstraint],
        formulation: FormulationType,
        compact: bool = False,
    ) -> None:
        """
        Emit the on/off coupling between use-binaries (FU/BU/NU) and split
        fluxes (v_f, v_r) and the net flux v_net.

        Indicator semantics:
            FU == 0  ⇒  v_forward ≤ 0
            BU == 0  ⇒  v_reverse ≤ 0
            NU == 1  ⇒  v_net == 0

        Big-M reformulation (per-reaction tight M from rxn's own bounds):
            v_forward − M_F · FU      ≤ 0        (M_F = forward_ub)
            v_reverse − M_B · BU      ≤ 0        (M_B = reverse_ub)
            v_net    + ub_net · NU    ≤ ub_net   (NU=1 ⇒ v_net ≤ 0)
            v_net    + lb_net · NU    ≥ lb_net   (NU=1 ⇒ v_net ≥ 0)

        Rows are skipped when the corresponding bound is already 0 — the
        variable's own bound enforces the constraint, and emitting the row
        would either be redundant or (with an ε floor on M) inject a
        spurious tiny coefficient into the matrix.
        """
        FU = rxn.forward_use_variable_name
        BU = rxn.backward_use_variable_name
        NU = rxn.not_use_variable_name

        if formulation == "indicator":
            indicators.append(
                IndicatorConstraint(
                    name=f"V_FU_COUPLING_{rxn.id}",
                    binary_variable=FU,
                    active_value=0,
                    expression={f_var_name: 1.0},
                    sense="<=",
                    rhs=0.0,
                )
            )
            indicators.append(
                IndicatorConstraint(
                    name=f"V_BU_COUPLING_{rxn.id}",
                    binary_variable=BU,
                    active_value=0,
                    expression={r_var_name: 1.0},
                    sense="<=",
                    rhs=0.0,
                )
            )
            if compact:
                return
            indicators.append(
                IndicatorConstraint(
                    name=f"NU_NET_FLUX_{rxn.id}",
                    binary_variable=NU,
                    active_value=1,
                    expression={rxn.id: 1.0},
                    sense="==",
                    rhs=0.0,
                )
            )
            return

        # ---- Big-M branch ----
        forward_ub, reverse_ub, lb_net, ub_net = self._resolve_flux_bounds(rxn)

        # V_FU coupling — skip when forward direction is structurally blocked.
        if forward_ub > 0:
            constraints.append(
                OptimizationConstraint(
                    name=f"V_FU_COUPLING_{rxn.id}",
                    expression={f_var_name: 1.0, FU: -forward_ub},
                    ub=0.0,
                )
            )

        # V_BU coupling — skip when reverse direction is structurally blocked.
        if reverse_ub > 0:
            constraints.append(
                OptimizationConstraint(
                    name=f"V_BU_COUPLING_{rxn.id}",
                    expression={r_var_name: 1.0, BU: -reverse_ub},
                    ub=0.0,
                )
            )

        if compact:
            # No not-used binary exists, so there is nothing to couple the net
            # flux to. A reaction at zero flux is represented by both direction
            # binaries being off, exactly as pyTFA represents it.
            return

        # NU_NET_FLUX_UB — only meaningful when ub_net > 0. When ub_net = 0
        # (reverse-only), v_net ≤ 0 already from the variable bound. The
        # explicit ε slack term used previously was double-counting the
        # IntFeasTol·M margin Gurobi already enforces.
        if ub_net > 0:
            constraints.append(
                OptimizationConstraint(
                    name=f"NU_NET_FLUX_UB_{rxn.id}",
                    expression={rxn.id: 1.0, NU: ub_net},
                    ub=ub_net,
                )
            )

        # NU_NET_FLUX_LB — only meaningful when lb_net < 0.
        if lb_net < 0:
            constraints.append(
                OptimizationConstraint(
                    name=f"NU_NET_FLUX_LB_{rxn.id}",
                    expression={rxn.id: 1.0, NU: lb_net},
                    lb=lb_net,
                )
            )

    def _emit_td_feas(
        self,
        rxn: "StoikaReaction",
        dg_var_name: str,
        final_dg_lb: float,
        final_dg_ub: float,
        constraints: list[OptimizationConstraint],
        indicators: list[IndicatorConstraint],
        formulation: FormulationType,
    ) -> None:
        """
        Emit thermodynamic feasibility coupling between FU/BU and DG.

        Indicator semantics:
            FU == 1  ⇒  DG ≤ 0     (forward reaction needs negative ΔG)
            BU == 1  ⇒  DG ≥ 0     (reverse reaction needs positive ΔG)

        Big-M reformulation (per-reaction tight M from this reaction's
        FVA-tightened DG variable bounds):
            DG + M_F · FU  ≤  M_F        (M_F = final_dg_ub)
            DG − M_B · BU  ≥ −M_B        (M_B = −final_dg_lb)

        Rows are skipped when the corresponding directional ΔG bound is
        already on the right side of zero — the DG variable bound enforces
        the constraint, and emitting an ε-floored row would inject spurious
        tiny coefficients.
        """
        FU = rxn.forward_use_variable_name
        BU = rxn.backward_use_variable_name

        if formulation == "indicator":
            indicators.append(
                IndicatorConstraint(
                    name=f"TD_FEAS_F_{rxn.id}",
                    binary_variable=FU,
                    active_value=1,
                    expression={dg_var_name: 1.0},
                    sense="<=",
                    rhs=0.0,
                )
            )
            indicators.append(
                IndicatorConstraint(
                    name=f"TD_FEAS_B_{rxn.id}",
                    binary_variable=BU,
                    active_value=1,
                    expression={dg_var_name: 1.0},
                    sense=">=",
                    rhs=0.0,
                )
            )
            return

        # ---- Big-M branch ----
        # FU == 1 ⇒ DG ≤ 0. Skip if final_dg_ub ≤ 0 already (thermo-forward-only
        # — DG variable upper bound enforces it).
        if final_dg_ub > 0:
            m_dg_f = float(final_dg_ub)
            constraints.append(
                OptimizationConstraint(
                    name=f"TD_FEAS_F_{rxn.id}",
                    expression={dg_var_name: 1.0, FU: m_dg_f},
                    ub=m_dg_f,
                )
            )
        # BU == 1 ⇒ DG ≥ 0. Skip if final_dg_lb ≥ 0 already.
        if final_dg_lb < 0:
            m_dg_b = -float(final_dg_lb)
            constraints.append(
                OptimizationConstraint(
                    name=f"TD_FEAS_B_{rxn.id}",
                    expression={dg_var_name: 1.0, BU: -m_dg_b},
                    lb=-m_dg_b,
                )
            )

    # ------------------------ Existing internals (unchanged) ------------------------

    def _add_split_flux_variables_and_mass_balance(
        self,
        model: "BaseMetabolicModel",
        variables: list[OptimizationVariable],
        constraints: list[OptimizationConstraint],
        compact: bool = False,
        net_map: dict[str, tuple[str, str]] | None = None,
    ) -> None:
        net_map = {} if net_map is None else net_map
        for rxn in model.reactions:
            f_var_name = rxn.forward_variable_name
            f_ub = max(
                0.0, rxn.upper_bound if rxn.upper_bound != float("inf") else BIGM
            )
            # With a net column present it carries the reaction's real bounds
            # and the split columns need only be non-negative. WITHOUT one, a
            # bound that does not straddle zero would simply be lost -- a
            # reaction with lb = 8.39 would be free to carry no flux, because
            # [0, ub] x [0, -lb] cannot express it. So in the compact form the
            # split columns carry the floor themselves, which is the convention
            # COBRApy and pyTFA use. Caught by a parity failure on e_coli_core:
            # dropping ATPM's 8.39 floor raised biomass from 0.8739 to 0.9166.
            f_lb = max(0.0, rxn.lower_bound) if compact else 0.0
            variables.append(
                OptimizationVariable(
                    name=f_var_name, lb=f_lb, ub=max(f_ub, f_lb),
                    type="continuous"
                )
            )

            r_var_name = rxn.reverse_variable_name
            r_ub = max(
                0.0, -rxn.lower_bound if rxn.lower_bound != -float("inf") else BIGM
            )
            r_lb = max(0.0, -rxn.upper_bound) if compact else 0.0
            variables.append(
                OptimizationVariable(
                    name=r_var_name, lb=r_lb, ub=max(r_ub, r_lb),
                    type="continuous"
                )
            )

            if compact:
                # No net column and no row defining it. The net flux is the
                # expression f - r wherever it is needed, which is how pyTFA
                # carries it. Saves one column and one row per reaction.
                net_map[rxn.id] = (f_var_name, r_var_name)
                continue
            variables.append(
                OptimizationVariable(
                    name=rxn.id,
                    lb=rxn.lower_bound,
                    ub=rxn.upper_bound,
                    type="continuous",
                )
            )
            constraints.append(
                OptimizationConstraint(
                    name=f"NET_FLUX_DEF_{rxn.id}",
                    expression={rxn.id: 1.0, f_var_name: -1.0, r_var_name: 1.0},
                    lb=0.0,
                    ub=0.0,
                )
            )

        # Same O(nonzeros) accumulation as build_fba_problem; see the note
        # there. Row order still follows `model.metabolites`.
        by_met: dict[str, dict[str, float]] = {}
        for rxn_loop in model.reactions:
            for met_obj, coeff in rxn_loop.metabolites.items():
                if abs(coeff) <= EPSILON:
                    continue
                expr = by_met.setdefault(met_obj.id, {})
                if compact:
                    # no net column exists: S v = 0 is written on f - r
                    f_n, r_n = net_map[rxn_loop.id]
                    expr[f_n] = expr.get(f_n, 0.0) + coeff
                    expr[r_n] = expr.get(r_n, 0.0) - coeff
                else:
                    expr[rxn_loop.id] = coeff

        for met in model.metabolites:
            stoich_expr = by_met.get(met.id)
            if stoich_expr:
                constraints.append(
                    OptimizationConstraint(
                        name=f"stoich_{met.id}",
                        expression=stoich_expr,
                        lb=0.0,
                        ub=0.0,
                    )
                )

    def _calculate_rt_constant(self, model: "ThermoModel") -> tuple[str, float, float]:
        dgr_units = "kj/mol"
        first_internal_rxn_with_thermo = next(
            (
                r
                for r in model.reactions
                if (not r.is_exchange) and r.thermo and "units" in r.thermo
            ),
            None,
        )
        if first_internal_rxn_with_thermo:
            dgr_units = first_internal_rxn_with_thermo.thermo["units"].lower()
        else:
            first_any_rxn_with_thermo = next(
                (r for r in model.reactions if r.thermo and "units" in r.thermo), None
            )
            if first_any_rxn_with_thermo:
                dgr_units = first_any_rxn_with_thermo.thermo["units"].lower()
            else:
                logger.warning(
                    f"Could not determine dG'r units for {model.id}. Defaulting to kJ/mol for RT."
                )

        r_const_val = R_GAS_KJ_PER_MOL_K
        if dgr_units == "kcal/mol":
            r_const_val = R_GAS_KJ_PER_MOL_K / JOULES_PER_CAL
        elif dgr_units != "kj/mol":
            logger.warning(f"Unsupported dG'r units '{dgr_units}'. Using R for kJ/mol.")
            dgr_units = "kj/mol"

        logger.info(
            f"Using R in {dgr_units}/mol.K ({r_const_val:.6f}) for TFBA problem."
        )
        rt = r_const_val * model.temperature_k
        return dgr_units, r_const_val, rt

    def _add_cc_shared_uncertainty_variables(
        self,
        model: "ThermoModel",
        variables: list[OptimizationVariable],
        ci_factor: float,
        constraints: list[OptimizationConstraint] | None = None,
    ) -> dict[str, int] | None:
        """Emit the shared block. Returns ``{reaction_id: row}`` or ``None``.

        ``None`` means the model carries no shared basis and every ``DGSTD``
        column stays independent — the historic behaviour, and what happens for
        thermo data with no Component-Contribution vectors.

        Each ``z_k`` is a standardised deviate of one direction of the
        covariance, so its natural range is ``±ci_factor``. A relaxation may
        widen an individual direction (``model.cc_component_slack``); widening
        ``z`` rather than a per-reaction σ is the only relaxation that stays
        inside the covariance model, and it is coupled by construction —
        relaxing one reaction relaxes every reaction that touches component k.

        Under the coordinate encoding this also emits the ``G_CC_c`` auxiliary
        columns and their defining ``CC_COORD_c`` rows — one per coordinate, not
        one per reaction, which is where the sparsity comes from. Passing no
        ``constraints`` list suppresses them and forces the flat form; the unit
        tests build hand-made bases that way.
        """
        basis = getattr(model, "cc_uncertainty_basis", None)
        if basis is None or basis.k == 0:
            return None

        slack = getattr(model, "cc_component_slack", None) or {}

        def widen_of(k: int) -> float:
            return float(slack.get(k, slack.get(str(k), 0.0)))

        for k in range(basis.k):
            widen = widen_of(k)
            variables.append(
                OptimizationVariable(
                    name=f"{CC_Z_PREFIX}{k}",
                    lb=-(ci_factor + widen),
                    ub=+(ci_factor + widen),
                    type="continuous",
                )
            )
        if slack:
            logger.info(
                "Correlated ΔG′° basis: %d of %d shared components widened by "
                "relaxation (max +%.4f on the ±%.2f bound).",
                len(slack),
                basis.k,
                max(float(v) for v in slack.values()),
                ci_factor,
            )

        factorization = self._cc_factorization(model, constraints)
        if factorization is not None and constraints is not None:
            w = factorization.coord_sqrt
            reach = [ci_factor + widen_of(k) for k in range(w.shape[1])]
            for c in range(factorization.n_coordinates):
                row = w[c]
                expr: dict[str, float] = {f"{CC_G_PREFIX}{c}": 1.0}
                bound = 0.0
                for k, raw in enumerate(row):
                    coeff = float(raw)
                    if abs(coeff) > CC_COEFF_TOL:
                        expr[f"{CC_Z_PREFIX}{k}"] = -coeff
                        bound += abs(coeff) * reach[k]
                # The bounds are implied by the row above, so they cannot move
                # the feasible set; they are here because a column the presolve
                # can bound is a column it can reason about.
                variables.append(
                    OptimizationVariable(
                        name=f"{CC_G_PREFIX}{c}",
                        lb=-bound,
                        ub=+bound,
                        type="continuous",
                    )
                )
                constraints.append(
                    OptimizationConstraint(
                        name=f"{CC_COORD_PREFIX}{c}", expression=expr, lb=0.0, ub=0.0
                    )
                )
            logger.info(
                "Correlated ΔG′° basis: %d coordinate columns over %d shared "
                "components; the coupling rows carry the reactions' own x_r.",
                factorization.n_coordinates,
                basis.k,
            )
        return basis.index()

    def _cc_factorization(
        self, model: "ThermoModel", constraints: list[OptimizationConstraint] | None
    ) -> Any:
        """The coordinate factorization to emit, or ``None`` for the flat form."""
        if constraints is None or self.cc_shared_block == "flat":
            return None
        basis = getattr(model, "cc_uncertainty_basis", None)
        if basis is None:
            return None
        return getattr(basis, "factorization", None)

    @staticmethod
    def _cc_box_widening(
        model: "ThermoModel", rxn_id: str, cc_index: dict[str, int] | None
    ) -> float:
        """``Σ_k |U[j,k]| · s_k`` — how far a relaxed component can move this reaction.

        Zero when nothing was relaxed, which is the normal case, so this costs a
        dict lookup on the usual path.
        """
        slack = getattr(model, "cc_component_slack", None)
        if not slack or cc_index is None or rxn_id not in cc_index:
            return 0.0
        basis = model.cc_uncertainty_basis
        row = cc_index[rxn_id]
        factorization = getattr(basis, "factorization", None)
        if factorization is not None:
            u_row = factorization.u_row(row)
            return sum(
                abs(u_row.get(int(k), 0.0)) * float(s_k) for k, s_k in slack.items()
            )
        dense = basis.U[row]
        total = 0.0
        for k, s_k in slack.items():
            idx = int(k)
            if 0 <= idx < dense.shape[0]:
                total += abs(float(dense[idx])) * float(s_k)
        return total

    def _add_cc_coupling_row(
        self,
        model: "ThermoModel",
        rxn_id: str,
        dgstd_var_name: str,
        eff_mean_dgr: float,
        variables: list[OptimizationVariable],
        constraints: list[OptimizationConstraint],
        ci_factor: float,
        cc_index: dict[str, int] | None,
        factorization: Any = None,
    ) -> None:
        """Tie ``DGSTD_<rxn>`` to the shared block.

        Coordinate form: ``DGSTD - Σ_c x_r[c]·G_CC_c - Σ_d direct[d]·z_d
        - slack_j·w_j = μ_j``. Flat form: ``DGSTD - U_j·z - slack_j·w_j = μ_j``.
        The two are the same equality; the first one references the coordinates
        this reaction actually has (median 4) instead of a dense row of ``U``.

        Reactions the basis does not cover get no row, and their ``DGSTD``
        column stays free inside its own box exactly as before.
        """
        if cc_index is None or rxn_id not in cc_index:
            return
        basis = model.cc_uncertainty_basis
        row = cc_index[rxn_id]

        expr: dict[str, float] = {dgstd_var_name: 1.0}
        if factorization is not None:
            offset = factorization.n_coord_directions
            for c, coeff in factorization.coord_rows[row].items():
                expr[f"{CC_G_PREFIX}{c}"] = expr.get(f"{CC_G_PREFIX}{c}", 0.0) - coeff
            for d, coeff in factorization.direct_rows[row].items():
                name = f"{CC_Z_PREFIX}{offset + d}"
                expr[name] = expr.get(name, 0.0) - coeff
        else:
            u_row = basis.U[row]
            for k in range(basis.k):
                coeff = float(u_row[k])
                if abs(coeff) > CC_COEFF_TOL:
                    expr[f"{CC_Z_PREFIX}{k}"] = -coeff

        slack_j = float(basis.floor_slack[row])
        if slack_j > CC_COEFF_TOL:
            w_name = f"{CC_W_PREFIX}{rxn_id}"
            variables.append(
                OptimizationVariable(
                    name=w_name, lb=-ci_factor, ub=+ci_factor, type="continuous"
                )
            )
            expr[w_name] = -slack_j

        constraints.append(
            OptimizationConstraint(
                name=f"{CC_COUPLING_PREFIX}{rxn_id}",
                expression=expr,
                lb=eff_mean_dgr,
                ub=eff_mean_dgr,
            )
        )

    def _add_thermo_use_fbn_variables_and_constraints(
        self,
        model: "ThermoModel",
        variables: list[OptimizationVariable],
        constraints: list[OptimizationConstraint],
        indicators: list[IndicatorConstraint],
        rt: float,
        dgr_units: str,
        formulation: FormulationType = DEFAULT_FORMULATION,
        *,
        compact: bool = False,
        ci_factor: float = DG_UNC_CI_FACTOR,
        cc_index: dict[str, int] | None = None,
        cc_factorization: Any = None,
    ) -> None:
        # Create LC variables first
        lc_variable_objects: dict[str, OptimizationVariable] = {}

        for met in model.metabolites:
            met_comp_id = met.compartment
            lc_lb_final, lc_ub_final = (
                model.min_log_concentration,
                model.max_log_concentration,
            )

            if (
                met_comp_id
                and met_comp_id in model.compartment_log_concentration_bounds
            ):
                comp_ln_min, comp_ln_max = model.compartment_log_concentration_bounds[
                    met_comp_id
                ]
                lc_lb_final, lc_ub_final = comp_ln_min, comp_ln_max

            fva_lc_min = met.thermo.get("fva_lc_min")
            fva_lc_max = met.thermo.get("fva_lc_max")
            prospective_lb, prospective_ub = lc_lb_final, lc_ub_final

            if fva_lc_min is not None:
                prospective_lb = max(lc_lb_final, float(fva_lc_min))
            if fva_lc_max is not None:
                prospective_ub = min(lc_ub_final, float(fva_lc_max))

            if prospective_lb > prospective_ub + EPSILON:
                logger.warning(
                    f"LC bounds for {met.id} inconsistent: derived [{prospective_lb:.3g}, {prospective_ub:.3g}]. "
                    f"Original: [{lc_lb_final:.3g}, {lc_ub_final:.3g}]. "
                    f"FVA: [{fva_lc_min}, {fva_lc_max}]. Using midpoint of original."
                )
                mid_point = (lc_lb_final + lc_ub_final) / 2.0
                lc_lb_final, lc_ub_final = (
                    mid_point - EPSILON * 10,
                    mid_point + EPSILON * 10,
                )
            else:
                lc_lb_final, lc_ub_final = prospective_lb, prospective_ub

            # Pin proton / water LC variables to their physiological values:
            # ln[H⁺] = −pH·ln(10) and ln[H₂O] = ln(1 M) = 0. The variables are
            # still emitted (bounds collapse to a single point) so downstream
            # VVA / IIS code that scans for ``LC_<met>`` names continues to find
            # them, and so anything reading a concentration back out of the
            # solution gets the physiological value rather than a free six
            # orders of magnitude.
            #
            # These two columns no longer reach any GIBBS row — see the H/H₂O
            # exclusion there — so the pin is what the LC variable *reports*,
            # not what constrains Δ_r G. Both are needed: the exclusion alone
            # would leave LC_h floating and misreport [H⁺]; the pin alone leaves
            # pH counted twice.
            is_proton, is_h2o = _is_proton_or_water(met)
            if is_h2o:
                lc_lb_final, lc_ub_final = 0.0, 0.0  # ln(1 M)
            elif is_proton:
                comp_ph = model.compartment_ph.get(met.compartment) if met_comp_id else None
                if comp_ph is None:
                    msg = (
                        f"Metabolite {met.id} appears to be a proton but its "
                        f"compartment {met.compartment!r} has no pH set in "
                        "model.compartment_ph. Cannot pin LC bound. Populate "
                        "compartment_ph before building the TFBA problem."
                    )
                    raise ThermodynamicDataError(msg)
                lc_h = -float(comp_ph) * math.log(10)
                lc_lb_final, lc_ub_final = lc_h, lc_h

            lc_var_name = f"LC_{met.id}"
            lc_var = OptimizationVariable(
                name=lc_var_name, lb=lc_lb_final, ub=lc_ub_final, type="continuous"
            )
            variables.append(lc_var)
            lc_variable_objects[lc_var_name] = lc_var

        for rxn in model.reactions:
            f_var_name = rxn.forward_variable_name
            r_var_name = rxn.reverse_variable_name

            variables.append(
                OptimizationVariable(name=rxn.forward_use_variable_name, type="binary")
            )
            variables.append(
                OptimizationVariable(name=rxn.backward_use_variable_name, type="binary")
            )
            if not compact:
                variables.append(
                    OptimizationVariable(
                        name=rxn.not_use_variable_name, type="binary")
                )

            # Mutual exclusion. With the not-used binary present this is an
            # exact three-way partition -- forward, backward, or carrying no
            # flux at all -- and the equality says exactly one holds. Without
            # it the statement weakens to "at most one direction", which is
            # what pyTFA encodes: a reaction at zero flux simply has both
            # direction binaries off.
            if compact:
                constraints.append(
                    OptimizationConstraint(
                        name=f"USE_SUM_{rxn.id}",
                        expression={
                            rxn.forward_use_variable_name: 1.0,
                            rxn.backward_use_variable_name: 1.0,
                        },
                        ub=1.0,
                    )
                )
            else:
                constraints.append(
                    OptimizationConstraint(
                        name=f"USE_SUM_{rxn.id}",
                        expression={
                            rxn.forward_use_variable_name: 1.0,
                            rxn.backward_use_variable_name: 1.0,
                            rxn.not_use_variable_name: 1.0,
                        },
                        lb=1.0,
                        ub=1.0,
                    )
                )

            # --- Flux on/off coupling: choose between big-M and indicator ---
            self._emit_flux_use_coupling(
                rxn=rxn,
                f_var_name=f_var_name,
                r_var_name=r_var_name,
                constraints=constraints,
                indicators=indicators,
                formulation=formulation,
                compact=compact,
            )

            if not rxn.is_exchange and rxn.thermo.get("is_thermo_calculated", False):
                logger.debug(
                    f"Adding thermo constraints for internal reaction: {rxn.id}"
                )
                self._add_dg_dgstd_gibbs_tdfeas_constraints(
                    model,
                    rxn,
                    variables,
                    constraints,
                    indicators,
                    rt,
                    dgr_units,
                    lc_variable_objects,
                    formulation=formulation,
                    ci_factor=ci_factor,
                    cc_index=cc_index,
                    cc_factorization=cc_factorization,
                )
            elif not rxn.is_exchange:
                logger.info(
                    f"Skipping GIBBS/TD_FEAS for internal {rxn.id} (is_thermo_calculated=False). Thermo: {rxn.thermo}"
                )

    @staticmethod
    def _select_bigm_dg(rxn: "StoikaReaction") -> float:
        """Pick the ΔG' cap for this reaction.

        Ordinary metabolic reactions (≤ ``BIGM_DG_LARGE_THRESHOLD``
        metabolites) use ``BIGM_DG = 500`` kJ/mol. Pseudo / polymer /
        multi-metabolite reactions use ``BIGM_DG_LARGE = 1000``, because
        their natural |ΔG'| span scales with metabolite count and a 500
        kJ/mol cap can spuriously cap the fallback below the realistic
        range. Biomass itself does not reach this code path
        (``is_thermo_calculated = False``).
        """
        try:
            n_mets = len(rxn.metabolites)
        except Exception:
            n_mets = 0
        if n_mets > BIGM_DG_LARGE_THRESHOLD:
            return BIGM_DG_LARGE
        return BIGM_DG

    def _add_dg_dgstd_gibbs_tdfeas_constraints(
        self,
        model: "ThermoModel",
        rxn: "StoikaReaction",
        variables: list[OptimizationVariable],
        constraints: list[OptimizationConstraint],
        indicators: list[IndicatorConstraint],
        rt: float,
        dgr_units: str,
        lc_variable_objects: dict[str, OptimizationVariable],
        formulation: FormulationType = DEFAULT_FORMULATION,
        *,
        ci_factor: float = DG_UNC_CI_FACTOR,
        cc_index: dict[str, int] | None = None,
        cc_factorization: Any = None,
    ) -> None:
        mean_dgr_raw = rxn.thermo.get("dG_prime_o_r")
        unc_dgr_raw = rxn.thermo.get("dG_prime_o_r_unc")
        effective_bigm_dg = self._select_bigm_dg(rxn)
        eff_mean_dgr, eff_unc_dgr = self._get_effective_dg_values(
            rxn.id, mean_dgr_raw, unc_dgr_raw, dgr_units, bigm_dg=effective_bigm_dg
        )

        # Widen the per-reaction Δ_r G'° uncertainty to a 95 % CI
        # envelope by scaling σ by 1.96 (DG_UNC_CI_FACTOR).  Without this,
        # DGSTD spans only ±1σ (~68 % CI), which over-constrains reactions
        # whose central estimate happens to land near a directional cliff
        # and forces the slack-relaxation fallback to fire more often
        # than necessary.  See Henry et al. 2007 §"Treatment of
        # uncertainty" and Mahamkali et al. 2021 (multiTFA).
        dgstd_lb = eff_mean_dgr - ci_factor * eff_unc_dgr
        dgstd_ub = eff_mean_dgr + ci_factor * eff_unc_dgr
        # A relaxation that widened shared components widens this reaction's own
        # box by exactly as much as those components can move it. Without this,
        # widening z would be invisible: the box would still pin DGSTD to
        # ±ci·σ and the relaxation would have no effect on anything.
        extra = self._cc_box_widening(model, rxn.id, cc_index)
        dgstd_lb -= extra
        dgstd_ub += extra
        dgstd_var_name = f"DGSTD_{rxn.id}"
        variables.append(
            OptimizationVariable(
                name=dgstd_var_name, lb=dgstd_lb, ub=dgstd_ub, type="continuous"
            )
        )
        # Couple this column to the shared basis. The box above stays: it is the
        # reaction's own marginal interval, and the coupling only removes the
        # combinations of columns that no single parameter draw can produce.
        self._add_cc_coupling_row(
            model,
            rxn.id,
            dgstd_var_name,
            eff_mean_dgr,
            variables,
            constraints,
            ci_factor,
            cc_index,
            cc_factorization,
        )

        # Which metabolites carry an ``RT·ν·LC`` term. H and H₂O do not — see
        # the GIBBS row below for why — and the DG bound has to be derived from
        # the same set the row is built from, or the column's box contradicts
        # its own defining equality.
        gibbs_mets = [
            (met, stoich_coeff)
            for met, stoich_coeff in rxn.metabolites.items()
            if not any(_is_proton_or_water(met))
        ]

        sum_s_lc_term_min = 0.0
        sum_s_lc_term_max = 0.0
        for met, stoich_coeff in gibbs_mets:
            lc_var = lc_variable_objects.get(f"LC_{met.id}")
            lc_met_lb, lc_met_ub = (
                (lc_var.lb, lc_var.ub)
                if lc_var
                else (model.min_log_concentration, model.max_log_concentration)
            )
            if stoich_coeff > 0:  # Product
                sum_s_lc_term_min += stoich_coeff * lc_met_lb
                sum_s_lc_term_max += stoich_coeff * lc_met_ub
            else:  # Reactant
                sum_s_lc_term_min += stoich_coeff * lc_met_ub
                sum_s_lc_term_max += stoich_coeff * lc_met_lb

        dg_lb_from_thermo_calc = dgstd_lb + rt * sum_s_lc_term_min
        dg_ub_from_thermo_calc = dgstd_ub + rt * sum_s_lc_term_max

        fva_dg_actual_min = rxn.thermo.get("fva_dg_actual_min")
        fva_dg_actual_max = rxn.thermo.get("fva_dg_actual_max")

        final_dg_lb = dg_lb_from_thermo_calc
        final_dg_ub = dg_ub_from_thermo_calc

        if fva_dg_actual_min is not None:
            final_dg_lb = max(final_dg_lb, float(fva_dg_actual_min))
        if fva_dg_actual_max is not None:
            final_dg_ub = min(final_dg_ub, float(fva_dg_actual_max))

        if final_dg_lb > final_dg_ub + EPSILON:
            logger.warning(
                f"Final DG bounds for {rxn.id} became inconsistent after VVA application: "
                f"[{final_dg_lb:.3g}, {final_dg_ub:.3g}]. Thermo-calc range was: "
                f"[{dg_lb_from_thermo_calc:.3g}, {dg_ub_from_thermo_calc:.3g}]. "
                f"VVA DG_actual range was: [{fva_dg_actual_min}, {fva_dg_actual_max}]. "
                "Using midpoint of thermo-calc range as fallback."
            )
            mid_dg = (dg_lb_from_thermo_calc + dg_ub_from_thermo_calc) / 2.0
            final_dg_lb, final_dg_ub = mid_dg - EPSILON * 100, mid_dg + EPSILON * 100

        dg_var_name = f"DG_{rxn.id}"
        variables.append(
            OptimizationVariable(
                name=dg_var_name, lb=final_dg_lb, ub=final_dg_ub, type="continuous"
            )
        )

        # ``DG = DGSTD + RT · Σ ν·LC``, over every metabolite except H and H₂O
        # (legacy's ``if metFormula not in ["H", "H2O"]``; audit §1.5).
        #
        # Leaving the proton in double-counts pH. ``DGSTD`` is already the
        # standard *biochemical* Δ_r G'° at the compartment's pH: the Legendre
        # transform folded ``+ N_H·RT·ln(10)·pH`` into every non-proton
        # Δ_f G'° when the metabolites were curated, which is why
        # ``DGSTD_ATPM = −32.905`` matches eQuilibrator's ``standard_dg_prime``
        # and ``DGSTD_MDH = +25.88`` its literature value at pH 7.6. A pinned
        # ``LC_h_c`` then adds ``2.479 × (−17.49965) = −43.38 kJ/mol`` per net
        # cytosolic proton on top of a term that is already in there.
        #
        # Water's ``LC`` is pinned at ln(1 M) = 0, so dropping it changes no
        # number today; it is dropped because the row should not depend on that
        # pin staying in place.
        #
        # The proton's *gradient* across a membrane is not lost by this: it
        # arrives through the proton-bath term in
        # ``thermo.calculations._legendre_ph_frame_kj``. The two halves are one
        # decision — protons belong to exactly one of them.
        #
        # The two halves do NOT use the same ``R``, and it is worth being exact
        # about which. This row uses ``R_GAS_KJ_PER_MOL_K`` (CODATA). Since
        # 2026-08-09 the proton-bath term uses
        # ``calculations.LEGENDRE_BATH_R_KJ_PER_MOL_K``, which is
        # eQuilibrator's truncated ``8.31e-3`` — one constant for every
        # metabolite, chosen so the term cancels the ``R`` already inside every
        # Δ_f G'° it re-frames (see that constant's docstring; with CODATA here
        # instead, ``H2Otpp`` picks up 3.7 milli-kJ/mol at σ = 0 and iML1515
        # loses half its raw TFBA growth). Before that change the term read a
        # per-metabolite slope, which happened to put CODATA's ``R`` on the free
        # proton — so the proton pairing used to match this row and now does
        # not. The residue is one-sided and bounded:
        # ``(R_CODATA − R_eq)·T·ln(10) = 0.0031 kJ/mol`` per net transported
        # proton per pH unit, i.e. 0.0018 kJ/mol across E. coli's 0.6-unit c↔p
        # step. Unifying ``EQ_R_KJ_PER_MOL_K`` with CODATA would remove it at
        # the cost of eQuilibrator bit-parity on every Δ_f G'°.
        expr_gibbs = {dg_var_name: 1.0, dgstd_var_name: -1.0}
        for met, stoich_coeff in gibbs_mets:
            expr_gibbs[f"LC_{met.id}"] = -stoich_coeff * rt
        constraints.append(
            OptimizationConstraint(
                name=f"GIBBS_{rxn.id}", expression=expr_gibbs, lb=0.0, ub=0.0
            )
        )

        # Thermodynamic feasibility coupling: FU=1 ⇒ DG ≤ 0, BU=1 ⇒ DG ≥ 0.
        # Per-element tight Big-M is derived from final_dg_lb / final_dg_ub —
        # both already FVA-tightened above — keeping the matrix coefficients
        # close to the natural DG scale rather than inflated by a global Big-M.
        self._emit_td_feas(
            rxn=rxn,
            dg_var_name=dg_var_name,
            final_dg_lb=final_dg_lb,
            final_dg_ub=final_dg_ub,
            constraints=constraints,
            indicators=indicators,
            formulation=formulation,
        )

    def _get_effective_dg_values(
        self,
        rxn_id: str,
        mean_dgr_raw: Any,
        unc_dgr_raw: Any,
        dgr_units: str,
        bigm_dg: float = BIGM_DG,
    ) -> tuple[float, float]:
        """Sanitize raw ΔG'° inputs against a per-reaction ``bigm_dg`` cap.

        ``bigm_dg`` is the per-reaction ΔG' cap selected by
        :meth:`_select_bigm_dg`. Default ``BIGM_DG`` (500 kJ/mol) is used
        when the caller does not pass one, preserving backward
        compatibility for any direct use of this helper.
        """
        eff_mean_dgr: float
        if mean_dgr_raw is None:
            eff_mean_dgr = bigm_dg
        elif isinstance(mean_dgr_raw, (int, float)) and math.isinf(mean_dgr_raw):
            eff_mean_dgr = bigm_dg * (1 if mean_dgr_raw > 0 else -1)
        elif (
            isinstance(mean_dgr_raw, (int, float))
            and abs(mean_dgr_raw) > bigm_dg * 1000
        ):
            eff_mean_dgr = bigm_dg * 1000 * (1 if mean_dgr_raw > 0 else -1)
        elif isinstance(mean_dgr_raw, (int, float)) and (
            abs(mean_dgr_raw - bigm_dg) < EPSILON
            or abs(mean_dgr_raw - (-bigm_dg)) < EPSILON
        ):
            eff_mean_dgr = float(mean_dgr_raw)
        else:
            try:
                eff_mean_dgr = float(mean_dgr_raw)
            except (ValueError, TypeError):
                eff_mean_dgr = bigm_dg
                logger.warning(
                    f"Rxn {rxn_id} dG'°r ('{mean_dgr_raw}') invalid. Using {bigm_dg} [{dgr_units}]."
                )

        eff_unc_dgr: float
        if unc_dgr_raw is None or (
            isinstance(unc_dgr_raw, (int, float)) and math.isinf(unc_dgr_raw)
        ):
            eff_unc_dgr = bigm_dg
        elif isinstance(unc_dgr_raw, (int, float)) and unc_dgr_raw < 0:
            eff_unc_dgr = abs(float(unc_dgr_raw))
            logger.warning(
                f"Rxn {rxn_id} dG'°r_unc ({unc_dgr_raw}) negative. Using abs value."
            )
        elif isinstance(unc_dgr_raw, (int, float)) and unc_dgr_raw >= bigm_dg * 10:
            eff_unc_dgr = bigm_dg * 10
            logger.warning(
                f"Rxn {rxn_id} dG'°r_unc ({unc_dgr_raw}) very large. Capping."
            )
        else:
            try:
                eff_unc_dgr = float(unc_dgr_raw)
            except (ValueError, TypeError):
                eff_unc_dgr = bigm_dg
                logger.warning(
                    f"Rxn {rxn_id} dG'°r_unc ('{unc_dgr_raw}') invalid. Using {bigm_dg} [{dgr_units}]."
                )

        return eff_mean_dgr, eff_unc_dgr
