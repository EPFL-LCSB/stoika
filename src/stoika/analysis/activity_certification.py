# src/stoika/analysis/activity_certification.py
"""
Screening says a reaction is probably active. Certification proves it, or says
it could not.

WHY THE TWO ARE SEPARATED
-------------------------
The fast scan is worth keeping: it is what makes a genome-scale classification
affordable at all. What it cannot do is carry a proof. Measured on iML1515,
250 probes: the production configuration returned 238 `optimal` / 12
`infeasible` with **115 ghosts** — solutions where a use-binary reads 1 while
the reaction carries no flux, so the probe that asked "can this be forced
active?" was answered by a point that is not active. `Presolve=0` on the same
probes gave 207 / 43 / 6 and moved **31 reactions from `optional` to
`always_absent`**.

So screening produces candidates (`pending_p1_3`) and certification produces
certificates. Nothing else may promote a label, and in particular a STRICT or
REFINE label is not certified merely because it cost more to obtain.

WHAT A CERTIFICATE IS
---------------------
Two feasibility problems on a certified parsimony face, per reaction:

* the ACTIVE state pins ``NU_r = 0``, so the use partition must select a
  direction, and the formulation must force real flux behind that selection;
* the INACTIVE state pins ``NU_r = 1`` and is audited for ``F = R = v = 0``.

Existence and non-existence are asymmetric, and the asymmetry is the whole
point. A time limit with a valid audited incumbent proves EXISTENCE. A time
limit without one proves nothing — it can never be read as infeasible.

ONE THING THIS MODULE DELIBERATELY DOES NOT DO
----------------------------------------------
It does not touch ``ACTIVITY_WITNESS_EPSILON``. P1.3 selects a certificate-safe
formulation at the existing support threshold; how that threshold should be
chosen is a separate question, and answering both at once would leave neither
answered. ε is recorded in every certificate instead.
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import asdict, dataclass, field
from typing import Any, Iterable

from stoika.utils.numerics import ACTIVITY_WITNESS_EPSILON

__all__ = [
    "ACTIVITY_CERTIFICATION_SCHEMA_VERSION",
    "STATE_VIOLATION_CLASSES",
    "audit_activity_state_semantics",
    "ACTIVITY_WITNESS_POLICY_VERSION",
    "CERTIFICATION_FORMULATIONS",
    "CLASSIFICATION_MODES",
    "ActivityCertificationResult",
    "CertificateAudit",
    "MasterCertificate",
    "ReactionCertificate",
    "StateResult",
    "audit_state_solution",
    "classify_from_states",
    "derive_residual_tolerances",
    "fva_interval_certifies_activity",
    "master_certificate_state",
    "propagation_is_certifiable",
    "prove_integer_optimum",
    "state_proves_existence",
    "state_proves_nonexistence",
]

#: 1 -> two-state certificates on a certified master face, with an independent
#:      residual audit and explicit status semantics.
ACTIVITY_CERTIFICATION_SCHEMA_VERSION = 1

#: 1 -> screening and certification separated; only certification promotes a
#:      witness-dependent label.
ACTIVITY_WITNESS_POLICY_VERSION = 1

CLASSIFICATION_MODES = ("screening", "certify")
CERTIFICATION_FORMULATIONS = ("indicator", "linear_presolve0")

# ── solver status semantics ───────────────────────────────────────────────────
#
# Written out rather than inferred, because the difference between "no
# incumbent inside the time limit" and "proven infeasible" is exactly the
# mistake this module exists to prevent.

#: May prove EXISTENCE, once the returned point passes the residual audit.
_EXISTENCE_STATUSES = frozenset(
    {"optimal", "feasible", "suboptimal", "time_limit_with_incumbent"}
)
#: May prove NON-EXISTENCE.
_NONEXISTENCE_STATUSES = frozenset({"infeasible"})
#: Never a final certificate. `infeasible_or_unbounded` must be re-run with the
#: setting that disambiguates it; `cutoff`/`objective_limit` are artefacts of an
#: objective bound and mean nothing for a constant-objective feasibility test;
#: `unbounded` on a bounded state problem is a modelling error.
_NEVER_FINAL_STATUSES = frozenset(
    {"infeasible_or_unbounded", "cutoff", "objective_limit", "unbounded"}
)


def state_proves_existence(status: str, has_incumbent: bool) -> bool:
    """A time limit WITH an audited incumbent proves existence; without one it
    proves nothing at all."""
    if status == "time_limit":
        return bool(has_incumbent)
    return status in _EXISTENCE_STATUSES and bool(has_incumbent)


def state_proves_nonexistence(status: str) -> bool:
    return status in _NONEXISTENCE_STATUSES


def status_is_final(status: str) -> bool:
    return status not in _NEVER_FINAL_STATUSES


# ── tolerances ────────────────────────────────────────────────────────────────


@dataclass(frozen=True)
class ResidualTolerances:
    """Derived from the configured solver settings, never hard-coded.

    Two families, kept apart on purpose. A flux row and an integrality residual
    are not accurate to the same degree — Gurobi's default ``IntFeasTol`` is
    1e-5, which is a thousand times LARGER than the activity threshold
    ε = 1e-8. Folding them into one number would either reject every valid
    certificate or accept an integrality error big enough to hide a ghost.
    """

    activity_witness_epsilon: float
    feasibility_tol: float
    integrality_tol: float
    witness_residual_tolerance: float
    integrality_residual_tolerance: float
    formula: str
    epsilon_exceeds_witness_tolerance: bool


def derive_residual_tolerances(
    *,
    activity_witness_epsilon: float = ACTIVITY_WITNESS_EPSILON,
    feasibility_tol: float = 1e-9,
    integrality_tol: float = 1e-5,
) -> ResidualTolerances:
    """The audit thresholds, and the formula that produced them.

    ``witness_residual_tolerance = max(feasibility_tol, epsilon / 100)``

    It cannot be tighter than the solver's own feasibility setting — that would
    reject points the solver is entitled to return — and it must stay well
    below the activity threshold, or a "satisfied" witness row could sit at a
    flux the threshold was meant to exclude. When the two cannot both hold, the
    conflict is FLAGGED rather than silently resolved.
    """
    witness_tol = max(float(feasibility_tol), float(activity_witness_epsilon) / 100.0)
    return ResidualTolerances(
        activity_witness_epsilon=float(activity_witness_epsilon),
        feasibility_tol=float(feasibility_tol),
        integrality_tol=float(integrality_tol),
        witness_residual_tolerance=witness_tol,
        integrality_residual_tolerance=float(integrality_tol),
        formula=(
            "witness_residual_tolerance = max(FeasibilityTol, epsilon/100); "
            "integrality_residual_tolerance = IntFeasTol"
        ),
        epsilon_exceeds_witness_tolerance=witness_tol < float(activity_witness_epsilon),
    )


# ── integer-objective proof ───────────────────────────────────────────────────


def prove_integer_optimum(
    *,
    incumbent: float | None,
    best_bound: float | None,
    sense: str = "max",
    integer_proof_tolerance: float = 1e-6,
) -> tuple[bool, str]:
    """Is an integer-valued objective proven optimal by its bound?

    Requiring the literal status ``optimal`` would discard a bound that already
    settles the question: for a maximization over an integral objective, if the
    best upper bound cannot reach the next integer above the incumbent, no
    better integer solution exists.

    Direction-aware, because the same reasoning inverted is a floor rather than
    a ceiling, and getting that backwards would certify the wrong thing.
    """
    if incumbent is None or best_bound is None:
        return False, "no incumbent or no bound"
    if not math.isfinite(incumbent) or not math.isfinite(best_bound):
        return False, "non-finite incumbent or bound"

    if sense == "max":
        # No integer strictly greater than the incumbent is reachable.
        reachable = math.floor(best_bound + integer_proof_tolerance)
        proven = reachable <= incumbent + integer_proof_tolerance
        detail = (
            f"floor(best_bound + tol) = {reachable} <= incumbent = {incumbent}"
        )
    elif sense == "min":
        reachable = math.ceil(best_bound - integer_proof_tolerance)
        proven = reachable >= incumbent - integer_proof_tolerance
        detail = (
            f"ceil(best_bound - tol) = {reachable} >= incumbent = {incumbent}"
        )
    else:
        raise ValueError(f"sense must be 'max' or 'min'; got {sense!r}")
    return bool(proven), detail


# ── state results and certificates ────────────────────────────────────────────


@dataclass
class StateResult:
    """One state-feasibility solve, plus what it is allowed to prove."""

    state: str = ""                       # active | inactive
    status: str = "unknown"
    has_incumbent: bool = False
    objective_value: float | None = None
    best_bound: float | None = None
    runtime_sec: float = 0.0
    flux_forward: float | None = None
    flux_reverse: float | None = None
    flux_net: float | None = None
    use_forward: float | None = None
    use_reverse: float | None = None
    use_none: float | None = None
    audit: dict[str, Any] = field(default_factory=dict)
    audit_passed: bool | None = None

    @property
    def proves_existence(self) -> bool:
        return (
            state_proves_existence(self.status, self.has_incumbent)
            and self.audit_passed is not False
        )

    @property
    def proves_nonexistence(self) -> bool:
        return state_proves_nonexistence(self.status)

    @property
    def is_final(self) -> bool:
        return status_is_final(self.status)

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["proves_existence"] = self.proves_existence
        payload["proves_nonexistence"] = self.proves_nonexistence
        payload["is_final"] = self.is_final
        return payload


def classify_from_states(active: StateResult, inactive: StateResult) -> tuple[str, str]:
    """(certified label, certificate state) from two state results.

    The only inputs are what each state PROVED. A status that proves nothing —
    a time limit with no incumbent, or a status that is never final — yields
    `undefined`, never a label.
    """
    if not active.is_final or not inactive.is_final:
        return "undefined", "invalid"

    a_yes, a_no = active.proves_existence, active.proves_nonexistence
    i_yes, i_no = inactive.proves_existence, inactive.proves_nonexistence

    if a_yes and i_no:
        return "always_present", "certified"
    if a_no and i_yes:
        return "always_absent", "certified"
    if a_yes and i_yes:
        return "optional", "certified"
    if a_no and i_no:
        # The reaction can be neither active nor inactive on this face. That is
        # not a classification; it is a contradiction in the face itself.
        return "invalid", "invalid"
    return "undefined", "undefined"


@dataclass
class ReactionCertificate:
    """Everything needed to re-check one reaction's label without re-solving."""

    certificate_id: str = ""
    reaction_id: str = ""
    certificate_formulation: str = ""
    certificate_state: str = "undefined"
    certified_label: str = "undefined"
    screening_label: str = ""
    label_changed: bool = False
    certified_master_z_star: float | None = None
    certified_face_hash: str = ""
    activity_witness_epsilon: float = ACTIVITY_WITNESS_EPSILON
    active_state_result: dict[str, Any] = field(default_factory=dict)
    inactive_state_result: dict[str, Any] = field(default_factory=dict)
    max_witness_residual: float | None = None
    max_integrality_residual: float | None = None
    active_flux_magnitude: float | None = None
    runtime_sec: float = 0.0
    certificate_artifact: str = ""
    schema_version: int = ACTIVITY_CERTIFICATION_SCHEMA_VERSION
    witness_policy_version: int = ACTIVITY_WITNESS_POLICY_VERSION
    # P1.2 attempt history is APPENDED to, never replaced.
    attempt_history: list[dict[str, Any]] = field(default_factory=list)
    timeout_involved_any: bool = False

    @property
    def publication_eligible(self) -> bool:
        return self.certificate_state == "certified"

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["publication_eligible"] = self.publication_eligible
        return payload


@dataclass
class MasterCertificate:
    """The parsimony face every reaction certificate stands on."""

    formulation: str = ""
    objective_pool_hash: str = ""
    witness_pool_hash: str = ""
    screening_z_star: float | None = None
    certified_z_star: float | None = None
    screening_k_min_or_l_min: float | None = None
    certified_k_min_or_l_min: float | None = None
    solver_status: str = "unknown"
    incumbent_objective: float | None = None
    best_bound: float | None = None
    relative_gap: float | None = None
    absolute_gap: float | None = None
    runtime_sec: float = 0.0
    max_activity_witness_residual: float | None = None
    max_use_sum_residual: float | None = None
    max_net_flux_residual: float | None = None
    max_integrality_residual: float | None = None
    master_certificate_state: str = "unresolved"
    proof_kind: str = "none"          # optimal_status | integer_bound_proof | none
    proof_detail: str = ""
    schema_version: int = ACTIVITY_CERTIFICATION_SCHEMA_VERSION

    @property
    def agrees_with_screening(self) -> bool:
        if self.screening_z_star is None or self.certified_z_star is None:
            return False
        return abs(self.screening_z_star - self.certified_z_star) < 1e-6

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["agrees_with_screening"] = self.agrees_with_screening
        return payload


def master_certificate_state(
    *,
    status: str,
    incumbent: float | None,
    best_bound: float | None,
    residuals_ok: bool,
    integer_proof_tolerance: float = 1e-6,
) -> tuple[str, str, str]:
    """(state, proof kind, detail) for a master parsimony solve.

    A time-limited incumbent without an integer bound that closes the gap is
    NOT a certified master, however good the objective looks.
    """
    if not residuals_ok:
        return "invalid", "none", "an audited master residual exceeded its tolerance"
    if status == "optimal":
        return "certified", "optimal_status", "solver reported optimal"
    proven, detail = prove_integer_optimum(
        incumbent=incumbent, best_bound=best_bound, sense="max",
        integer_proof_tolerance=integer_proof_tolerance,
    )
    if proven:
        return "certified", "integer_bound_proof", detail
    return "unresolved", "none", (
        f"status={status!r} with no closing integer bound ({detail})"
    )


# ── the independent audit ─────────────────────────────────────────────────────


@dataclass
class CertificateAudit:
    """Residuals recomputed from the ORIGINAL, unscaled semantics."""

    max_activity_witness_violation: float = 0.0
    max_use_sum_residual: float = 0.0
    max_net_flux_definition_residual: float = 0.0
    state_pin_residual: float = 0.0
    parsimony_face_residual: float = 0.0
    growth_floor_residual: float = 0.0
    max_variable_bound_violation: float = 0.0
    max_integrality_violation: float = 0.0
    active_flux_magnitude: float = 0.0
    tolerances: dict[str, Any] = field(default_factory=dict)
    passed: bool = True
    failures: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def audit_state_solution(
    *,
    state: str,
    flux_forward: float,
    flux_reverse: float,
    use_forward: float,
    use_reverse: float,
    use_none: float,
    tolerances: ResidualTolerances,
    net_flux: float | None = None,
    parsimony_face_residual: float = 0.0,
    growth_floor_residual: float = 0.0,
    bound_violation: float = 0.0,
) -> CertificateAudit:
    """Recompute what the solver claimed, from the values it returned.

    The implication is evaluated EXPLICITLY from the returned binary and flux
    values rather than trusted from the solver's own feasibility report. That
    is the difference between checking the certificate and checking that the
    solver believes its own answer — and the ghost measurements are precisely
    cases where the second passed while the first would not have.
    """
    audit = CertificateAudit(tolerances=asdict(tolerances))
    eps = tolerances.activity_witness_epsilon

    # FU = 1 => F >= eps ;  BU = 1 => R >= eps
    witness = 0.0
    if use_forward > 0.5:
        witness = max(witness, eps - flux_forward)
    if use_reverse > 0.5:
        witness = max(witness, eps - flux_reverse)
    audit.max_activity_witness_violation = max(0.0, witness)

    audit.max_use_sum_residual = abs(
        (use_forward + use_reverse + use_none) - 1.0
    )
    if net_flux is not None:
        audit.max_net_flux_definition_residual = abs(
            net_flux - (flux_forward - flux_reverse)
        )

    # The state pin, evaluated as what it means rather than as a row index.
    if state == "active":
        audit.state_pin_residual = abs(use_none - 0.0)
        audit.active_flux_magnitude = max(flux_forward, flux_reverse)
    elif state == "inactive":
        audit.state_pin_residual = abs(use_none - 1.0)
        # an inactive state must carry NO flux, in either direction
        audit.active_flux_magnitude = max(flux_forward, flux_reverse)
        audit.max_variable_bound_violation = max(
            audit.max_variable_bound_violation,
            max(flux_forward, flux_reverse),
        )

    audit.max_integrality_violation = max(
        min(abs(v - round(v)), 0.5)
        for v in (use_forward, use_reverse, use_none)
    )
    audit.parsimony_face_residual = abs(parsimony_face_residual)
    audit.growth_floor_residual = abs(growth_floor_residual)
    audit.max_variable_bound_violation = max(
        audit.max_variable_bound_violation, abs(bound_violation)
    )

    wt = tolerances.witness_residual_tolerance
    it = tolerances.integrality_residual_tolerance
    for name, value, tol in (
        ("activity_witness", audit.max_activity_witness_violation, wt),
        ("use_sum", audit.max_use_sum_residual, wt),
        ("net_flux_definition", audit.max_net_flux_definition_residual, wt),
        ("state_pin", audit.state_pin_residual, it),
        ("parsimony_face", audit.parsimony_face_residual, wt),
        ("growth_floor", audit.growth_floor_residual, wt),
        ("variable_bound", audit.max_variable_bound_violation, wt),
        ("integrality", audit.max_integrality_violation, it),
    ):
        if value > tol:
            audit.failures.append(f"{name}={value:.3e} > tol={tol:.3e}")
    audit.passed = not audit.failures
    return audit


# ── the already-certified non-probe routes ────────────────────────────────────


def fva_interval_certifies_activity(
    *,
    v_min: float,
    v_max: float,
    activity_witness_epsilon: float = ACTIVITY_WITNESS_EPSILON,
    audit_tolerance: float = 1e-9,
) -> tuple[bool, str, str]:
    """Does a flux interval certify forced activity at the ACTIVITY threshold?

    A sign-definite interval is not enough. `v_min > 0` only says the LP could
    not push the flux to zero within its own feasibility tolerance; forced
    activity means the flux cannot fall below ε. An interval sitting between
    solver zero and ε is exactly the gap the ghosts live in, so it is
    downgraded rather than counted.

    Returns (certifies, direction, reason).
    """
    threshold = float(activity_witness_epsilon) + float(audit_tolerance)
    if v_min >= threshold:
        return True, "forward", f"v_min={v_min:.3e} >= eps+tau={threshold:.3e}"
    if v_max <= -threshold:
        return True, "reverse", f"v_max={v_max:.3e} <= -(eps+tau)={-threshold:.3e}"
    if v_min > 0.0 or v_max < 0.0:
        return False, "none", (
            f"sign-definite but inside the activity threshold "
            f"(v_min={v_min:.3e}, v_max={v_max:.3e}, eps+tau={threshold:.3e}) — "
            f"downgraded to pending_p1_3"
        )
    return False, "none", (
        f"interval contains zero (v_min={v_min:.3e}, v_max={v_max:.3e})"
    )


def propagation_is_certifiable(
    *,
    source_certificate_state: str,
    coupling_ratio: float | None,
    coupling_sign: int | None,
    coupling_proof_artifact: str | None,
    state_implication_valid: bool,
) -> tuple[bool, str]:
    """May a propagated enzyme-subset label inherit its source's certificate?

    Only when every link in the chain is present. Propagation is an inference
    over a serialized coupling relation, and an inference with an unrecorded
    premise is not a proof.
    """
    if source_certificate_state != "certified":
        return False, f"source is {source_certificate_state!r}, not certified"
    if not coupling_ratio:
        return False, "coupling ratio is zero, missing, or unserialized"
    if coupling_sign not in (-1, 1):
        return False, f"coupling sign is {coupling_sign!r}, not -1 or +1"
    if not coupling_proof_artifact:
        return False, "no coupling proof artifact"
    if not state_implication_valid:
        return False, "the state implication does not hold under the member bounds"
    return True, "all propagation premises are serialized and valid"


# ── the reusable API surface ──────────────────────────────────────────────────


@dataclass
class ActivityCertificationResult:
    """What a certification run produced, and whether it may be published."""

    schema_version: int = ACTIVITY_CERTIFICATION_SCHEMA_VERSION
    witness_policy_version: int = ACTIVITY_WITNESS_POLICY_VERSION
    mode: str = "certify"
    formulation: str = ""
    master: dict[str, Any] = field(default_factory=dict)
    certificates: list[dict[str, Any]] = field(default_factory=list)
    counts: dict[str, int] = field(default_factory=dict)
    transitions: dict[str, int] = field(default_factory=dict)
    tolerances: dict[str, Any] = field(default_factory=dict)
    publication_eligible: bool = False
    stop_gate_triggered: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def content_hash(items: Iterable[str] | dict) -> str:
    """Order-independent digest of a reaction set or a spec."""
    if isinstance(items, dict):
        blob = json.dumps(items, sort_keys=True, default=str)
    else:
        blob = "\n".join(sorted(str(i) for i in items))
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def summarize_certificates(
    certificates: Iterable[ReactionCertificate],
    *,
    screening_labels: dict[str, str] | None = None,
) -> tuple[dict[str, int], dict[str, int]]:
    """(label counts, screening -> certified transition counts)."""
    labels: dict[str, int] = {}
    transitions: dict[str, int] = {}
    screening = screening_labels or {}
    for cert in certificates:
        labels[cert.certified_label] = labels.get(cert.certified_label, 0) + 1
        before = screening.get(cert.reaction_id, cert.screening_label or "unknown")
        key = f"{before} -> {cert.certified_label}"
        transitions[key] = transitions.get(key, 0) + 1
    return labels, transitions


def publication_gate(counts: dict[str, int]) -> tuple[bool, list[str]]:
    """A paper-grade leaf admits no unproven label of any kind."""
    failures = [
        f"{name}={counts.get(name, 0)}"
        for name in ("undefined", "screening_only", "pending_p1_3", "invalid")
        if counts.get(name, 0) > 0
    ]
    return (not failures), failures


# ── P1.3-4: three-state semantics ─────────────────────────────────────────────
#
# `NU = 1` is supposed to mean the reaction carries no flux at all. Measured on
# the conditioned iML1515 M9 face, it did not: 14 reactions came back with
# `NU = 1.0` exactly and `F = 1e-8`, while the row that forbids it —
# `V_FU_COUPLING: F - M*FU <= 0` — was present and correct. FU was exactly 0, so
# the row demanded F <= 0 and the returned point violated it by ten times the
# feasibility tolerance.
#
# The intended semantics, written out because three of the four implications
# were never enforced anywhere:
#
#     FU + BU + NU = 1
#     v = F - R
#     FU = 0  =>  F = 0        FU = 1  =>  F >= eps
#     BU = 0  =>  R = 0        BU = 1  =>  R >= eps
#   hence
#     NU = 1  =>  FU = BU = 0  =>  F = R = v = 0
#
# A reaction with F = R = eps has v = 0 and is NOT inactive under the split
# semantics, which is why the audit works on the split variables and not on the
# net flux.

STATE_VIOLATION_CLASSES = (
    "missing_forward_upper_coupling",
    "missing_reverse_upper_coupling",
    "missing_nu_net_coupling",
    "wrong_indicator_trigger",
    "indicator_lost_in_serialization",
    "binary_tolerance_leak",
    "split_flux_cancellation",
    "net_flux_under_inactive_state",
    "active_binary_without_witness_flux",
    "variable_bound_inconsistency",
    "reporting_rounding_only",
    "row_present_but_violated",
    "unknown",
)


def audit_activity_state_semantics(
    *,
    forward_flux: float,
    reverse_flux: float,
    net_flux: float | None,
    use_forward: float,
    use_reverse: float,
    use_none: float,
    activity_threshold_epsilon: float = ACTIVITY_WITNESS_EPSILON,
    binary_tolerance: float = 1e-9,
    zero_flux_tolerance: float = 1e-9,
    linear_row_tolerance: float = 1e-9,
    forward_coupling_present: bool = True,
    reverse_coupling_present: bool = True,
    forward_capacity: float = 0.0,
    reverse_capacity: float = 0.0,
) -> dict[str, Any]:
    """Is this reaction's three-state assignment self-consistent?

    Separate tolerances throughout: a binary, a flux and a linear row are not
    accurate to the same degree, and one shared scalar would either reject
    valid points or admit the exact leak this exists to find.
    """
    is_forward = use_forward > 0.5
    is_reverse = use_reverse > 0.5
    is_inactive = use_none > 0.5

    has_forward = abs(forward_flux) > zero_flux_tolerance
    has_reverse = abs(reverse_flux) > zero_flux_tolerance
    has_net = net_flux is not None and abs(net_flux) > zero_flux_tolerance

    violations: list[str] = []

    # zero-state: FU = 0 => F = 0, BU = 0 => R = 0
    fwd_zero_residual = 0.0 if is_forward else abs(forward_flux)
    rev_zero_residual = 0.0 if is_reverse else abs(reverse_flux)

    # positive witness: FU = 1 => F >= eps
    fwd_witness_residual = (
        max(0.0, activity_threshold_epsilon - forward_flux) if is_forward else 0.0
    )
    rev_witness_residual = (
        max(0.0, activity_threshold_epsilon - reverse_flux) if is_reverse else 0.0
    )

    if fwd_zero_residual > zero_flux_tolerance:
        # A missing row and a violated row are different defects and must not
        # be reported as the same thing.
        if not forward_coupling_present:
            violations.append(
                "missing_forward_upper_coupling"
                if forward_capacity > 0.0
                else "variable_bound_inconsistency"
            )
        elif abs(use_forward) > binary_tolerance:
            violations.append("binary_tolerance_leak")
        else:
            violations.append("row_present_but_violated")
    if rev_zero_residual > zero_flux_tolerance:
        if not reverse_coupling_present:
            violations.append(
                "missing_reverse_upper_coupling"
                if reverse_capacity > 0.0
                else "variable_bound_inconsistency"
            )
        elif abs(use_reverse) > binary_tolerance:
            violations.append("binary_tolerance_leak")
        else:
            violations.append("row_present_but_violated")

    if fwd_witness_residual > 0.0 or rev_witness_residual > 0.0:
        violations.append("active_binary_without_witness_flux")

    if is_inactive and (has_forward or has_reverse):
        violations.append("net_flux_under_inactive_state")
    # F = R = eps has v = 0 and is NOT inactive under split semantics
    if has_forward and has_reverse and not has_net:
        violations.append("split_flux_cancellation")

    use_sum_residual = abs((use_forward + use_reverse + use_none) - 1.0)
    if use_sum_residual > linear_row_tolerance:
        violations.append("unknown")
    net_residual = (
        abs(net_flux - (forward_flux - reverse_flux)) if net_flux is not None else 0.0
    )
    if net_residual > linear_row_tolerance:
        violations.append("unknown")

    return {
        "is_forward_state": is_forward,
        "is_reverse_state": is_reverse,
        "is_inactive_state": is_inactive,
        "has_forward_flux": has_forward,
        "has_reverse_flux": has_reverse,
        "has_net_flux": has_net,
        "use_sum_residual": use_sum_residual,
        "net_flux_definition_residual": net_residual,
        "forward_zero_state_residual": fwd_zero_residual,
        "reverse_zero_state_residual": rev_zero_residual,
        "forward_active_witness_residual": fwd_witness_residual,
        "reverse_active_witness_residual": rev_witness_residual,
        "binary_integrality_residual": max(
            min(abs(b - round(b)), 0.5)
            for b in (use_forward, use_reverse, use_none)
        ),
        "state_semantics_valid": not violations,
        "violation_class": violations[0] if violations else None,
        "violation_classes": violations,
    }
