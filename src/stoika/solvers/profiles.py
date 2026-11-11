"""Named, versioned solver profiles — numerical policy as an explicit object.

A metabolic workflow does not ask one kind of question. Establishing that a
thermodynamically feasible flux distribution *exists* is a different inference
from proving a *minimum-cardinality* support, which is different again from
enumerating alternatives or from picking a reproducible representative on a
degenerate optimal face. Those inferences need different numerical policies and
— more importantly — they license different claims from the same solver status.

This module represents that policy as a named, versioned object carrying its
purpose, its requested backend settings, the parameters that must be read back
off the live solver before optimizing, the evidence fields the result must
contain, and an explicit statement of what the result may and may not support.

Scope, stated plainly
---------------------
This module does **not** decide scientific truth. It declares what a profile is
for and what evidence it expects; the *workflow* remains responsible for the
final interpretation. See ``EvidenceCheck`` — it reports whether the declared
evidence fields are present and whether a claim falls inside the profile's
declared boundary. It does not prove theorems about metabolism.

Nor is this a tuning contribution. Several profiles are mostly backend defaults
plus explicit read-back and evidence requirements. That is deliberate: the
contribution is the *execution contract*, not aggressive hyperparameter search.

Provenance
----------
Every non-default value below is traced to accepted practice already in this
repository — see each profile's ``provenance`` field. Three of the six profiles
generalise objects the project had already hand-rolled:

* ``milp_proof_v1``            <- a separate workflow
* ``canonical_representative_v1`` <- ``analysis/relaxation.py::_deterministic_relax_config`` + Stage 2.5
* the registry schema itself   <- a separate analysis script, which hand-built a profile
                                  record with attested/required parameters, a stable hash, a role and
                                  a promotion policy

Backend scope
-------------
``requested`` is split into engine-level fields (portable, they map onto
:class:`~stoika.solvers.config.SolverConfig`) and backend-namespaced
parameters (**not** portable). A profile declares ``backends``; asking for a
profile on a backend outside that set is an error, not silently ignored.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field, replace
from typing import Any, Literal, Mapping

__all__ = [
    "SolverProfile",
    "NumericalProfile",
    "EvidenceContract",
    "numerical_profile_of",
    "evidence_contract_of",
    "CompatibilityReport",
    "EvidenceCheck",
    "PROFILES",
    "get_profile",
    "list_profiles",
    "profile_digest",
    "check_compatibility",
    "apply_profile",
    "check_evidence",
    "with_overrides",
]

ProblemClass = Literal["lp", "qp", "milp", "miqp"]


# --------------------------------------------------------------------------- #
# the object
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class SolverProfile:
    """A named, versioned SolvePreset: purpose + numerical profile + evidence contract.

    This type deliberately BUNDLES two separable objects, because a bundled
    preset is what a workflow wants to name. The two halves are addressable
    individually via :func:`numerical_profile_of` and
    :func:`evidence_contract_of`:

        SolvePreset = {purpose, numerical_profile, evidence_contract}

    * ``NumericalProfile``  -> ``backends``, ``engine_requested``,
      ``backend_requested``, ``must_read_back``, ``provenance``
    * ``EvidenceContract``  -> ``purpose``, ``problem_classes``,
      ``required_capabilities``, ``required_evidence``, ``claims_supported``,
      ``claims_not_supported``

    Nothing about the settings determines what may be concluded, and nothing
    about the claim boundary determines how the solve is configured.

    Attributes
    ----------
    profile_id, profile_version
        Stable identity. ``profile_version`` changes whenever any field that
        affects the solve changes, so a recorded result can always be traced to
        the exact policy that produced it.
    backends
        The backends this profile is defined for. Backend-namespaced parameters
        are **not** portable; a profile must not imply they are.
    purpose
        The scientific inference this policy exists to serve, in one sentence.
    problem_classes
        Which problem classes the profile applies to.
    required_capabilities
        Solver capabilities the profile presumes. Checked before the solve.
    engine_requested
        Portable settings, as ``SolverConfig`` field names.
    backend_requested
        ``{backend: {Param: value}}``. Not portable.
    must_read_back
        Parameter names whose *effective* value must be read off the live solver
        and must agree with the request before ``optimize`` is called. A
        disagreement is fatal — the run is INVALID, not merely different.
    required_evidence
        Fields the result must carry for this profile's inference to be
        assessable at all.
    claims_supported / claims_not_supported
        The declared claim boundary. ``claims_not_supported`` is the essential
        half: it is what stops a feasible incumbent being reported as an optimum.
    production
        False marks a diagnostic policy that must not silently become project
        policy. Mirrors the promotion policy of a separate analysis.
    provenance
        Where each non-default value comes from. Required.
    overrides
        Advanced-user overrides applied on top of the registry entry, recorded
        so the effective profile is never anonymous. See :func:`with_overrides`.
    """

    profile_id: str
    profile_version: str
    backends: tuple[str, ...]
    purpose: str
    problem_classes: tuple[ProblemClass, ...]
    required_capabilities: tuple[str, ...]
    engine_requested: Mapping[str, Any]
    backend_requested: Mapping[str, Mapping[str, Any]]
    must_read_back: tuple[str, ...]
    required_evidence: tuple[str, ...]
    claims_supported: tuple[str, ...]
    claims_not_supported: tuple[str, ...]
    provenance: str
    production: bool = True
    overrides: Mapping[str, Any] = field(default_factory=dict)

    def canonical_dict(self) -> dict[str, Any]:
        """The content of this profile, in a form stable enough to hash."""
        return {
            "profile_id": self.profile_id,
            "profile_version": self.profile_version,
            "backends": sorted(self.backends),
            "problem_classes": sorted(self.problem_classes),
            "required_capabilities": sorted(self.required_capabilities),
            "engine_requested": {k: self.engine_requested[k]
                                 for k in sorted(self.engine_requested)},
            "backend_requested": {
                b: {k: self.backend_requested[b][k]
                    for k in sorted(self.backend_requested[b])}
                for b in sorted(self.backend_requested)
            },
            "must_read_back": sorted(self.must_read_back),
            "required_evidence": sorted(self.required_evidence),
            "production": self.production,
            "overrides": {k: self.overrides[k] for k in sorted(self.overrides)},
        }


# --------------------------------------------------------------------------- #
# the two objects a preset bundles
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class NumericalProfile:
    """WHAT SOLVER SETTINGS are requested, applied and read back.

    Answers only: how is this problem to be executed? It says nothing about
    what may be concluded from the result.
    """

    profile_id: str
    profile_version: str
    backends: tuple[str, ...]
    engine_requested: Mapping[str, Any]
    backend_requested: Mapping[str, Mapping[str, Any]]
    must_read_back: tuple[str, ...]
    provenance: str


@dataclass(frozen=True)
class EvidenceContract:
    """WHAT INFORMATION must be returned before an inference is licensed.

    Answers only: given a result, what may be concluded? It says nothing about
    which solver settings produced it.

    Keeping this separate from :class:`NumericalProfile` is not cosmetic. On the
    MIN-M2 instance a run under incumbent-oriented settings returned solver
    status ``optimal`` with a matching bound at an objective that a larger
    audited feasible assignment contradicts. The settings were not what
    prevented an unsupported optimality claim; the contract was.
    """

    purpose: str
    problem_classes: tuple[ProblemClass, ...]
    required_capabilities: tuple[str, ...]
    required_evidence: tuple[str, ...]
    claims_supported: tuple[str, ...]
    claims_not_supported: tuple[str, ...]

    def permits_optimality_claim(self) -> bool:
        """Does this contract license an exact-optimum statement at all?"""
        return any("optimal" in c.lower() or "minimum cardinality" in c.lower()
                   for c in self.claims_supported)


def numerical_profile_of(profile: SolverProfile) -> NumericalProfile:
    """The execution half of a preset."""
    return NumericalProfile(
        profile_id=profile.profile_id,
        profile_version=profile.profile_version,
        backends=profile.backends,
        engine_requested=profile.engine_requested,
        backend_requested=profile.backend_requested,
        must_read_back=profile.must_read_back,
        provenance=profile.provenance,
    )


def evidence_contract_of(profile: SolverProfile) -> EvidenceContract:
    """The inference half of a preset."""
    return EvidenceContract(
        purpose=profile.purpose,
        problem_classes=profile.problem_classes,
        required_capabilities=profile.required_capabilities,
        required_evidence=profile.required_evidence,
        claims_supported=profile.claims_supported,
        claims_not_supported=profile.claims_not_supported,
    )


def profile_digest(profile: SolverProfile) -> str:
    """A stable 16-hex digest of a profile's solve-affecting content.

    Purpose and claim text are excluded — they are documentation, and editing a
    sentence must not invalidate a recorded result. Overrides ARE included, so
    an overridden profile never collides with the registry entry it came from.
    """
    payload = json.dumps(profile.canonical_dict(), sort_keys=True, default=str)
    return hashlib.sha256(payload.encode()).hexdigest()[:16]


# --------------------------------------------------------------------------- #
# reports
# --------------------------------------------------------------------------- #

@dataclass(frozen=True)
class CompatibilityReport:
    """Whether a profile may be used for a given problem, and why not."""

    compatible: bool
    profile_id: str
    backend: str
    problem_class: str
    reasons: tuple[str, ...] = ()

    def raise_if_incompatible(self) -> None:
        if not self.compatible:
            raise ProfileIncompatibleError(
                f"profile {self.profile_id!r} is not compatible with "
                f"backend={self.backend!r} problem_class={self.problem_class!r}: "
                + "; ".join(self.reasons)
            )


@dataclass(frozen=True)
class EvidenceCheck:
    """Whether a result carries the evidence this profile's inference needs.

    This reports *declared-field presence and claim boundary*, never scientific
    truth. A ``sufficient=True`` here means the result is assessable under the
    profile's contract — the workflow still owns the interpretation.
    """

    sufficient: bool
    profile_id: str
    missing_evidence: tuple[str, ...] = ()
    unsupported_claims: tuple[str, ...] = ()
    notes: tuple[str, ...] = ()


class ProfileError(RuntimeError):
    """Base for profile-registry errors."""


class ProfileIncompatibleError(ProfileError):
    """A profile was requested for a problem or backend it is not defined for."""


class UnknownProfileError(ProfileError):
    """No such profile id or version in the registry."""


# --------------------------------------------------------------------------- #
# the registry
# --------------------------------------------------------------------------- #

_TIGHT = {
    "lp_feasibility_tolerance": 1e-9,
    "lp_optimality_tolerance": 1e-9,
}
"""The project's established tight-tolerance pair.

Provenance: ``analysis/parsimony/reaction_activity/persistent_scan.py:3108-3116``
sets ``lp_feasibility_tolerance = lp_optimality_tolerance =
milp_integer_feasibility_tolerance = 1e-9`` with the comment "MUST MATCH
EPSILON" — the activity-witness epsilon. Reused rather than re-derived.
"""


PROFILES: dict[str, SolverProfile] = {}


def _register(p: SolverProfile) -> SolverProfile:
    PROFILES[p.profile_id] = p
    return p


_register(SolverProfile(
    profile_id="continuous_optimum_v1",
    profile_version="1.0.0",
    backends=("gurobi", "cplex"),
    purpose=(
        "Continuous optimisation — FBA, FVA, convex centering — where the "
        "scientific question is a continuous optimum and its dual information."
    ),
    problem_classes=("lp", "qp"),
    required_capabilities=("lp",),
    engine_requested=dict(_TIGHT),
    backend_requested={
        "gurobi": {"FeasibilityTol": 1e-9, "OptimalityTol": 1e-9},
        "cplex": {},
    },
    must_read_back=("FeasibilityTol", "OptimalityTol"),
    required_evidence=("status", "objective"),
    claims_supported=(
        "the continuous optimum of the stated program, to the declared tolerance",
        "dual/reduced-cost information where the backend supplies it",
    ),
    claims_not_supported=(
        "any statement about integer variables or discrete structure",
        "completeness of an alternative-solution family",
    ),
    provenance=(
        "Tolerances from persistent_scan.py:3108-3116 ('MUST MATCH EPSILON'). "
        "No MIP parameters are set — deliberately, since this profile is for "
        "problems that have none. lp_method left at the SolverConfig default "
        "('auto'): no evidence in this repository justifies pinning it."
    ),
))


_register(SolverProfile(
    profile_id="milp_feasible_witness_v1",
    profile_version="1.0.0",
    backends=("gurobi",),
    purpose=(
        "Find one valid TFA/MILP solution when EXISTENCE is the scientific "
        "question — e.g. is this model thermodynamically feasible at all."
    ),
    problem_classes=("milp",),
    required_capabilities=("milp",),
    engine_requested=dict(_TIGHT, milp_integer_feasibility_tolerance=1e-9),
    backend_requested={
        "gurobi": {"FeasibilityTol": 1e-9, "IntFeasTol": 1e-9,
                   "OptimalityTol": 1e-9},
    },
    must_read_back=("IntFeasTol", "FeasibilityTol"),
    required_evidence=("status", "objective", "primal_solution"),
    claims_supported=(
        "EXISTENCE of a solution satisfying the stated constraints",
        "the reported point, once it passes an independent residual audit",
    ),
    claims_not_supported=(
        "optimality — a feasible incumbent alone never establishes an optimum",
        "minimum cardinality of any support",
        "completeness of any family",
    ),
    provenance=(
        "must_read_back is exactly the REQUIRED tuple used by the accepted "
        "audits of a separate analysis. "
        "Tolerances as _TIGHT. "
        "Presolve deliberately NOT set: this profile makes no optimality claim, "
        "so the certification defect of another workflow does not apply to it."
    ),
))


_register(SolverProfile(
    profile_id="milp_proof_v1",
    profile_version="1.0.0",
    backends=("gurobi",),
    purpose=(
        "Prove a discrete optimum or a minimum-cardinality result, where the "
        "claim is publication-grade and must survive an adversarial check."
    ),
    problem_classes=("milp",),
    required_capabilities=("milp",),
    engine_requested=dict(_TIGHT, milp_integer_feasibility_tolerance=1e-9),
    backend_requested={
        "gurobi": {"FeasibilityTol": 1e-9, "IntFeasTol": 1e-9,
                   "OptimalityTol": 1e-9, "Presolve": 0},
    },
    must_read_back=("IntFeasTol", "FeasibilityTol", "Presolve"),
    required_evidence=("status", "objective", "best_bound", "primal_solution"),
    claims_supported=(
        "OPTIMALITY, given status=optimal AND a bound satisfying the frozen "
        "gap criterion AND a passing residual audit",
        "minimum cardinality, under the same three conditions",
    ),
    claims_not_supported=(
        "optimality from a time-limited incumbent — that establishes existence only",
        "any claim at all if the read-back attestation failed",
    ),
    provenance=(
        "Presolve=0 is NOT a tuning choice. It is transcribed from "
        "a separate workflow, "
        "which records the measurement on iML1515 M9 at eta=0.90: max sum NU "
        "returns obj 311 / bound 311 / status 'optimal' at Presolve=2, and "
        "313/313/'optimal' at Presolve=0; pinning a variable cannot raise a "
        "maximum, so 311 is provably not optimal while reporting optimal with a "
        "matching bound. Presolve aggregation can discard the activity-witness "
        "row F - eps*FU >= 0. must_read_back matches the REQUIRED tuple of "
        "a separate analysis script, which added Presolve for exactly "
        "this reason."
    ),
))


_register(SolverProfile(
    profile_id="milp_enumeration_v1",
    profile_version="1.0.0",
    backends=("gurobi",),
    purpose=(
        "Repeated alternative-solution or support enumeration, where each "
        "member must be individually valid and the coverage semantics of the "
        "family must be explicit."
    ),
    problem_classes=("milp",),
    required_capabilities=("milp",),
    engine_requested=dict(_TIGHT, milp_integer_feasibility_tolerance=1e-9,
                          milp_gap_relative=1e-6),
    backend_requested={
        "gurobi": {"FeasibilityTol": 1e-9, "IntFeasTol": 1e-9,
                   "OptimalityTol": 1e-9},
    },
    must_read_back=("IntFeasTol", "FeasibilityTol"),
    required_evidence=("status", "objective", "primal_solution",
                       "termination_reason"),
    claims_supported=(
        "at least N members exist, for N individually audited members",
        "COMPLETENESS only when the next-member problem is proven infeasible",
    ),
    claims_not_supported=(
        "completeness from a capped or time-limited enumeration — that is a "
        "LOWER BOUND on the family, and must be reported as one",
        "that an absent member is impossible, absent an infeasibility proof",
    ),
    provenance=(
        "milp_gap_relative=1e-6 and the tolerance triple from "
        "persistent_scan.py:3108-3116. Presolve deliberately unset rather than "
        "2: the screening path uses Presolve=2 for speed, but a member promoted "
        "to a publication claim must be re-established under milp_proof_v1. "
        "termination_reason is required precisely so a cap cannot be silently "
        "reported as exhaustion."
    ),
))


_register(SolverProfile(
    profile_id="canonical_representative_v1",
    profile_version="1.0.0",
    backends=("gurobi", "cplex"),
    purpose=(
        "Select a reproducible representative on a degenerate primary optimal "
        "face, so that a downstream artefact does not inherit an arbitrary "
        "vertex choice."
    ),
    problem_classes=("milp", "miqp", "qp"),
    required_capabilities=("milp", "quadratic_objective"),
    engine_requested=dict(_TIGHT),
    backend_requested={
        "gurobi": {"Threads": 4, "Seed": 42},
        "cplex": {},
    },
    must_read_back=("Threads", "Seed"),
    required_evidence=("status", "objective", "primal_solution",
                       "secondary_objective"),
    claims_supported=(
        "a reproducible representative of the primary optimal face, given the "
        "strictly convex secondary objective was applied and attested",
    ),
    claims_not_supported=(
        "DETERMINISM. Pinning Threads/Seed makes a given machine reproduce its "
        "own runs; it does not guarantee agreement across machines. The "
        "principled collapse is the strictly convex secondary stage, not the "
        "parameter pin.",
        "uniqueness of the optimal face itself",
    ),
    provenance=(
        "Threads=4, Seed=42 transcribed from analysis/relaxation.py::"
        "_deterministic_relax_config, whose docstring records the 12-core vs "
        "72-core Stage-2 slack divergence that motivated it and states that "
        "Threads=4 was chosen because every contemporary box has >=4 cores and "
        "the relaxation MILPs are small. The secondary-objective requirement is "
        "the Stage 2.5 L2 canonicalisation (relaxation.py:97,1227), which that "
        "same docstring calls 'the principled fix'. backends is (gurobi, cplex) "
        "because relaxation.py:137 states the L2 path exists for those two only "
        "and warns that determinism is NOT guaranteed on any other backend."
    ),
))


_register(SolverProfile(
    profile_id="numerical_diagnostic_v1",
    profile_version="1.0.0",
    backends=("gurobi",),
    purpose=(
        "Diagnose a suspicious or numerically fragile solve. NOT a production "
        "policy — it exists to investigate a result, not to produce one."
    ),
    problem_classes=("lp", "milp", "qp", "miqp"),
    required_capabilities=(),
    engine_requested=dict(_TIGHT, milp_integer_feasibility_tolerance=1e-9,
                          numeric_emphasis_level=3),
    backend_requested={
        "gurobi": {"FeasibilityTol": 1e-9, "IntFeasTol": 1e-9,
                   "OptimalityTol": 1e-9, "Presolve": 0, "NumericFocus": 3,
                   "ScaleFlag": 0},
    },
    must_read_back=("Presolve", "NumericFocus", "ScaleFlag",
                    "IntFeasTol", "FeasibilityTol"),
    required_evidence=("status", "objective", "best_bound", "primal_solution"),
    claims_supported=(
        "diagnostic evidence ABOUT another solve",
    ),
    claims_not_supported=(
        "any production scientific result",
        "project-wide numerical policy — a diagnostic profile must never be "
        "promoted to canonical without an explicit, recorded decision",
    ),
    production=False,
    provenance=(
        "Presolve=0 as in milp_proof_v1. NumericFocus=3 and ScaleFlag=0 are "
        "diagnostic levers, and are marked production=False precisely because "
        "the project has measured NumericFocus=3 to look like a fix on one "
        "reaction while being worse in aggregate. The promotion boundary "
        "mirrors the promotion_policy block hand-written in "
        "a separate analysis script."
    ),
))


# --------------------------------------------------------------------------- #
# api
# --------------------------------------------------------------------------- #

def list_profiles(*, production_only: bool = False) -> list[SolverProfile]:
    """Every registered profile, id-sorted."""
    out = [PROFILES[k] for k in sorted(PROFILES)]
    return [p for p in out if p.production] if production_only else out


def get_profile(profile_id: str, *, version: str | None = None) -> SolverProfile:
    """Fetch a profile by id, optionally pinning its version."""
    try:
        p = PROFILES[profile_id]
    except KeyError:
        raise UnknownProfileError(
            f"unknown profile {profile_id!r}; known: {sorted(PROFILES)}"
        ) from None
    if version is not None and p.profile_version != version:
        raise UnknownProfileError(
            f"profile {profile_id!r} is at version {p.profile_version!r}, "
            f"not {version!r}"
        )
    return p


def with_overrides(profile: SolverProfile, overrides: Mapping[str, Any],
                   *, reason: str) -> SolverProfile:
    """An advanced-user override, recorded rather than hidden.

    Profiles are safe templates, not a restriction on expert users. An override
    produces a NEW profile whose id is suffixed ``+override`` and whose digest
    differs, so a result manifest can never claim the registry entry when it
    actually ran something else.

    ``overrides`` keys are backend parameter names.
    """
    if not reason:
        raise ProfileError("an override must carry a reason; it goes on the record")
    merged = dict(profile.overrides)
    merged.update(dict(overrides))
    merged["__reason__"] = reason
    backend_requested = {
        b: {**params, **{k: v for k, v in overrides.items()}}
        for b, params in profile.backend_requested.items()
    }
    return replace(
        profile,
        profile_id=f"{profile.profile_id}+override",
        backend_requested=backend_requested,
        overrides=merged,
    )


def check_compatibility(profile: SolverProfile, *, backend: str,
                        problem_class: str,
                        available_capabilities: tuple[str, ...] = ()
                        ) -> CompatibilityReport:
    """Can this profile be used here? Answered before the solve, not after."""
    reasons: list[str] = []
    backend = backend.lower()
    if backend not in profile.backends:
        reasons.append(
            f"profile is defined for backends {sorted(profile.backends)}; "
            f"its backend-specific parameters are not portable to {backend!r}"
        )
    if problem_class not in profile.problem_classes:
        reasons.append(
            f"profile applies to problem classes {sorted(profile.problem_classes)}, "
            f"not {problem_class!r}"
        )
    if available_capabilities:
        missing = [c for c in profile.required_capabilities
                   if c not in available_capabilities]
        if missing:
            reasons.append(f"backend lacks required capabilities: {sorted(missing)}")
    return CompatibilityReport(
        compatible=not reasons,
        profile_id=profile.profile_id,
        backend=backend,
        problem_class=problem_class,
        reasons=tuple(reasons),
    )


def apply_profile(profile: SolverProfile, solver_config: Any, *,
                  backend: str) -> Any:
    """Return a copy of ``solver_config`` carrying this profile's request.

    Engine-level fields are set on the config; backend parameters go into
    ``solver_specific_params[backend]``. The original config is not mutated.

    This applies the REQUEST. It does not attest it — call
    :func:`stoika.solvers.attestation.attest_solver_profile` between
    building the problem and optimizing, with ``required=profile.must_read_back``.
    """
    backend = backend.lower()
    if backend not in profile.backends:
        raise ProfileIncompatibleError(
            f"profile {profile.profile_id!r} is not defined for backend {backend!r}"
        )
    cfg = solver_config.model_copy(deep=True)
    for name, value in profile.engine_requested.items():
        if not hasattr(cfg, name):
            raise ProfileError(
                f"profile {profile.profile_id!r} requests engine field {name!r}, "
                f"which SolverConfig does not have"
            )
        setattr(cfg, name, value)
    params = dict(cfg.solver_specific_params or {})
    merged = dict(params.get(backend, {}))
    merged.update(profile.backend_requested.get(backend, {}))
    params[backend] = merged
    cfg.solver_specific_params = params
    return cfg


def check_evidence(profile: SolverProfile, result: Mapping[str, Any], *,
                   claim: str | None = None) -> EvidenceCheck:
    """Does ``result`` carry the evidence fields this profile declares?

    Reports declared-field presence and claim boundary only. It does not decide
    whether the science is right — that stays with the workflow (§3.6 of the
    amendment). ``claim`` is matched against the profile's declared boundary by
    substring, which is a coarse guard and is meant to be one.
    """
    missing = tuple(f for f in profile.required_evidence
                    if result.get(f) in (None, ""))
    notes: list[str] = []
    unsupported: list[str] = []

    if claim is not None:
        low = claim.lower()
        for forbidden in profile.claims_not_supported:
            head = forbidden.split(" — ")[0].split(".")[0].strip().lower()
            if head and head[:24] in low:
                unsupported.append(forbidden)

    status = str(result.get("status", "")).lower()
    if "best_bound" in profile.required_evidence and result.get("best_bound") is None:
        notes.append(
            "this profile's inference needs a bound; a primal-only result "
            "establishes existence, not optimality"
        )
    if status and status != "optimal" and "optimal" in " ".join(
            profile.claims_supported).lower():
        notes.append(
            f"status is {status!r}, so this profile's optimality claim is not "
            f"available from this result"
        )

    return EvidenceCheck(
        sufficient=not missing and not unsupported,
        profile_id=profile.profile_id,
        missing_evidence=missing,
        unsupported_claims=tuple(unsupported),
        notes=tuple(notes),
    )
