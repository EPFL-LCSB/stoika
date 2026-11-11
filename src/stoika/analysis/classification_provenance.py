# src/stoika/analysis/classification_provenance.py
"""
How a reaction-activity label was decided, recorded per reaction.

A reaction-activity classification reaches its consumer as a bare string —
``always_present``, ``optional``, ``always_absent``, ``undefined``. That string
carries no trace of how it was obtained, so a label proven by a per-reaction
MILP probe is indistinguishable from one inherited through an enzyme subset, one
read off an FVA envelope, or one produced by a timeout defaulting to
``optional``.

The consequences were not hypothetical. In one genome-scale scan the timeout
default turned 751 unresolved probes into ``optional`` and inflated that class
from 110 to 1135; the only trace was a ``[TIMEOUT-DEFAULTED]`` marker in a log
that the next run overwrote. Separately, on iML1515 only 879 of 1486 scan
labels came from a probe at all — 335 were FVA-envelope pre-classifications and
272 were propagated through enzyme subsets — so roughly 41 % were never probed
and nothing on disk said which.

CERTIFICATION IS PROOF-SPECIFIC, NOT WITNESS-SPECIFIC
-----------------------------------------------------
An earlier design said "no witness residual ⇒ uncertified". That is wrong,
because not every label is decided by an activity-witness MILP. An FVA envelope
strictly excluding zero is a *stronger* statement than a per-reaction probe, and it
involves no witness at all; demoting it would misreport a proof as a gap.

So each record carries a ``certificate_kind`` (what KIND of proof decided it)
and a ``certificate_state`` (whether that proof is currently valid):

* ``fva_envelope`` and ``topology`` may be ``certified`` as soon as the
  envelope/structural artefact is serialized;
* ``enzyme_subset_propagation`` may be ``certified`` only when its SOURCE label
  is certified and the coupling relation is serialized — a propagated label is
  exactly as good as what it was propagated from;
* ``milp_witness`` and ``infeasibility_proof`` are ``pending_p1_3`` when recorded
  and are upgraded to ``certified`` by the witness-safe solve and residual
  audit that follows (the state keeps its recorded name). That is an
  intentional handoff, not a defect;
* ``screening_default`` is ``screening_only`` and never publication-eligible;
* ``worker_failure`` is ``invalid``.

``witness_residual_applicable`` makes the distinction explicit, so a ``None``
residual on an FVA label reads as "not applicable" rather than "not measured".

A MISSING RECORD IS THE WORST OUTCOME
-------------------------------------
If a worker chunk dies, the parent synthesizes one ``worker_failure`` record for
every reaction assigned to that chunk. A reaction that vanished because its
worker crashed must never be indistinguishable from a reaction that needed no
classification.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Any

__all__ = [
    "CERTIFICATE_KINDS",
    "refuse_screening_only_artifact",
    "CERTIFICATE_STATES",
    "DECISION_ROUTES",
    "CLASSIFICATION_PROVENANCE_SCHEMA_VERSION",
    "PROVENANCE_SCHEMA_VERSION",
    "AttemptRecord",
    "ClassificationFailure",
    "ClassificationIncomplete",
    "LabelProvenance",
    "assert_publication_eligible",
    "derive_certificate_state",
    "summarize_provenance",
    "synthesize_worker_failure_records",
]

#: Bump when the record shape or the certification rules change, so a
#: checkpoint written under an older contract cannot be reused silently.
PROVENANCE_SCHEMA_VERSION = 1

#: Canonical name used in checkpoint keys and manifests. Same value; the
#: longer name is what appears in serialized metadata so a reader does not
#: have to guess which schema "version 1" refers to.
CLASSIFICATION_PROVENANCE_SCHEMA_VERSION = PROVENANCE_SCHEMA_VERSION

#: Every route by which a final label can be reached. Enumerated rather than
#: free text so a route that stops emitting provenance shows up as a gap.
DECISION_ROUTES = (
    "fva_envelope",
    "topology_blocked",
    "enzyme_subset_propagation",
    "master_incumbent",
    "phase1_probe",
    "refine_pool",
    "refine_batch_witness",
    "refine_aggregate_certificate",
    "refine_per_reaction_probe",
    "strict",
    "exhaustive_enumeration",
    "screening_default",
    "worker_failure",
)

CERTIFICATE_KINDS = (
    "fva_envelope",
    "topology",
    "enzyme_subset_propagation",
    "milp_witness",
    "infeasibility_proof",
    "screening_default",
    "worker_failure",
)

CERTIFICATE_STATES = (
    "certified",
    "pending_p1_3",
    "screening_only",
    "unresolved",
    "invalid",
)

#: Kinds whose proof is complete once serialized — no activity witness involved.
_SELF_CERTIFYING = {"fva_envelope", "topology"}

#: Kinds that depend on an activity-witness MILP, hence on the witness audit.
_WITNESS_DEPENDENT = {"milp_witness", "infeasibility_proof"}


class ClassificationFailure(RuntimeError):
    """A classification operation failed and must not be masked by a sibling.

    Carries the coordinates needed to find the failure again: the scan
    coordinates (``motif``, ``dime``, ``min_slack``), the reactions involved, the phase, solver statuses and artefact
    paths. A bare ``RuntimeError`` from a worker tells the operator nothing
    about WHICH leaf of a sweep died.
    """

    def __init__(
        self,
        message: str,
        *,
        motif: str | None = None,
        dime: str | None = None,
        min_slack: int | None = None,
        reaction_ids: list[str] | None = None,
        phase: str | None = None,
        solver_statuses: dict[str, str] | None = None,
        artifact_paths: list[str] | None = None,
    ) -> None:
        self.motif = motif
        self.dime = dime
        self.min_slack = min_slack
        self.reaction_ids = list(reaction_ids or [])
        self.phase = phase
        self.solver_statuses = dict(solver_statuses or {})
        self.artifact_paths = list(artifact_paths or [])
        detail = (
            f"motif={motif!r} dime={dime!r} min_slack={min_slack!r} phase={phase!r} "
            f"n_reactions={len(self.reaction_ids)} "
            f"reactions={self.reaction_ids[:8]}"
            f"{'…' if len(self.reaction_ids) > 8 else ''} "
            f"solver_statuses={self.solver_statuses} "
            f"artifacts={self.artifact_paths}"
        )
        super().__init__(f"{message} [{detail}]")


class ClassificationIncomplete(ClassificationFailure):
    """Labels remain unresolved, timeout-defaulted, or uncertified.

    Distinct from :class:`ClassificationFailure` because nothing *crashed* — the
    run completed and the result is simply not publication-grade. Both are fatal
    for a paper-grade operation; only this one is recoverable by re-running with
    a longer budget.
    """


@dataclass
class AttemptRecord:
    """One attempt at deciding one reaction.

    The history matters: a reaction may time out in Phase 1, enter REFINE, and
    be decided in STRICT. The final label is then perfectly good, but the fact
    that a timeout occurred on the way is a real property of the run and must
    not be erased by the successful attempt that followed.
    """

    phase: str
    strategy: str | None = None
    requested_state: str | None = None
    solver_status: str | None = None
    has_incumbent: bool | None = None
    objective: float | None = None
    best_bound: float | None = None
    runtime_sec: float | None = None
    timeout: bool = False
    proof_artifact: str | None = None
    exception_type: str | None = None
    exception_message: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class LabelProvenance:
    """The full record for one reaction's final label."""

    reaction_id: str
    final_label: str
    decided_by: str
    deciding_phase: str
    probed: bool = False
    certificate_kind: str = "screening_default"
    certificate_state: str = "unresolved"
    proof_artifact_or_reason: str | None = None
    solver_status: str | None = None
    timeout_involved_any: bool = False
    default_applied: bool = False
    propagated_from: str | None = None
    witness_residual_applicable: bool = False
    witness_residual: float | None = None
    attempts: list[AttemptRecord] = field(default_factory=list)
    schema_version: int = PROVENANCE_SCHEMA_VERSION

    def __post_init__(self) -> None:
        if self.decided_by not in DECISION_ROUTES:
            raise ValueError(
                f"{self.reaction_id}: decided_by={self.decided_by!r} is not one of "
                f"the enumerated decision routes {DECISION_ROUTES}. A new route "
                f"must be added deliberately, so that a route which stops "
                f"emitting provenance shows up as a gap rather than as free text."
            )
        if self.certificate_kind not in CERTIFICATE_KINDS:
            raise ValueError(
                f"{self.reaction_id}: certificate_kind={self.certificate_kind!r} "
                f"not in {CERTIFICATE_KINDS}"
            )
        if self.certificate_state not in CERTIFICATE_STATES:
            raise ValueError(
                f"{self.reaction_id}: certificate_state={self.certificate_state!r} "
                f"not in {CERTIFICATE_STATES}"
            )

    # ── derived from the attempt history, never set by hand ──────────────────
    def refresh_from_attempts(self) -> "LabelProvenance":
        """Recompute the history-derived fields.

        ``timeout_involved_any`` is a property of the WHOLE history, not of the
        attempt that happened to succeed. A reaction decided cleanly in STRICT
        after timing out in Phase 1 still had a timeout.
        """
        if self.attempts:
            self.timeout_involved_any = any(a.timeout for a in self.attempts)
            final = self.attempts[-1]
            if self.solver_status is None:
                self.solver_status = final.solver_status
        return self

    @property
    def final_deciding_attempt(self) -> AttemptRecord | None:
        return self.attempts[-1] if self.attempts else None

    @property
    def publication_eligible(self) -> bool:
        """Only a certified label with no default and no unresolved state."""
        return (
            self.certificate_state == "certified"
            and not self.default_applied
            and self.final_label in ("always_present", "always_absent", "optional")
        )

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["attempts"] = [a.to_dict() for a in self.attempts]
        d["final_deciding_attempt"] = (
            self.final_deciding_attempt.phase if self.final_deciding_attempt else None
        )
        d["publication_eligible"] = self.publication_eligible
        return d

    def to_json(self) -> str:
        return json.dumps(self.to_dict(), sort_keys=False)


def derive_certificate_state(
    certificate_kind: str,
    *,
    default_applied: bool = False,
    final_label: str = "",
    proof_artifact_present: bool = False,
    source_state: str | None = None,
) -> str:
    """Map a proof kind to its certification state.

    The rules are deliberately asymmetric, because the proofs are:

    * FVA-envelope and topology proofs are complete once serialized. Making them
      wait for the witness audit would misreport a finished proof as a gap.
    * A propagated label is exactly as good as its source. If the source is
      ``pending_p1_3`` so is the propagation; if the source is unknown, the
      propagation is unresolved rather than optimistically certified.
    * MILP labels are ``pending_p1_3`` regardless of how convincing the solve
      looked, because the witness they rest on is precisely what the witness audit checks.
    """
    if certificate_kind == "worker_failure":
        return "invalid"
    if default_applied or certificate_kind == "screening_default":
        return "screening_only"
    if final_label == "undefined":
        return "unresolved"

    if certificate_kind in _SELF_CERTIFYING:
        return "certified" if proof_artifact_present else "unresolved"
    if certificate_kind == "enzyme_subset_propagation":
        if not proof_artifact_present or source_state is None:
            return "unresolved"
        # Never stronger than the source.
        return source_state if source_state in ("certified", "pending_p1_3") else "unresolved"
    if certificate_kind in _WITNESS_DEPENDENT:
        return "pending_p1_3"
    return "unresolved"


def synthesize_worker_failure_records(
    reaction_ids: list[str],
    *,
    exception: BaseException | None = None,
    chunk_index: int | None = None,
    phase: str = "worker",
    artifact: str | None = None,
) -> list[LabelProvenance]:
    """One record per reaction assigned to a chunk that died.

    Without this, a crashed chunk's reactions simply never appear in the
    results, and a missing reaction is indistinguishable from one that needed no
    classification. Silence is the one outcome a provenance layer must never
    produce.
    """
    etype = type(exception).__name__ if exception is not None else "WorkerFailure"
    emsg = str(exception) if exception is not None else "worker produced no result"
    reason = (
        f"worker chunk {chunk_index} failed: {etype}: {emsg}"
        + (f" (artifact: {artifact})" if artifact else "")
    )
    out = []
    for rid in reaction_ids:
        out.append(
            LabelProvenance(
                reaction_id=rid,
                final_label="undefined",
                decided_by="worker_failure",
                deciding_phase=phase,
                probed=False,
                certificate_kind="worker_failure",
                certificate_state="invalid",
                proof_artifact_or_reason=reason,
                solver_status="worker_exception",
                witness_residual_applicable=False,
                attempts=[
                    AttemptRecord(
                        phase=phase,
                        solver_status="worker_exception",
                        exception_type=etype,
                        exception_message=emsg,
                        proof_artifact=artifact,
                    )
                ],
            )
        )
    return out


def assert_publication_eligible(
    records: dict[str, LabelProvenance] | list[LabelProvenance],
    *,
    scan_label: str = "MIN",
    motif: str | None = None,
    dime: str | None = None,
    min_slack: int | None = None,
    allow_pending_p1_3: bool = True,
) -> None:
    """Refuse a paper-grade result that rests on unproven labels.

    ``allow_pending_p1_3`` defaults True because MILP witness labels
    deliberately await the witness audit; the overall publication gate stays
    closed elsewhere until that audit lands. Set it False once it is in place.
    """
    recs = list(records.values()) if isinstance(records, dict) else list(records)
    buckets: dict[str, list[str]] = {
        "undefined": [],
        "timeout_defaulted": [],
        "worker_failed": [],
        "screening_only": [],
        "unresolved": [],
        "pending_p1_3": [],
    }
    for r in recs:
        if r.final_label == "undefined":
            buckets["undefined"].append(r.reaction_id)
        if r.default_applied:
            buckets["timeout_defaulted"].append(r.reaction_id)
        if r.certificate_state == "invalid":
            buckets["worker_failed"].append(r.reaction_id)
        elif r.certificate_state == "screening_only":
            buckets["screening_only"].append(r.reaction_id)
        elif r.certificate_state == "unresolved":
            buckets["unresolved"].append(r.reaction_id)
        elif r.certificate_state == "pending_p1_3":
            buckets["pending_p1_3"].append(r.reaction_id)

    fatal = {k: v for k, v in buckets.items() if v and k != "pending_p1_3"}
    if allow_pending_p1_3 is False and buckets["pending_p1_3"]:
        fatal["pending_p1_3"] = buckets["pending_p1_3"]

    if fatal:
        counts = ", ".join(f"{k}={len(v)}" for k, v in fatal.items())
        sample = {k: v[:5] for k, v in fatal.items()}
        raise ClassificationIncomplete(
            f"[{scan_label}] classification is not publication-grade: {counts}. "
            f"These labels have not been shown to hold; reporting a "
            f"core/optional split that includes them would overstate what was "
            f"proven. Sample: {sample}",
            motif=motif,
            dime=dime,
            min_slack=min_slack,
            reaction_ids=sorted({r for v in fatal.values() for r in v}),
            phase="classification_gate",
        )


def summarize_provenance(
    records: dict[str, LabelProvenance] | list[LabelProvenance],
) -> dict[str, Any]:
    """Counts by label, route, kind and state — the reporting payload."""
    recs = list(records.values()) if isinstance(records, dict) else list(records)
    def _tally(key):
        out: dict[str, int] = {}
        for r in recs:
            out[key(r)] = out.get(key(r), 0) + 1
        return dict(sorted(out.items()))

    return {
        "schema_version": PROVENANCE_SCHEMA_VERSION,
        "n_records": len(recs),
        "by_final_label": _tally(lambda r: r.final_label),
        "by_decided_by": _tally(lambda r: r.decided_by),
        "by_certificate_kind": _tally(lambda r: r.certificate_kind),
        "by_certificate_state": _tally(lambda r: r.certificate_state),
        "n_probed": sum(1 for r in recs if r.probed),
        "n_timeout_involved": sum(1 for r in recs if r.timeout_involved_any),
        "n_default_applied": sum(1 for r in recs if r.default_applied),
        "n_publication_eligible": sum(1 for r in recs if r.publication_eligible),
        # Reported even when zero, deliberately: a reader must see that the
        # pipeline looked for these and found none, not merely that they are
        # absent from the output.
        "n_undefined": sum(1 for r in recs if r.final_label == "undefined"),
        "n_worker_failed": sum(1 for r in recs if r.certificate_state == "invalid"),
        "n_screening_only": sum(
            1 for r in recs if r.certificate_state == "screening_only"
        ),
        "n_pending_p1_3": sum(
            1 for r in recs if r.certificate_state == "pending_p1_3"
        ),
    }


def refuse_screening_only_artifact(
    artifact: dict,
    *,
    consumer: str,
    allow_diagnostic_override: bool = False,
) -> None:
    """Refuse to consume a screening-only classification artefact.

    Later steps, the figure builders and the publication manifests must not build on
    a sweep that lost a leaf, defaulted a timeout, or ran the lenient screening
    path. The failure mode this prevents is not a crash: it is a run that looks
    complete, produces an equation, and rests on survivors.

    ``allow_diagnostic_override`` exists because a diagnostic run legitimately
    wants to look at a screening artefact. It must be selected explicitly by the
    caller; there is no config default that turns it on.
    """
    status = str(artifact.get("certification_status", "") or "")
    eligible = artifact.get("publication_eligible", None)
    leaves = [f for f in (artifact.get("failed_leaves") or []) if f.get("fatal")]

    bad = status == "screening_only" or eligible is False or bool(leaves)
    if not bad:
        return
    if allow_diagnostic_override:
        return

    raise ClassificationIncomplete(
        f"{consumer} refused a classification artefact that is not "
        f"publication-grade: certification_status={status!r}, "
        f"publication_eligible={eligible!r}, fatal_leaves={len(leaves)}. "
        f"Building on it would produce an equation that rests on the leaves "
        f"that happened to survive. Pass allow_diagnostic_override=True to "
        f"inspect it deliberately.",
        phase=consumer,
        reaction_ids=[],
        artifact_paths=[str(f.get("artifact", "")) for f in leaves if f.get("artifact")],
    )
