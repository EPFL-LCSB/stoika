"""`B_digest_v2` — a versioned preparation identity that sees the reference package.

`B_digest_v1` (:mod:`stoika.core.state_digest`) identifies the *scientific
state carried on the model object*. It is deliberately unchanged and keeps its
version: every value already recorded under it stays valid and comparable.

It has one gap, and this module closes it rather than papering over it. A
reference-state thermodynamic package can change what a prepared case *means*
while leaving the model object's own fields identical at the moment the digest
is taken — so a case could change its scientific content without moving
`B_digest_v1`. A separate file SHA next to the result is useful provenance, but
it does not make the package part of the case's identity.

FOUR CONCEPTS, KEPT APART
-------------------------
``source_byte_hash``
    Exact artifact provenance. Answers "which bytes were on disk". Moves when a
    file is re-serialised, re-ordered or moved, even if nothing scientific
    changed. Never used on its own as scientific identity.

``semantic_preparation_identity`` (this module, `B_digest_v2`)
    Canonical scientific content: the layer-1 biological state, plus the
    consumed reference-state payload, plus the declared conventions
    (units, mapping, uncertainty, compartment conditions, adapters).
    Invariant to path, timestamp and dictionary insertion order.

``mathematical_identity``
    `P_digest_v1` — the emitted variables, bounds, rows and objective.
    **Not touched here.** A package label must never be bolted onto P merely to
    force a new P digest when the emitted mathematics is unchanged.

``execution_record``
    Translator/backend identity and effective numerical policy. See
    :func:`execution_manifest`.

PACKAGE SCOPE IS DECLARED, NOT ASSUMED
--------------------------------------
``package_scope`` records which of two definitions was used, because silently
alternating them would make digests incomparable:

``"consumed_subset"`` (default)
    Only the entries the model actually consumes. Two models sharing one large
    database get different, meaningful identities.

``"complete_source"``
    The whole package. Cheaper, but a database edit far from this model still
    moves the identity.

Either way the payload is canonicalised by content, so a re-serialised database
with identical numbers digests identically.
"""

from __future__ import annotations

import hashlib
import json
from typing import Any, Literal, Mapping

from stoika.core.state_digest import biological_state_digest

__all__ = [
    "B_DIGEST_V2_VERSION",
    "PackageScope",
    "reference_package_identity",
    "preparation_identity",
    "execution_manifest",
]

B_DIGEST_V2_VERSION = "B_digest_v2"

PackageScope = Literal["consumed_subset", "complete_source"]

#: Fields of a thermodynamic package entry that carry scientific content.
#: Everything else in an entry (ids, names, free text) is provenance.
_CONSEQUENTIAL_ENTRY_FIELDS = (
    "deltaGf_std",
    "deltaGf_err",
    "error",
    "charge",
    "nH",
    "cc_vector_status",
    "cc_compound_vector",
    "struct_cues",
)


def _h(payload: Any) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":"),
                   default=repr).encode()
    ).hexdigest()[:16]


def _num(x: Any) -> Any:
    if isinstance(x, bool) or x is None:
        return x
    if isinstance(x, float):
        return repr(x)
    return x


def _entry(e: Mapping[str, Any]) -> list:
    return sorted((k, _num(e.get(k))) for k in _CONSEQUENTIAL_ENTRY_FIELDS
                  if k in e)


def reference_package_identity(package: Mapping[str, Any], *,
                               consumed_ids: set[str] | None = None,
                               scope: PackageScope = "consumed_subset"
                               ) -> dict[str, Any]:
    """Content identity of a reference-state thermodynamic package.

    Parameters
    ----------
    package
        The loaded package (the object a thermo JSON deserialises to).
    consumed_ids
        Metabolite ids the case actually consumes. Required for
        ``scope="consumed_subset"``.
    scope
        Which definition of "the package" this identity covers. Recorded in the
        result so two digests are never compared across different scopes.
    """
    mets = package.get("metabolites", {}) or {}
    if scope == "consumed_subset":
        if consumed_ids is None:
            raise ValueError(
                "scope='consumed_subset' needs consumed_ids; pass the model's "
                "metabolite ids, or choose scope='complete_source'")
        keys = sorted(k for k in mets if k in consumed_ids)
        missing = sorted(consumed_ids - set(mets))
    else:
        keys = sorted(mets)
        missing = []

    entries = [[k, _entry(mets[k])] for k in keys]

    # Declared conventions that travel WITH the package and change its meaning.
    conventions = {
        "units": package.get("units"),
        "conditions": sorted((k, _num(v)) for k, v in
                             (package.get("conditions") or {}).items()),
        "microspecies_source": package.get("microspecies_source"),
        "cc_basis_present": package.get("cc_basis") is not None,
    }
    return {
        "package_scope": scope,
        "n_entries_covered": len(keys),
        "n_consumed_ids_absent_from_package": len(missing),
        "entries_digest": _h(entries),
        "conventions_digest": _h(conventions),
        "conventions": conventions,
        "digest": _h({"scope": scope, "entries": _h(entries),
                      "conventions": _h(conventions)}),
    }


def preparation_identity(model: Any, *,
                         package: Mapping[str, Any] | None = None,
                         package_scope: PackageScope = "consumed_subset",
                         declared_conventions: Mapping[str, Any] | None = None,
                         extra_sets: Mapping[str, Any] | None = None,
                         ) -> dict[str, Any]:
    """`B_digest_v2` — the semantic preparation identity of a scientific case.

    Composes, without redefining any of them:

    * ``B_digest_v1`` over the model object (unchanged, still versioned v1);
    * the reference-package identity, at the declared scope;
    * the declared conventions and adapters in force at this stage.

    Deliberately excludes source paths, timestamps and insertion order. A change
    of implementation provenance that leaves the represented scientific values
    alone must NOT move this digest, and must not be reported as a mathematical
    change.
    """
    b1 = biological_state_digest(model, extra_sets=dict(extra_sets or {}))

    pkg = None
    if package is not None:
        consumed = {m.id for m in getattr(model, "metabolites", [])}
        pkg = reference_package_identity(package, consumed_ids=consumed,
                                         scope=package_scope)

    conventions = {
        # charge information state is part of the preparation's meaning:
        # "all zero" and "declared uninformative" are different cases.
        "allow_uninformative_charge_vector":
            bool(getattr(model, "allow_uninformative_charge_vector", False)),
        "allow_fba_as_tfba": bool(getattr(model, "allow_fba_as_tfba", False)),
        "thermo_db_units": getattr(model, "thermo_db_units", None),
        "charge_annotation_gate": getattr(model, "charge_annotation_gate", None),
        **{k: _num(v) for k, v in (declared_conventions or {}).items()},
    }

    components = {
        "biological_state_v1": b1["digest"],
        "reference_package": (pkg or {}).get("digest"),
        "declared_conventions": _h(conventions),
    }
    return {
        "version": B_DIGEST_V2_VERSION,
        "digest": _h({"version": B_DIGEST_V2_VERSION, "components": components}),
        "components": components,
        "biological_state_v1": b1,
        "reference_package": pkg,
        "declared_conventions": conventions,
        "covers": ("layer-1 biological state, the reference-state package at the "
                   "declared scope, and the declared preparation conventions. "
                   "Does NOT cover emitted mathematics (see P_digest_v1) or "
                   "execution policy (see execution_manifest)."),
    }


def execution_manifest(solver: Any, *, problem_digest: str | None = None,
                       requested: Mapping[str, Any] | None = None,
                       effective: Mapping[str, Any] | None = None,
                       translator_revision: str | None = None,
                       ) -> dict[str, Any]:
    """A small record of the construction/execution configuration (stage S).

    An in-place builder that returns ``None`` is not a reason execution cannot
    be identified: the built state is read from its owner. This identifies the
    RECORDED CONSTRUCTION AND EXECUTION CONFIGURATION -- not the entire live
    solver memory state, and not an independently canonical serialisation of the
    native object. A field that cannot be recovered is recorded as
    ``unavailable`` rather than omitted, so the S-stage claim narrows visibly
    instead of silently.
    """
    def _try(fn, default="unavailable"):
        try:
            return fn()
        except Exception:                                   # noqa: BLE001
            return default

    native = getattr(solver, "_solver_problem", None)
    out = {
        "P_digest": problem_digest or "unavailable",
        "backend": _try(lambda: solver.get_solver_name()),
        "backend_version": _try(lambda: solver.get_version()),
        "translator_revision": translator_revision or "unavailable",
        "native_object_present": native is not None,
        "native_shape": {
            "num_vars": _try(lambda: int(native.NumVars)),
            "num_constrs": _try(lambda: int(native.NumConstrs)),
            "num_gen_constrs": _try(lambda: int(native.NumGenConstrs)),
            "num_bin_vars": _try(lambda: int(native.NumBinVars)),
            "num_sos": _try(lambda: int(native.NumSOS)),
        } if native is not None else "unavailable",
        "requested_parameters": dict(requested or {}),
        "effective_parameters": dict(effective or {}),
        "scope_note": ("identifies the recorded construction/execution "
                       "configuration, not the live solver memory state"),
    }
    out["digest"] = _h({k: v for k, v in out.items() if k != "scope_note"})
    return out
