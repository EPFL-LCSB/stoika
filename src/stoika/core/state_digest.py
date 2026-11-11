"""`B_digest_v1` — a content identity for the SCIENTIFIC instance.

STRATA's experiment identity is ``Omega = (theta, phi, s, rho)``: biological
condition, mathematical formulation, solver backend, numerical policy. This
module fixes an identity for ``theta`` alone — the scientific problem *before*
any mathematical encoding is chosen.

The point is attribution. When a result changes, the question "did the biology
change?" must be answerable without reading a diff, and it must be answerable
independently of which formulation or backend produced the number. A digest that
moved when the solver seed moved would be useless for that.

WHAT IS INCLUDED
    stoichiometry and reaction/metabolite identities; flux bounds; objective and
    direction; the medium / exchange condition; compartment identities and their
    thermodynamic conditions; the thermodynamic source identity and the
    condition-dependent thermodynamic inputs; and any declared protected /
    candidate / task sets that define the scientific instance.

WHAT IS EXCLUDED
    the solver backend; tolerances, presolve, scaling, threads, seed; the big-M
    vs indicator choice; solver-generated names and ordering artifacts; and the
    filesystem path a model was loaded from.

    The path exclusion is deliberate and is a correction of prior practice. This
    project has previously keyed cached scientific state on absolute paths, so a
    tree that moved re-keyed its own checkpoints. A path is provenance, not
    identity: the same science loaded from two directories is the same science.

Component sub-digests are returned alongside the overall digest so that a
changed identity can be localised — "the medium moved, the stoichiometry did
not" — rather than merely detected.
"""

from __future__ import annotations

import hashlib
import json
from typing import Any

__all__ = [
    "B_DIGEST_VERSION",
    "biological_state_digest",
    "biological_state_components",
]

B_DIGEST_VERSION = "B_digest_v1"


def _h(payload: Any) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":"),
                   default=repr).encode()
    ).hexdigest()[:16]


def _num(x: Any) -> Any:
    """Canonical numeric form.

    ``repr`` of a float round-trips exactly in CPython, so this is deterministic
    for a given in-memory value while still moving for a perturbation as small
    as 1e-12. Rounding here would silently hide real changes.
    """
    if isinstance(x, bool) or x is None:
        return x
    if isinstance(x, float):
        return repr(x)
    return x


def _reactions(model: Any) -> list:
    rows = []
    for rxn in model.reactions:
        stoich = sorted(
            (met.id, _num(float(coeff)))
            for met, coeff in getattr(rxn, "metabolites", {}).items()
        )
        rows.append([
            rxn.id,
            _num(float(rxn.lower_bound)),
            _num(float(rxn.upper_bound)),
            stoich,
        ])
    return sorted(rows, key=lambda r: r[0])


def _metabolites(model: Any) -> list:
    rows = []
    for met in model.metabolites:
        rows.append([
            met.id,
            getattr(met, "compartment", None),
            _num(getattr(met, "charge", None)),
            getattr(met, "formula", None),
        ])
    return sorted(rows, key=lambda r: r[0])


def _objective(model: Any) -> dict:
    obj = getattr(model, "objective", None) or {}
    terms = []
    for key, coeff in obj.items():
        terms.append([getattr(key, "id", str(key)), _num(float(coeff))])
    return {
        "terms": sorted(terms, key=lambda t: t[0]),
        "direction": getattr(model, "objective_direction", None),
    }


def _medium(model: Any) -> dict:
    """The exchange condition.

    Derived from the boundary reactions' bounds rather than from a `medium`
    attribute, because the bounds are what the mathematics actually sees and the
    attribute is frequently None even on a model whose medium has been applied.
    """
    rows = []
    for rxn in model.reactions:
        if getattr(rxn, "is_exchange", False):
            rows.append([rxn.id, _num(float(rxn.lower_bound)),
                         _num(float(rxn.upper_bound))])
    explicit = getattr(model, "medium", None)
    return {
        "exchange_bounds": sorted(rows, key=lambda r: r[0]),
        "declared_medium": (sorted((k, _num(v)) for k, v in explicit.items())
                            if isinstance(explicit, dict) else None),
    }


def _compartments(model: Any) -> dict:
    def _d(attr: str) -> list:
        val = getattr(model, attr, None) or {}
        return sorted((k, _num(v)) for k, v in val.items()) if isinstance(val, dict) else []

    bounds = getattr(model, "compartment_log_concentration_bounds", None) or {}
    return {
        "identities": sorted((k, v) for k, v in
                             (getattr(model, "compartments", None) or {}).items()),
        "ph": _d("compartment_ph"),
        "ionic_strength": _d("compartment_ionic_strength"),
        "potential_mv": _d("compartment_potential_mv"),
        "log_concentration_bounds": sorted(
            (k, _num(float(v[0])), _num(float(v[1]))) for k, v in bounds.items()
        ) if isinstance(bounds, dict) else [],
    }


def _thermo(model: Any) -> dict:
    """Condition-dependent thermodynamic inputs, plus the source identity.

    Only present when TFA is part of the case; a plain FBA model returns a block
    with empty term lists, which is itself a stable identity.
    """
    rxn_rows = []
    for rxn in model.reactions:
        t = getattr(rxn, "thermo", None) or {}
        if not t:
            continue
        rxn_rows.append([
            rxn.id,
            _num(t.get("dG_prime_o_r")),
            _num(t.get("dG_prime_o_r_unc")),
            bool(t.get("is_thermo_calculated", False)),
        ])
    met_rows = []
    for met in model.metabolites:
        t = getattr(met, "thermo", None) or {}
        if not t:
            continue
        met_rows.append([
            met.id,
            _num(t.get("dG_prime_o_f")),
            _num(t.get("dG_prime_o_f_unc")),
            _num(t.get("charge_transformed")),
            _num(t.get("nH_transformed")),
        ])
    return {
        "units": getattr(model, "thermo_db_units", None),
        "correlated_basis_present": getattr(model, "cc_uncertainty_basis", None)
        is not None,
        "reactions": sorted(rxn_rows, key=lambda r: r[0]),
        "metabolites": sorted(met_rows, key=lambda r: r[0]),
    }


def _sets(model: Any, extra_sets: dict[str, Any] | None) -> dict:
    """Declared protected / candidate / task sets, when they define the case."""
    out: dict[str, Any] = {}
    for attr in ("protected_reactions", "candidate_reactions", "task_reactions",
                 "core_reactions", "protected_metabolites"):
        val = getattr(model, attr, None)
        if val:
            out[attr] = sorted(str(v) for v in val)
    for key, val in (extra_sets or {}).items():
        out[key] = sorted(str(v) for v in val) if hasattr(val, "__iter__") \
            and not isinstance(val, str) else str(val)
    return out


def biological_state_components(model: Any, *,
                                extra_sets: dict[str, Any] | None = None
                                ) -> dict[str, Any]:
    """Per-component sub-digests, so a change can be localised, not just seen."""
    parts = {
        "reactions": _reactions(model),
        "metabolites": _metabolites(model),
        "objective": _objective(model),
        "medium": _medium(model),
        "compartments": _compartments(model),
        "thermo": _thermo(model),
        "sets": _sets(model, extra_sets),
    }
    return {name: _h(payload) for name, payload in parts.items()}


def biological_state_digest(model: Any, *,
                            extra_sets: dict[str, Any] | None = None
                            ) -> dict[str, Any]:
    """`B_digest_v1` for a scientific instance.

    Returns the version tag, the overall digest, and the component sub-digests.
    Deterministic for a given in-memory model; invariant to backend, numerical
    policy, formulation choice and load path.
    """
    components = biological_state_components(model, extra_sets=extra_sets)
    return {
        "version": B_DIGEST_VERSION,
        "digest": _h({"version": B_DIGEST_VERSION, "components": components}),
        "components": components,
    }
