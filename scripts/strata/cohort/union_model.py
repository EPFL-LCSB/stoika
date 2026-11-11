"""Exact union/mask baseline for a collection of plain steady-state LP GEMs.

This is a mathematical counterbaseline, not a proposed biological pan-model.
Input is ``{member_name: canonical_cobra_json_dict}``. All reactions must carry
explicit finite bounds; all mass-balance rows have zero RHS. Nonlinear, integer,
thermodynamic and arbitrary extra constraints are outside this helper's scope.

``build_union(models)`` returns a JSON-serializable dictionary with:

* ``union_model``: canonical COBRA JSON, initially all reactions fixed at zero;
* ``reaction_ids`` and ``metabolite_ids``: emitted coordinate order;
* ``members[name]``: dense ``bounds`` and ``objective`` arrays in reaction order,
  plus source-to-union reaction/metabolite maps and reaction indices;
* ``diagnostics``: sizes, identifier conflicts and an exact embedding audit.

A column is shared only when its literal source reaction ID AND complete
stoichiometry agree. Float.hex records the coefficients without rounding.
Different biomass coefficients therefore create different union columns even
when the biomass reaction ID is the same. Literal metabolite IDs identify rows;
annotations, chemical aliases and compartments never merge different IDs.
Metadata conflicts are reported, not used to change the LP. Generated union
names prevent identifiers from colliding with the helper's own namespace.

For one member, fix every nonmember column to zero and apply that member's
bounds, objective and objective direction. The active matrix is the original
matrix under explicit coordinate maps, while extra rows reduce to 0 = 0.
Positive lower bounds are restored for active reactions and MUST NOT be carried
onto inactive reactions. Switching members requires replacing the entire
objective, or clearing coefficients changed since the previous member.

Union construction and mask materialisation must be timed once and amortized,
not omitted from the benchmark. This module imports no modelling or solver code.
"""
from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from collections.abc import Mapping
from typing import Any


def _json_hash(value: Any) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def _number(value: Any, context: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{context}: expected a JSON number, got {value!r}")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{context}: nonfinite values are outside the supported canonical format")
    return 0.0 if result == 0.0 else result


def _identifier(value: Any, context: str) -> str:
    if not isinstance(value, str) or not value:
        raise ValueError(f"{context}: expected a nonempty string identifier")
    return value


def _normalise_member(name: str, model: Mapping[str, Any]) -> dict:
    """Extract only the declared plain-LP semantics; refuse known extensions."""
    for key in ("constraints", "variables", "objective", "quadratic_objective",
                "quadratic_constraints", "indicator_constraints", "sos_constraints",
                "cc_state", "temperature_k", "compartment_ph"):
        if key in model and model[key] not in (None, {}, []):
            raise ValueError(f"{name}: {key!r} is not a supported plain canonical FBA field")
    if _number(model.get("objective_constant", 0), f"{name}.objective_constant") != 0:
        raise ValueError(f"{name}: a nonzero objective constant is not supported")
    direction = model.get("objective_direction", "max")
    if direction not in ("max", "min"):
        raise ValueError(f"{name}: objective_direction must be max or min")
    metabolites = {}
    for met in model["metabolites"]:
        mid = _identifier(met["id"], f"{name}.metabolite.id")
        if mid in metabolites:
            raise ValueError(f"{name}: duplicate metabolite ID {mid!r}")
        for key in ("bound", "_bound", "rhs"):
            if key in met and _number(met[key], f"{name}.{mid}.{key}") != 0:
                raise ValueError(f"{name}: {mid!r} has a nonzero balance RHS")
        for key in ("constraint_sense", "_constraint_sense"):
            if key in met and met[key] not in ("E", "=", "=="):
                raise ValueError(f"{name}: {mid!r} is not an equality mass-balance row")
        metabolites[mid] = met
    reactions = {}
    for reaction in model["reactions"]:
        rid = _identifier(reaction["id"], f"{name}.reaction.id")
        if rid in reactions:
            raise ValueError(f"{name}: duplicate reaction ID {rid!r}")
        for key in ("variable_kind", "variable_type", "domain"):
            if key in reaction and reaction[key] not in ("continuous", "C"):
                raise ValueError(f"{name}: {rid!r} has a noncontinuous domain")
        lb = _number(reaction["lower_bound"], f"{name}.{rid}.lower_bound")
        ub = _number(reaction["upper_bound"], f"{name}.{rid}.upper_bound")
        if lb > ub:
            raise ValueError(f"{name}: inconsistent bounds on {rid!r}")
        objective = _number(reaction.get("objective_coefficient", 0), f"{name}.{rid}.objective")
        stoichiometry = []
        for mid, value in sorted(reaction["metabolites"].items()):
            if mid not in metabolites:
                raise ValueError(f"{name}: {rid!r} references undeclared metabolite {mid!r}")
            coefficient = _number(value, f"{name}.{rid}.{mid}")
            if coefficient != 0:
                stoichiometry.append((mid, coefficient.hex()))
        reactions[rid] = {"key": (rid, tuple(stoichiometry)), "bounds": [lb, ub],
                          "objective": objective}
    return {"metabolites": metabolites, "reactions": reactions,
            "objective_direction": direction, "source_sha256": _json_hash(model)}


def build_union(models: Mapping[str, Mapping[str, Any]], *, union_id: str = "cohort_lp_union") -> dict:
    """Build a deterministic union and member masks without constructing a solver."""
    if not models:
        raise ValueError("At least one member is required")
    for name in models:
        _identifier(name, "member name")
    normalised = {name: _normalise_member(name, model) for name, model in sorted(models.items())}
    metabolite_sources = defaultdict(dict)
    reaction_variants = defaultdict(set)
    for name, data in normalised.items():
        for mid, metadata in data["metabolites"].items():
            metabolite_sources[mid][name] = metadata
        for rid, reaction in data["reactions"].items():
            reaction_variants[rid].add(reaction["key"])
    met_map = {mid: f"UM{i:07d}" for i, mid in enumerate(sorted(metabolite_sources))}
    keys = sorted({key for variants in reaction_variants.values() for key in variants})
    key_index = {key: i for i, key in enumerate(keys)}
    reaction_ids = [f"UR{i:07d}" for i in range(len(keys))]
    union_reactions = []
    for i, (rid, coefficients) in enumerate(keys):
        union_reactions.append({
            "id": reaction_ids[i], "name": rid,
            "metabolites": {met_map[mid]: float.fromhex(coefficient) for mid, coefficient in coefficients},
            "lower_bound": 0.0, "upper_bound": 0.0, "objective_coefficient": 0.0,
            "gene_reaction_rule": "", "subsystem": "mathematical union baseline",
        })
    union_model = {
        "id": union_id, "name": "Mathematical union for member-masked plain FBA",
        "version": "1", "compartments": {"union": "mathematical row coordinates"},
        "genes": [],
        "metabolites": [{"id": uid, "name": mid, "compartment": "union"}
                        for mid, uid in met_map.items()],
        "reactions": union_reactions,
    }
    members = {}
    for name, data in normalised.items():
        bounds = [[0.0, 0.0] for _ in keys]
        objective = [0.0 for _ in keys]
        source_map, indices = {}, {}
        for rid, reaction in data["reactions"].items():
            i = key_index[reaction["key"]]
            bounds[i] = list(reaction["bounds"])
            objective[i] = reaction["objective"]
            source_map[rid], indices[rid] = reaction_ids[i], i
        members[name] = {"bounds": bounds, "objective": objective,
                         "objective_direction": data["objective_direction"],
                         "reaction_map": source_map, "reaction_indices": indices,
                         "metabolite_map": {mid: met_map[mid] for mid in data["metabolites"]},
                         "source_sha256": data["source_sha256"],
                         "mathematical_identity_sha256": _json_hash({
                             "metabolites": sorted(data["metabolites"]),
                             "reactions": data["reactions"], "direction": data["objective_direction"]})}
    conflicts = []
    for mid, sources in sorted(metabolite_sources.items()):
        fields = {}
        for field in ("compartment", "formula", "charge"):
            values = {name: metadata.get(field) for name, metadata in sources.items()}
            if len({_json_hash(value) for value in values.values()}) > 1:
                fields[field] = values
        if fields:
            conflicts.append({"source_metabolite_id": mid, "fields": fields})
    bundle = {"schema_version": 1, "union_model": union_model,
              "reaction_ids": reaction_ids, "metabolite_ids": list(met_map.values()),
              "members": members,
              "diagnostics": {"member_count": len(members), "union_reactions": len(keys),
                              "union_metabolites": len(met_map),
                              "union_nonzeros": sum(len(r["metabolites"]) for r in union_reactions),
                              "member_reaction_counts": {name: len(m["reaction_map"]) for name, m in members.items()},
                              "reaction_ids_with_stoichiometric_variants": {rid: len(v) for rid, v in sorted(reaction_variants.items()) if len(v) > 1},
                              "metabolite_metadata_conflicts": conflicts,
                              "scope": "Plain LP coordinate embedding; no biological alias reconciliation or thermodynamic equivalence claim"}}
    bundle["diagnostics"]["embedding_audit"] = audit_union(bundle, models)
    return bundle


def audit_union(bundle: Mapping[str, Any], models: Mapping[str, Mapping[str, Any]]) -> dict:
    """Check active coefficients, bounds/objective, and every inactive column.

    This is a structural check, independent of solver outcomes. Raises ValueError
    on an invalid bundle; no optimization or tolerance comparison is involved.
    """
    union_reactions = bundle["union_model"]["reactions"]
    ids = [r["id"] for r in union_reactions]
    if len(set(ids)) != len(ids) or ids != bundle["reaction_ids"]:
        raise ValueError("Union reaction IDs are duplicate or out of declared order")
    row_ids = [m["id"] for m in bundle["union_model"]["metabolites"]]
    if len(set(row_ids)) != len(row_ids) or row_ids != bundle["metabolite_ids"]:
        raise ValueError("Union row IDs are duplicate or out of declared order")
    if set(bundle["members"]) != set(models):
        raise ValueError("Union and source member sets differ")
    rows = set(row_ids)
    if any(not set(r["metabolites"]).issubset(rows) for r in union_reactions):
        raise ValueError("A union column references an undeclared row")
    members = {}
    for name, model in sorted(models.items()):
        original = _normalise_member(name, model)
        state = bundle["members"][name]
        n = len(union_reactions)
        if len(state["bounds"]) != n or len(state["objective"]) != n:
            raise ValueError(f"{name}: state length does not match union columns")
        if set(state["reaction_map"]) != set(original["reactions"]):
            raise ValueError(f"{name}: incomplete reaction mapping")
        if set(state["metabolite_map"]) != set(original["metabolites"]):
            raise ValueError(f"{name}: incomplete metabolite mapping")
        if len(set(state["metabolite_map"].values())) != len(state["metabolite_map"]):
            raise ValueError(f"{name}: two source metabolites were merged")
        if not set(state["metabolite_map"].values()).issubset(rows):
            raise ValueError(f"{name}: a metabolite maps to an undeclared union row")
        if state["objective_direction"] != original["objective_direction"]:
            raise ValueError(f"{name}: objective direction changed")
        active = set()
        active_nonzeros = 0
        for rid, source in original["reactions"].items():
            i = state["reaction_indices"][rid]
            if i in active or i < 0 or i >= n:
                raise ValueError(f"{name}: invalid or reused reaction coordinate")
            active.add(i)
            emitted = union_reactions[i]
            expected = {state["metabolite_map"][mid]: coefficient for mid, coefficient in source["key"][1]}
            observed = {mid: _number(v, "union coefficient").hex() for mid, v in emitted["metabolites"].items() if v != 0}
            if expected != observed or emitted["id"] != state["reaction_map"][rid]:
                raise ValueError(f"{name}: active matrix differs for {rid!r}")
            if state["bounds"][i] != source["bounds"] or state["objective"][i] != source["objective"]:
                raise ValueError(f"{name}: active bounds or objective differ for {rid!r}")
            active_nonzeros += len(expected)
        for i in range(n):
            if i not in active and (state["bounds"][i] != [0.0, 0.0] or state["objective"][i] != 0.0):
                raise ValueError(f"{name}: an inactive column remains enabled or has an objective coefficient")
        members[name] = {"active_columns": len(active), "inactive_columns_fixed_zero": n - len(active),
                         "mapped_rows": len(state["metabolite_map"]), "active_nonzeros": active_nonzeros,
                         "matrix_bound_objective_match": True}
    return {"verdict": "exact active LP embedding under the recorded coordinate maps", "members": members}
