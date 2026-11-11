#!/usr/bin/env python3
"""Freeze an official AGORA2 cohort without running numerical optimizations.

Run from the repository root with ``python scripts/strata/cohort/acquire_models_pilot.py``.
Selection depends only on public VMH names and version metadata, never solver output.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import traceback
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode


ROOT = Path(__file__).resolve().parents[3]
def _in_archive(root, rel):
    """Path of a recorded cohort input. The cohort models, the three cohort model
    lists and the records the cohort policy names come from the data archive,
    unpacked into data/archive/ (data/archive/README.md). Paths recorded in the
    working layout (the folder names they were measured under) are translated
    to this repository's folder names first. Any other path is read as recorded."""
    rel = str(rel)
    for old, new in _RECORDED:
        if rel == old or rel.startswith(old + "/"):
            rel = new + rel[len(old):]
            break
    if rel.startswith(_ARCHIVED) or rel.rstrip("/") + "/" in _ARCHIVED:
        return root / "data/archive" / rel
    return root / rel


_ARCHIVED = ('data/cohort/pilot/', 'data/cohort/original/', 'data/cohort/scale/', 'configs/strata/cohort/pilot/cohort_registry.json', 'configs/strata/cohort/original/cohort_registry.json', 'configs/strata/cohort/scale/cohort_registry.json', 'results/strata/cohort/confirmation/memory_preflight.json', 'results/strata/cohort/query_budget/offline_checks.json', 'results/strata/cohort/query_budget/preflight_attempt_2026-10-19.json', 'results/strata/cohort/scaling/preflight.json')
_RECORDED = (('results/strata/cohort_amortization_v1', 'results/strata/cohort/amortization'), ('results/strata/cohort_query_budget_v1', 'results/strata/cohort/query_budget'), ('results/strata/cohort_confirmation_v1', 'results/strata/cohort/confirmation'), ('configs/strata/cohort_amortization_v1', 'configs/strata/cohort/amortization'), ('configs/strata/cohort_query_budget_v1', 'configs/strata/cohort/query_budget'), ('configs/strata/cohort_confirmation_v1', 'configs/strata/cohort/confirmation'), ('results/strata/cohort_condition_v1', 'results/strata/cohort/conditions'), ('configs/strata/cohort_condition_v1', 'configs/strata/cohort/conditions'), ('results/strata/cohort_original_v1', 'results/strata/cohort/original'), ('configs/strata/cohort_original_v1', 'configs/strata/cohort/original'), ('results/strata/cohort_scaling_v2', 'results/strata/cohort/scaling'), ('configs/strata/cohort_scaling_v2', 'configs/strata/cohort/scaling'), ('results/strata/cohort_pilot_v1', 'results/strata/cohort/pilot'), ('results/strata/cohort_scale_v1', 'results/strata/cohort/scale'), ('configs/strata/cohort_pilot_v1', 'configs/strata/cohort/pilot'), ('configs/strata/cohort_scale_v1', 'configs/strata/cohort/scale'), ('data/strata/cohort_original_v1', 'data/cohort/original'), ('data/strata/cohort_pilot_v1', 'data/cohort/pilot'), ('data/strata/cohort_scale_v1', 'data/cohort/scale'))


DATA = _in_archive(ROOT, "data/cohort/pilot")
REGISTRY = _in_archive(ROOT, "configs/strata/cohort/pilot/cohort_registry.json")
POLICY = REGISTRY.with_name("pilot_policy.json")
API = "https://vmh.life/api/getMicrobeReconstructions"
FAMILY = "agora2_2.01"
# Fixed before model acquisition or any timing/optimization. This is a purposive
# diversity pilot, not a random or statistically representative AGORA2 sample.
GENERA = [
    "Abiotrophia", "Acidaminococcus", "Akkermansia", "Alistipes",
    "Anaerostipes", "Bacteroides", "Bifidobacterium", "Blautia",
    "Clostridium", "Collinsella", "Coprococcus", "Desulfovibrio",
    "Eggerthella", "Enterococcus", "Escherichia", "Eubacterium",
    "Faecalibacterium", "Fusobacterium", "Lactobacillus", "Methanobrevibacter",
    "Parabacteroides", "Prevotella", "Roseburia", "Ruminococcus", "Veillonella",
]
ALIASES = {
    "acetate": ["EX_ac[e]", "EX_ac(e)", "EX_ac_e", "EX_ac_e_"],
    "butyrate": ["EX_but[e]", "EX_but(e)", "EX_but_e", "EX_but_e_"],
}


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_frozen_inputs() -> bool:
    """Once benchmark policy exists, acquisition becomes read-only verification."""
    if not POLICY.exists():
        return False
    policy = json.loads(POLICY.read_text())
    if (_in_archive(ROOT, policy["source_registry"])).resolve() != REGISTRY.resolve():
        raise ValueError("Frozen policy references a different cohort registry")
    if digest(REGISTRY) != policy["source_registry_sha256"]:
        raise ValueError("Frozen cohort registry hash mismatch")
    registry = json.loads(REGISTRY.read_text())
    by_id = {entry["model_id"]: entry for entry in registry["models"]}
    verified = 0
    for entry in registry["models"]:
        for path_key, hash_key in [("original_path", "sha256"),
                                   ("canonical_path", "canonical_sha256")]:
            if hash_key not in entry:
                if entry.get("acquisition_status") == "ready":
                    raise ValueError(f"Missing frozen {hash_key}: {entry['model_id']}")
                continue
            if digest(ROOT / entry[path_key]) != entry[hash_key]:
                raise ValueError(f"Frozen {path_key} hash mismatch: {entry['model_id']}")
            verified += 1
    for model in policy["models"]:
        entry = by_id[model["model_id"]]
        if (model["canonical_path"] != entry["canonical_path"] or
                model["canonical_sha256"] != entry["canonical_sha256"]):
            raise ValueError(f"Policy/registry canonical input mismatch: {model['model_id']}")
    print(f"Frozen cohort verified: registry and {verified} raw/canonical files; "
          "no downloads or writes performed.", flush=True)
    return True


def rel(path: Path) -> str:
    return str(path.relative_to(ROOT))


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def fetch(url: str, path: Path) -> None:
    """Cache exact response bytes; reject unsuccessful HTTP responses."""
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".download")
    subprocess.run(
        ["curl", "--fail", "--location", "--silent", "--show-error",
         "--max-time", "90", "--retry", "2", "--retry-delay", "1",
         "--user-agent", "Mozilla/5.0", url, "--output", str(temporary)],
        check=True,
    )
    temporary.replace(path)


def url(**query: str) -> str:
    return API + "?" + urlencode(query)


def slug(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("_")


def make_plan() -> dict:
    registry = {
        "schema_version": 1,
        "cohort_id": "agora2_201_genus_pilot_v1",
        "created_utc": now(),
        "source_collection": "AGORA2",
        "source_version": "2.01",
        "source_family_key": FAMILY,
        "source_publication": "https://doi.org/10.1038/s41587-022-01628-0",
        "source_download_page": "https://vmh.life/reconstructionDownload",
        "source_api": API,
        "source_scope": "Current official VMH API exports labeled AGORA2 2.01; historical archive byte identity not assumed.",
        "selection": {
            "kind": "purposive genus-diverse pilot",
            "genera_in_order": GENERA,
            "rule": "For each predeclared genus, sort the names returned by the VMH suggestion endpoint; select the first exact genus match with an AGORA2 2.01 version. The API suggestion set is not assumed exhaustive. No selection by feasibility, size, objective, or timing.",
            "timing_independent": True,
            "representative_random_sample": False,
        },
        "biological_condition": {
            "bounds": "Preserve all bounds in the official SBML export without medium modification.",
            "objective": "Preserve the active objective of the official SBML export.",
            "interpretation": "As-exported capability screen, not a standardized diet or experimentally validated secretion prediction.",
        },
        "query_plan": {
            "order": ["growth", "acetate", "butyrate"],
            "growth": "Maximize the exported biomass objective, if metadata confirms biomass.",
            "products": "Maximize secretion at 90% of attained growth; use original bounds otherwise.",
            "growth_fraction": 0.9,
            "product_aliases": ALIASES,
            "missing_exchange_policy": "unavailable; never impute a zero optimum or add a reaction",
            "infeasible_growth_policy": "report failure; do not alter medium or drop model",
            "drug_query_deviation": "Drug queries replaced before timing by acetate and butyrate; no drug-specific exposure or pathway assumptions introduced.",
        },
        "numerical_optimizations_performed_by_acquisition": 0,
        "models": [],
        "selection_failures": [],
    }
    for genus in GENERA:
        suggestion_url = url(suggest=genus)
        suggestion_path = DATA / "metadata" / f"suggest_{genus}.json"
        fetch(suggestion_url, suggestion_path)
        suggestions = json.loads(suggestion_path.read_text())["results"]
        names = sorted(n for n in suggestions if n.split()[0] == genus)
        found = False
        for name in names:
            model_id = slug(name)
            version_url = url(id=name)
            version_path = DATA / "metadata" / f"{model_id}_versions.json"
            fetch(version_url, version_path)
            versions = json.loads(version_path.read_text())
            available = versions.get("available_versions", [versions])
            matched = [v for v in available if v.get("family_key") == FAMILY]
            if not matched:
                continue
            registry["models"].append({
                "model_id": model_id,
                "organism": name,
                "genus": genus,
                "source_url": url(id=name, version=FAMILY, format="sbml"),
                "format": "sbml",
                "original_path": rel(DATA / "originals" / f"{model_id}.xml"),
                "canonical_path": rel(DATA / "canonical" / f"{model_id}.json"),
                "metadata_path": rel(version_path),
                "metadata_sha256": digest(version_path),
                "metadata_url": version_url,
                "source_version_metadata": matched[0],
                "selection_suggestions_path": rel(suggestion_path),
                "selection_suggestions_sha256": digest(suggestion_path),
                "selection_suggestions_url": suggestion_url,
                "acquisition_status": "planned",
            })
            found = True
            break
        if not found:
            registry["selection_failures"].append({"genus": genus, "reason": "No exact genus match with AGORA2 2.01 among returned suggestions.", "suggestions_path": rel(suggestion_path)})
        print(f"Selected {genus}: {registry['models'][-1]['organism'] if found else 'unavailable'}", flush=True)
    registry["selection_frozen_utc"] = now()
    write_json(REGISTRY, registry)
    return registry


def acquire(registry: dict, limit: int | None) -> None:
    import cobra
    from cobra.util.solver import linear_reaction_coefficients

    cobra.Configuration().solver = "glpk"
    registry["query_plan"]["product_aliases"] = ALIASES
    registry["query_plan"]["alias_provenance"] = "Trailing-underscore aliases identified from the first four SBML exports before benchmark timing or numerical solves; official SBML encoding differs from the JSON API encoding."
    registry["canonicalization"] = {
        "library": "COBRApy", "version": cobra.__version__,
        "loader": "cobra.io.read_sbml_model", "writer": "cobra.io.save_json_model",
        "solver_attached_during_loading": "glpk", "optimize_called": False,
        "scope": "I/O conversion only, excluded from benchmark timing; original source bytes retained.",
    }
    for entry in registry["models"][:limit]:
        original = _in_archive(ROOT, entry["original_path"])
        canonical = _in_archive(ROOT, entry["canonical_path"])
        if entry.get("acquisition_status") == "ready":
            if digest(original) != entry["sha256"] or digest(canonical) != entry["canonical_sha256"]:
                raise ValueError(f"Frozen file hash mismatch for {entry['model_id']}")
        fetch(entry["source_url"], original)
        try:
            model = cobra.io.read_sbml_model(str(original))
        except cobra.io.sbml.CobraSBMLError as error:
            entry.update({
                "sha256": digest(original), "bytes": original.stat().st_size,
                "retrieved_utc": now(), "acquisition_status": "invalid_source",
                "load_error": str(error),
                "load_error_cause": str(error.__cause__),
                "load_error_traceback": traceback.format_exc(),
                "exclusion_policy": "Retain invalid source bytes and report format exclusion; do not repair, substitute, or solve.",
            })
            registry["last_updated_utc"] = now()
            write_json(REGISTRY, registry)
            print(f"Invalid source {entry['model_id']}: {error.__cause__}", flush=True)
            continue
        objective = {r.id: float(c) for r, c in linear_reaction_coefficients(model).items()}
        if not objective:
            raise ValueError(f"Missing source objective: {entry['model_id']}")
        canonical.parent.mkdir(parents=True, exist_ok=True)
        cobra.io.save_json_model(model, str(canonical), sort=False, pretty=False)
        encoded = json.loads(canonical.read_text())
        source_rxns = {r.id: r for r in model.reactions}
        for reaction in encoded["reactions"]:
            source = source_rxns[reaction["id"]]
            assert (reaction["lower_bound"], reaction["upper_bound"]) == source.bounds
            assert reaction.get("objective_coefficient", 0) == objective.get(source.id, 0)
            assert reaction["metabolites"] == {m.id: c for m, c in source.metabolites.items()}
        # These invariants exercise the actual canonical loader, without solving.
        reloaded = cobra.io.load_json_model(str(canonical))
        assert len(reloaded.reactions) == len(model.reactions)
        assert len(reloaded.metabolites) == len(model.metabolites)
        assert {r.id: float(c) for r, c in linear_reaction_coefficients(reloaded).items()} == objective
        queries = [{"name": "growth", "available": True, "objective": objective,
                    "sense": model.objective.direction,
                    "objective_reaction_names": {rid: source_rxns[rid].name for rid in objective}}]
        for product, aliases in ALIASES.items():
            matches = [rid for rid in aliases if rid in source_rxns]
            if len(matches) > 1:
                raise ValueError(f"Ambiguous {product} exchanges for {entry['model_id']}")
            if not matches:
                queries.append({"name": product, "available": False, "reason": "No predeclared exchange alias in source model."})
                continue
            rxn = source_rxns[matches[0]]
            if len(rxn.metabolites) != 1:
                raise ValueError(f"Product candidate is not a single-metabolite exchange: {rxn.id}")
            metabolite, coefficient = next(iter(rxn.metabolites.items()))
            secretion_sign = 1.0 if coefficient < 0 else -1.0
            queries.append({"name": product, "available": True, "reaction_id": rxn.id,
                            "reaction_name": rxn.name, "metabolite_id": metabolite.id,
                            "metabolite_name": metabolite.name, "objective": {rxn.id: secretion_sign},
                            "sense": "max", "original_bounds": list(rxn.bounds),
                            "stoichiometry": float(coefficient)})
        numerical_input = [{"id": r.id, "bounds": list(r.bounds),
                            "objective": objective.get(r.id, 0),
                            "metabolites": sorted((m.id, float(c)) for m, c in r.metabolites.items())}
                           for r in model.reactions]
        fingerprint = hashlib.sha256(json.dumps(numerical_input, sort_keys=True).encode()).hexdigest()
        entry.update({
            "sha256": digest(original), "canonical_sha256": digest(canonical),
            "retrieved_utc": now(), "bytes": original.stat().st_size,
            "canonical_bytes": canonical.stat().st_size,
            "source_model_id": model.id,
            "n_reactions": len(model.reactions), "n_metabolites": len(model.metabolites),
            "n_genes": len(model.genes), "n_nonzero_stoichiometry": sum(len(r.metabolites) for r in model.reactions),
            "objective": objective, "objective_sense": model.objective.direction,
            "bounds_preserved": True, "stoichiometry_preserved": True,
            "objective_preserved": True, "numerical_input_sha256": fingerprint,
            "queries": queries, "acquisition_status": "ready",
        })
        registry["last_updated_utc"] = now()
        write_json(REGISTRY, registry)
        print(f"Ready {entry['model_id']}: {len(model.reactions)} reactions, "
              f"{len(model.metabolites)} metabolites, "
              f"products {[q['name'] for q in queries[1:] if q['available']]}", flush=True)
    registry["ready_models"] = sum(m.get("acquisition_status") == "ready" for m in registry["models"])
    registry["invalid_source_models"] = sum(m.get("acquisition_status") == "invalid_source" for m in registry["models"])
    registry["acquisition_complete"] = all(m.get("acquisition_status") in {"ready", "invalid_source"} for m in registry["models"])
    write_json(REGISTRY, registry)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--limit", type=int, default=None, help="Acquire the first N frozen models; omitted means all.")
    args = parser.parse_args()
    if verify_frozen_inputs():
        return
    registry = json.loads(REGISTRY.read_text()) if REGISTRY.exists() else make_plan()
    if not args.plan_only:
        acquire(registry, args.limit)


if __name__ == "__main__":
    main()
