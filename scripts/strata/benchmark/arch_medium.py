#!/usr/bin/env python
"""Put all three models on a declared, physiological medium.

WHY. Until now the medium was whatever each model file happened to ship with,
which is not an experimental condition -- it is an undocumented property of a
download. It was also wildly unequal: iJO1366 shipped 25 uptake-capable
exchanges and Yeast8.3.4 sixteen, while Recon3D shipped **1,401**, every one of
them open at -100. That is why Recon3D's mu* was 31.1 (not a growth rate, an
artefact), why 78 % of its exchange directions were live where the other two
were ~53 %, and why a minimum-active-exchange search there chose from 1,401
options instead of 25.

WHAT IS TAKEN FROM WHERE. Composition -- which components are offered -- comes
from the repository's curated, cited medium files in ``data/media``. Bounds are
NOT taken from them: those files deliberately use a permissive -100 throughout
for degeneracy work, which on iJO1366 gives mu* 3.48 against the ~0.87-0.98
expected on M9 glucose. Calling that "M9 + glucose" in a caption would
misrepresent it. So the composition is curated and the bounds are set here, by
one explicit policy, stated below.

THE POLICY, applied identically to every organism:

    designated carbon source   -10   the near-universal convention
    oxygen                     -20
    other carbon-bearing       -1    amino acids, vitamins, lipids
    carbon-free               -100   salts, trace metals, water, protons
    secretion                 +100   not restricted below the ceiling

No bound is ever +/-1000. That value is not a measurement, it is the
"effectively unbounded" placeholder the model files ship with, and admitting
it into a declared medium would put back the unconstrained condition this
module exists to remove.

"Carbon-bearing" is decided from the METABOLITE FORMULA in the model being
used, not from a hand-written list, so the classification is objective and
travels to any model.

THE IDENTIFIER TRAP. The publication models under
``data/strata/publication_sources/canonical`` use single-underscore BiGG ids
(``EX_arg_L_e``) while ``data/media`` and ``models/human/Recon3D.json`` use
double (``EX_arg__L_e``). Applying a medium across that boundary silently drops
21 of RPMI-1640's 41 components and leaves Recon3D at ZERO growth. Ids are
therefore normalised and every component is required to resolve -- a medium
that half-applies is worse than none, because the model still grows on what
was left open.

EVERY exchange is closed before the medium is applied. Without that pass the
medium is not the specification: the model's own shipped-open exchanges remain
open and are simply added to it.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "src"))
MEDIA_DIR = ROOT / "data/media"

#: curated composition per case, and which component is the carbon source
MEDIUM_FOR_CASE = {
    "PUB_EC": {"file": "e_coli/m9_glucose.json", "carbon_source": "EX_glc__D_e",
               "label": "M9 + glucose, aerobic"},
    "PUB_SC": {"file": "yeast/yeast9_shipped_bounds.json", "carbon_source": None,
               "label": "glucose minimal"},
    "PUB_HS": {"file": "human/rpmi1640.json", "carbon_source": "EX_glc__D_e",
               "label": "RPMI-1640, serum-free"},
}

#: the bound policy, in mmol gDW^-1 h^-1. One place, so a caption can cite it.
#:
#: NOTHING IS EVER SET TO +/-1000. A bound of 1000 is not a number anyone
#: measured -- it is the "effectively unbounded" placeholder these model files
#: ship with, and carrying it into a declared medium would reintroduce exactly
#: the unconstrained condition this module exists to remove. +/-100 is the
#: ceiling, which is also the convention the curated files in data/media
#: already use for their permissive arm.
MAX_ABS_BOUND = 100.0
CARBON_SOURCE_UPTAKE = -10.0
OXYGEN_UPTAKE = -20.0
OTHER_ORGANIC_UPTAKE = -1.0
INORGANIC_UPTAKE = -MAX_ABS_BOUND
SECRETION = MAX_ABS_BOUND
OXYGEN_IDS = {"EX_o2_e", "EX_o2(e)", "r_1992"}


#: Components a curated medium names but the publication model spells
#: differently, or does not have. Two KINDS, kept apart on purpose:
#:
#:   "alias"        the same molecule under another name. No biology changes.
#:   "substitution" a DIFFERENT molecule standing in for one the model lacks.
#:                  A modelling decision, and it is declared as one.
#:
#: Nothing is mapped implicitly: a component that is neither resolvable nor
#: listed here is fatal, because a half-applied medium still grows -- on
#: whatever was left open -- and would look like a successful run.
COMPONENT_MAP = {
    "PUB_HS": {
        "EX_4hpro_LT_e": {
            "to": "EX_4hpro_e", "kind": "alias",
            "why": ("the model's exchange drops the _LT stereochemistry suffix "
                    "that its OWN metabolite 4hpro_LT_e carries; verified to "
                    "exchange exactly that metabolite, so this is a spelling "
                    "difference inside one model file"),
        },
        "EX_cysi__L_e": {
            "to": "EX_cys_L_e", "kind": "substitution",
            "why": ("RPMI-1640 supplies L-cystine (C6H12N2O4S2), the disulfide "
                    "dimer. This model carries no cystine at all -- no cysi "
                    "metabolite exists -- so L-cysteine (C3H7NO2S) is supplied "
                    "instead. Cells import cystine and reduce it to cysteine "
                    "intracellularly, so the sulfur/amino-acid role is served; "
                    "the molecule is NOT the same and one cystine carries two "
                    "cysteine equivalents. At the -1.0 organic uptake bound "
                    "this is not limiting, but it IS a change to the medium "
                    "and is reported as one"),
        },
    },
}


def normalise(rid: str) -> str:
    """BiGG double-underscore ids onto the publication models' single."""
    return rid.replace("__", "_")


def composition(case_id: str) -> tuple[dict, dict]:
    spec = MEDIUM_FOR_CASE[case_id]
    raw = json.loads((MEDIA_DIR / spec["file"]).read_text())
    if isinstance(raw, dict) and "exchange_constraints" in raw:
        comp = {c["reaction_id"] for c in raw["exchange_constraints"]}
    else:
        comp = {k for k, v in raw.items() if isinstance(v, (list, tuple))}
    return comp, spec


def _carbon_bearing(rxn) -> bool:
    """From the metabolite's own formula. No hand-written list."""
    for met in rxn.metabolites:
        f = (getattr(met, "formula", "") or "").strip()
        if not f:
            continue
        i = 0
        while i < len(f):
            if f[i] == "C" and (i + 1 == len(f) or not f[i + 1].islower()):
                return True
            i += 1
    return False


def bounds_for(rid: str, rxn, carbon_source: str | None) -> tuple[float, float]:
    if carbon_source and normalise(rid) == normalise(carbon_source):
        return CARBON_SOURCE_UPTAKE, SECRETION
    if normalise(rid) in {normalise(o) for o in OXYGEN_IDS}:
        return OXYGEN_UPTAKE, SECRETION
    if _carbon_bearing(rxn):
        return OTHER_ORGANIC_UPTAKE, SECRETION
    return INORGANIC_UPTAKE, SECRETION


def clamp_all_bounds(model, ceiling: float = MAX_ABS_BOUND) -> dict:
    """No bound anywhere exceeds the ceiling, internal reactions included.

    A bound of 1000 is not a measurement. It is the "effectively unbounded"
    placeholder these files ship with -- 100 % of iJO1366's and Yeast8.3.4's
    internal reactions carry it, while Recon3D already ships at 100 -- and no
    flux anywhere comes close: the largest internal flux at the optimum is
    56.05, 12.20 and 38.89 respectively. Clamping to 100 therefore costs
    nothing in growth (mu* moves +0.00 % on all three) and removes a number
    nobody chose.

    IT IS NOT NEUTRAL FOR THE COMPARISON, and that is the point of recording
    it here rather than doing it quietly. STRATA derives each big-M from the
    reaction's OWN bounds; pyTFA hardcodes 1000. While the bounds were 1000
    the two coincided -- 3,207 of STRATA's 3,209 big-Ms were 1000 -- which is
    why the tight-M advantage was reported as nearly absent. At a ceiling of
    100 STRATA's big-Ms become 100 and pyTFA's stay 1000, a genuinely 10x
    tighter relaxation. Any widening of the MILP gap after this change is that
    effect, and it is a real property of deriving M from bounds rather than
    fixing it, not an artefact of the clamp.

    Applied identically in both pipelines, so neither acquires a tighter M by
    accident.
    """
    touched = 0
    widest_before = 0.0
    for r in model.reactions:
        lo, hi = float(r.lower_bound), float(r.upper_bound)
        widest_before = max(widest_before, abs(lo), abs(hi))
        nlo, nhi = max(lo, -ceiling), min(hi, ceiling)
        if (nlo, nhi) != (lo, hi):
            _set_bounds(r, nlo, nhi)
            touched += 1
    return {"ceiling": ceiling, "reactions_clamped": touched,
            "widest_bound_before": widest_before,
            "note": ("no bound exceeds the ceiling after this, internal "
                     "reactions included; see the docstring for why this "
                     "changes STRATA's big-M and not pyTFA's")}


def _set_bounds(rxn, lo: float, hi: float) -> None:
    """Both model families, without assuming a settable ``bounds`` tuple."""
    try:
        rxn.bounds = (lo, hi)
    except Exception:                                          # noqa: BLE001
        rxn.lower_bound = lo
        rxn.upper_bound = hi


def apply_medium(model, case_id: str, *, strict: bool = True) -> dict:
    """Close every exchange, then open exactly the declared composition.

    Works on a COBRApy model, a pyTFA ThermoModel (which is one) and STRATA's
    ThermoModel alike: it touches only ``reactions``, ``metabolites``,
    ``formula`` and the bounds, which all three expose. Applying the medium in
    two pipelines is a fresh opportunity for them to diverge, so
    ``exchange_fingerprint`` below exists to prove they did not.
    """
    comp, spec = composition(case_id)
    by_norm = {normalise(r.id): r for r in model.reactions}
    exchanges = [r for r in model.reactions if len(r.metabolites) == 1]

    for r in exchanges:                      # the medium IS the specification
        _set_bounds(r, 0.0, SECRETION)

    mapping = COMPONENT_MAP.get(case_id, {})
    applied, unresolved, mapped = {}, [], []
    for rid in sorted(comp):
        r = by_norm.get(normalise(rid))
        if r is None and rid in mapping:
            entry = mapping[rid]
            r = by_norm.get(normalise(entry["to"]))
            if r is not None:
                mapped.append({"from": rid, **entry})
        if r is None:
            unresolved.append(rid)
            continue
        lo, hi = bounds_for(rid, r, spec["carbon_source"])
        _set_bounds(r, lo, hi)
        applied[r.id] = (lo, hi)
    clamp = clamp_all_bounds(model)
    if unresolved and strict:
        raise RuntimeError(
            f"{case_id}: {len(unresolved)} of {len(comp)} medium components do "
            f"not resolve in this model ({unresolved[:6]}). A half-applied "
            f"medium still grows, on whatever was left open, so this is fatal.")
    return {"case_id": case_id, "medium": spec["file"], "label": spec["label"],
            "components_declared": len(comp), "components_applied": len(applied),
            "unresolved": unresolved, "uptakes_open": len(applied),
            "clamp": clamp,
            "component_map_applied": mapped,
            "substitutions": [m for m in mapped if m["kind"] == "substitution"],
            "policy": {"carbon_source": CARBON_SOURCE_UPTAKE,
                       "oxygen": OXYGEN_UPTAKE,
                       "other_organic": OTHER_ORGANIC_UPTAKE,
                       "inorganic": INORGANIC_UPTAKE,
                       "secretion": SECRETION,
                       "max_abs_bound": MAX_ABS_BOUND},
            "applied_bounds": applied}


def exchange_fingerprint(model) -> dict[str, tuple[float, float]]:
    """Every exchange bound, for proving two pipelines agree.

    The medium is applied inside each pipeline separately. That is two places
    to get it wrong, so the resulting bounds are compared rather than assumed
    equal.
    """
    return {r.id: (float(r.lower_bound), float(r.upper_bound))
            for r in model.reactions if len(r.metabolites) == 1}


#: kept for callers written against the old name
apply_to_cobra = apply_medium
