# src/stoika/thermo/transform_uncertainty.py
"""How much of Δ_f G'° is uncertain because the *transform* is uncertain.

Why this module exists
----------------------
Component Contribution predicts Δ_f G° of a compound's major microspecies at
pH 7 and reports a covariance for it. stoika then applies the Legendre /
Debye-Hückel transform to reach Δ_f G'° at the compartment's pH and ionic
strength. That second step has its own error — the microspecies energies come
from predicted pKa values — and Component Contribution's covariance says
nothing about it.

Phase 1 stood in for that gap with a flat per-reaction σ floor of ``RMSE_rc`` =
2.932 kJ/mol. Two things are wrong with a flat floor:

1. It is **independent per reaction**. That is the same modelling error as the
   independent ±1.96σ DGSTD boxes: a closed loop can manufacture
   ``2 · k · Σ_j |n_j| · floor`` kJ/mol of driving force out of it, because
   nothing says the floor term of SUCDi and the floor term of FRD7 are the same
   number. They are: the transform residual of *succinate* is one quantity
   wherever succinate appears.
2. It is **untargeted**. It binds on 1265 of 1924 iML1515 reactions and 80 of
   95 on ``e_coli_core``, widening well-characterised reactions, while the
   transform's actual residual is concentrated on the polyprotic species whose
   pKa sits near physiological pH.

What is derived here
--------------------
The transform is a log-sum-exp over the microspecies ensemble
(:mod:`stoika.thermo.microspecies`). Its only uncertain inputs are the
relative microspecies energies, which are ``ln(10) · pKa`` sums. So::

    d(Δ_f G'°) / d(pKa_j) = RT · ln(10) · (F_j - [j <= m*])

where ``F_j`` is the Boltzmann weight of every microspecies at or below
protonation level ``j``, and ``m*`` is the level of the **major** species —
the one Δ_f G° is quoted for. The bracket is what makes the sensitivity vanish
at the conditions the data was measured at: when the ensemble is the major
species, ``F_j`` equals the indicator and a pKa error moves nothing. It grows
to ``RT ln(10) ≈ 5.7`` kJ/mol per pH unit of pKa error exactly where a
protonation step is half-complete, which is where a transform error is real.

Multiplying by an assumed pKa uncertainty gives a kJ/mol weight per
(species, protonation step). Each such pair becomes one **shared** column of
the uncertainty basis, so:

* the same species in two reactions moves together, and cancels when it appears
  on both sides;
* the same species in two compartments shares the column but carries *different*
  weights (different pH), so a transport reaction keeps a real transform
  uncertainty while an intra-compartment cancellation is exact;
* a closed loop cancels exactly, because the column entry of a reaction is a
  stoichiometric sum of per-metabolite weights.

The one assumed number
----------------------
:data:`DEFAULT_PKA_SIGMA` — the standard deviation of a predicted pKa, in pH
units. Everything else in this module is computed from the stored microspecies
table and the compartment's conditions. eQuilibrator's microspecies tables come
from a cheminformatics pKa predictor, whose error on diverse small molecules is
of order half a pH unit; 0.5 is that order of magnitude, not a measurement of
it. It is a module constant so the assumption is visible and swappable, and the
value that was used is recorded in the basis provenance.
"""

from __future__ import annotations

import logging
import math
from typing import Any

from .microspecies import (
    EQ_R_KJ_PER_MOL_K,
    Microspecies,
    _species_transform_over_rt,
    major_species,
)

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


#: Assumed standard deviation of a predicted pKa, in pH units. See the module
#: docstring — this is the single assumed scale behind the derived transform
#: uncertainty, and the only thing here that is not computed from stored data.
DEFAULT_PKA_SIGMA: float = 0.5

#: Weights below this (kJ/mol) are dropped: they are numerically zero columns
#: and keeping them only widens the basis.
WEIGHT_TOL_KJ: float = 1e-9

_LOG10: float = math.log(10.0)


def _level_weights(
    species: list[Microspecies],
    *,
    p_h: float,
    ionic_strength_m: float,
    temperature_k: float,
    p_mg: float,
) -> tuple[list[int], list[float], int]:
    """Boltzmann weight per distinct proton count, ordered most-protonated first.

    Returns ``(proton_counts, weights, major_level)``. Magnesiated species are
    folded into the proton level they belong to: at the default pMg of 10
    magnesium binding is not modelled and their weight is negligible, and where
    it is not, an Mg binding constant is uncertain for the same reason a pKa is.
    """
    exponents = [
        -_species_transform_over_rt(
            s,
            p_h=p_h,
            p_mg=p_mg,
            ionic_strength_m=ionic_strength_m,
            temperature_k=temperature_k,
        )
        for s in species
    ]
    ceiling = max(exponents)
    raw = [math.exp(e - ceiling) for e in exponents]
    total = sum(raw)
    if total <= 0:
        return [], [], -1

    by_level: dict[int, float] = {}
    for s, w in zip(species, raw, strict=True):
        by_level[int(s.num_protons)] = by_level.get(int(s.num_protons), 0.0) + w / total

    counts = sorted(by_level, reverse=True)  # most protonated first
    weights = [by_level[n] for n in counts]

    major = major_species(species)
    major_level = -1
    if major is not None and int(major.num_protons) in counts:
        major_level = counts.index(int(major.num_protons))
    return counts, weights, major_level


def microspecies_step_sensitivities(
    species: list[Microspecies],
    *,
    p_h: float,
    ionic_strength_m: float,
    temperature_k: float,
    p_mg: float,
    pka_sigma: float = DEFAULT_PKA_SIGMA,
) -> dict[int, float]:
    """``{step_index: (d Δ_f G'° / d pKa) · pka_sigma}`` in kJ/mol, **signed**.

    ``step_index`` counts deprotonations from the most-protonated microspecies:
    step 1 is level 0 → level 1, and so on. Indices are properties of the
    compound's own table, so the same compound in two compartments produces the
    same index set with different weights — which is exactly what lets the two
    share a basis column.

    The sign is kept because the entries of one column are summed
    stoichiometrically across a reaction, and a sign flip would turn a
    cancellation into a doubling. (In practice the sign is fixed per
    (compound, step) — it is set by whether the major species is already past
    the step — so it is constant down a column, but nothing here relies on
    that.)

    A step spanning ``dn`` protons is treated as ``dn`` independent pKa values
    and scaled by ``sqrt(dn)``; eQuilibrator's tables are normally consecutive
    so ``dn`` is 1.
    """
    counts, weights, major_level = _level_weights(
        species,
        p_h=p_h,
        ionic_strength_m=ionic_strength_m,
        temperature_k=temperature_k,
        p_mg=p_mg,
    )
    if len(counts) < 2 or major_level < 0:
        # One protonation level, or no major species to anchor Δ_f G° on:
        # nothing about the transform depends on a pKa.
        return {}

    rt_ln10 = EQ_R_KJ_PER_MOL_K * temperature_k * _LOG10
    out: dict[int, float] = {}
    for j in range(1, len(counts)):
        # F_j: weight of everything at or below level j (i.e. deprotonated past
        # step j). The indicator is 1 when the major species is also past it.
        f_j = sum(weights[j:])
        indicator = 1.0 if j <= major_level else 0.0
        dn = max(1, counts[j - 1] - counts[j])
        weight = rt_ln10 * (f_j - indicator) * math.sqrt(dn) * float(pka_sigma)
        if abs(weight) > WEIGHT_TOL_KJ:
            out[j] = weight
    return out


#: Sensitivities were computed from the stored microspecies table.
TRANSFORM_UNC_DERIVED = "derived"
#: No usable microspecies table — the metabolite went down the pKa-ladder path
#: or carries no protonation data. No transform column is emitted, so this
#: metabolite's transform residual is invisible to the basis. Counted, not
#: silently zero.
TRANSFORM_UNC_NO_TABLE = "no_table"
#: A table exists but has a single protonation level, so the transform carries
#: no pKa dependence at all. Not a gap.
TRANSFORM_UNC_FLAT = "flat"
#: H⁺: Δ_f G'°(H⁺) ≡ 0 at every pH by convention, so it has no transform and no
#: transform error, for the same reason it has no Component-Contribution vector.
TRANSFORM_UNC_PROTON = "proton_convention"


def sensitivities_from_species(
    species: list[Microspecies] | None,
    *,
    p_h: float,
    ionic_strength_m: float,
    temperature_k: float,
    p_mg: float,
    pka_sigma: float = DEFAULT_PKA_SIGMA,
) -> tuple[dict[int, float], str]:
    """Per-step transform sensitivities for one metabolite, plus a status."""
    if not species:
        return {}, TRANSFORM_UNC_NO_TABLE
    try:
        steps = microspecies_step_sensitivities(
            species,
            p_h=p_h,
            ionic_strength_m=ionic_strength_m,
            temperature_k=temperature_k,
            p_mg=p_mg,
            pka_sigma=pka_sigma,
        )
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        logger.debug(
            "transform sensitivity failed (%s); reporting no table",
            exc.__class__.__name__,
        )
        return {}, TRANSFORM_UNC_NO_TABLE
    if not steps:
        return {}, TRANSFORM_UNC_FLAT
    return steps, TRANSFORM_UNC_DERIVED


def species_key(met: Any) -> str:
    """The identity a transform column is keyed by: the metabolite id, decompartmented.

    Two compartments of the same species must share a column — the pKa behind
    both is one number — while two different species must not. Stripping a
    trailing ``_<compartment>`` is the BiGG convention and is a no-change for
    ids that do not carry one. Deliberately *not* keyed by the eQuilibrator
    compound: two model metabolites that happen to map to the same compound
    would then be merged, which invents a cancellation the model never stated.
    """
    met_id = str(getattr(met, "id", "") or "")
    comp = getattr(met, "compartment", None)
    if comp and met_id.endswith(f"_{comp}"):
        return met_id[: -(len(comp) + 1)]
    return met_id
