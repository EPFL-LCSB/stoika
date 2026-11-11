# src/stoika/thermo/microspecies.py
"""Microspecies Legendre transform: the eQuilibrator route to Δ_f G'°.

Why this module exists
----------------------
The historic STRATA transform picks one *reference species* out of a bare list
of pKa floats, then builds a binding polynomial over the same list::

    charge_A = -len([pKa for pKa in pKas if pKa < 9.0])

That is a faithful port of matTFA's ``calcDGspA.m`` and pyTFA's
``Metabolite._calculate_reference_state_properties``, and it works on the data
those tools were written for: SEED/GCM pKa lists are sparse — 0.600 entries
below pH 9 on average across ``data/thermo_legacy/thermo_data.thermodb``'s
18307 compounds — so "count the acidic dissociations" is usually right.

It cannot be made to work on eQuilibrator data. ``Compound.dissociation_constants``
is an **unlabelled list of floats** in which acidic and basic pKas are
indistinguishable, ChemAxon lists are far denser (2.318 below pH 9 on average
over iML1515's 1390 resolved compounds), and the assumption behind
``charge_A = -len(...)`` — that the fully protonated form is neutral — fails
outright. ``nad`` has 5 pKa below 9.0, so the rule assigns it charge −5; its
actual major species at pH 7 is the −1 anion.

eQuilibrator itself never reads ``dissociation_constants``. Across
``equilibrator_cache``, ``equilibrator_api`` and ``component_contribution`` the
field appears exactly twice — a docstring and a column declaration — and is
never consumed. The authoritative object is the **microspecies table**: one row
per protonation/magnesiation state, each carrying its own charge, proton count,
magnesium count and relative energy. This module implements the transform over
that table.

The mechanism
-------------
There is no reference species and no threshold. Every microspecies is
transformed on its own terms and the ensemble is summed smoothly::

    Δ_f G'°(pH, I, T, pMg) − Δ_f G°  =  −RT · ln Σ_s exp( −τ_s )

    τ_s = ddg_over_rt_s · (T₀/T)
          + [ n_H,s·RT·ln10·pH  +  n_Mg,s·(RT·ln10·pMg − Δ_f G°(Mg²⁺))
              −  DH(I,T)·(z_s² − n_H,s − 4·n_Mg,s) ] / RT

Note where the Debye-Hückel term sits: **inside** the per-species sum. The
historic path applied ``(z_A² − N_H(A))`` once, to the reference species only,
which is what leaves a residual boundary artefact even when the protonation
ladder is made self-consistent.

Ports, verbatim in structure, of:

* ``equilibrator_cache/models/compound.py::Compound.transform`` (log-sum-exp)
* ``equilibrator_cache/models/compound_microspecies.py::CompoundMicrospecies.transform``
* ``equilibrator_cache/thermodynamic_constants.py::_legendre_transform``
* ``equilibrator_cache/thermodynamic_constants.py::debye_hueckel``

Magnesium
---------
eQuilibrator's Legendre transform carries a magnesium term and its microspecies
tables carry Mg-bound rows (470 of iML1515's 1513 transformable compounds have
at least one). The term is therefore part of the mechanism, not an optional
extra: you cannot drop it without also dropping rows from the table, which
would be a different transform rather than the same one with a switch off.

What *is* a free choice is pMg. This module defaults to
:data:`DEFAULT_P_MG` = 10.0, which is eQuilibrator's own ``default_pMg`` and
means "free Mg²⁺ is negligible; do not model magnesium binding". Callers that
want magnesium modelled pass a physiological value (pMg ≈ 3 is ~1 mM free
Mg²⁺). On iML1515 the difference between pMg 10 and pMg 3 is *exactly* zero
for 1043 of 1513 transformable compounds — the ones with no Mg row at all —
exceeds 1 kJ/mol on 52, and reaches 11.1 on ``dttp``, 9.8 on ``ppi``, 4.5 on
``atp``. Real, and confined to polyphosphates.

What this removes, measured
---------------------------
Moving to this transform changes the **sign** of ΔG'° on 104 iML1515 reactions
(an earlier figure of 124 could not be reproduced under any counting rule; 104
is the set thermodynamically constrained in *both* arms, i.e. the only flips
that can reverse an active constraint).

**Screen on the bracket, not the sign.** A sign flip is neither necessary nor
sufficient for losing a direction. What forbids a direction is the DGSTD
interval ``[mean − 1.96σ, mean + 1.96σ]`` lying wholly one side of zero. 187
iML1515 reactions change that verdict between the two transforms; only 67 are
sign flips, and 37 of the 104 flips change no verdict at all.

Measured on ``data/media/e_coli/m9_glucose.json`` with
``close_initial_exchanges="all_exchanges"``, both arms built end to end from
their own thermo JSON (never patched) with ``_preserve_thermo_during_build``
set, and the DGSTD midpoints read back out of the *solved* Gurobi model:

- **The flips themselves remove nothing here** — of 104, 43 blocked before and
  41 after, **0 newly blocked**, 2 unblocked (``ALAALAD``, ``CGLYabcpp``).
- **The transform still removes feasible space.** Sweeping all 2712 reactions:
  blocked 1567 → 1591, **31 newly blocked**, 7 unblocked, 31 strictly narrower
  intervals. A strictly narrower interval is a proof — the before-arm maximiser
  is feasible before and infeasible after.
- **None of the 31 is a sign flip.** They are the entire C18:0 stearate module,
  and Gurobi's IIS names one cause every time: ``FACOAL180t2pp``, whose ΔG'°
  moves +115.013 → +125.761 — a **magnitude** shift of 0.72 σ with *no* sign
  change — pushing its concentration-corrected DG lower bound −3.374 → +7.374,
  across zero. Swapping only that reaction's before-arm window back into the
  after-arm MILP reopens 31 of 31.

**It is medium-dependent.** Under ``open_initial_exchanges="secretions_only"``
(the arrangement of another workflow) three flips *do* newly block — ``ASPCT``,
``DHORTS``, ``DHORD5``, the consecutive de novo pyrimidine segment — and
model-wide the count goes to 64. The survey medium's near-shut secretome hides
them by blocking those reactions in *both* arms. LB and the other survey media
are untested.

Removing space is expected from better data and is not by itself a defect; the
question is whether it is removed correctly. **Checked, and it is.** Every
metabolite of ``FACOAL180t2pp`` was compared against eQuilibrator's own
``standard_dg_formation`` plus ``Compound.transform`` at that metabolite's own
compartment conditions (cytosol pH 7.6, periplasm pH 7.0, I = 0.25 M, pMg 10):

    amp_c  −507.223304    atp_c  −2252.313029    coa_c   −1691.377907
    ppi_c  −1933.763258   stcoa_c  −208.707904   ocdca_p  +1182.707980

agreeing to a maximum of **4.5e-13 kJ/mol**. The reaction value is therefore
eQuilibrator's by construction, and the +10.75 kJ/mol shift is real chemistry
rather than transform error. Its composition is instructive: the CoA moiety
very nearly cancels (``coa_c`` −67.76 against ``stcoa_c`` +67.51, net −0.25),
which is the correlated cancellation doing exactly what it should, and the
residual comes from the adenylate/phosphate half — ``amp_c`` +12.85,
``atp_c`` −14.14, ``ppi_c`` +11.57. So the C18:0 module closing is a correct
consequence of better data, not a defect to work around.

Note also that FVA is a one-way test — a narrower axis projection proves loss,
but unchanged projections would not prove none, so these counts are a lower
bound.

Two retracted claims, for the record: an earlier version reported "46 blocked
before, 39 after, 7 unblocked" and that ``DHORTS`` alone drove growth from
0.28493 to zero. Both came from a harness that patched the old transform on
only for the duration of ``prepare_thermo_data()`` while
:meth:`~stoika.optim.problem_builder.ProblemBuilder.build_tfba_problem`
re-runs curation whenever ``_thermo_problem_dirty`` is set
(``problem_builder.py:211-218``). Four of the seven reactions that text named
move by < 0.05 kJ/mol and are not flips at all. The *diagnostic* offered with
that retraction — ``SDPDS`` at +80.00 versus an expected +13.73 — does not
itself hold up: +80.005 is the genuine pre-change value for ``SDPDS``, and
+13.73 is unreachable under either transform at pMg 10, 3 or 0. The remedy was
right even though that particular evidence was not. And the retracted text was
pointing at a real reaction: ``DHORTS`` does newly block, just under a
different exchange arrangement than the one it claimed to measure.

Gas constant
------------
:data:`EQ_R_KJ_PER_MOL_K` is eQuilibrator's ``R = 8.31e-3``, not CODATA's
``8.3144626…``. The stored ``ddg_over_rt`` values are dimensionless energies
*normalised by eQuilibrator's own RT*, and the Debye-Hückel α polynomial was
fitted alongside them. Substituting a different R into a formula whose inputs
are already expressed in units of theirs is not more accurate, it is
inconsistent. The legacy pKa-ladder path keeps
``stoika.thermo.units.R_GAS_KJ_PER_MOL_K``, because its inputs are plain
pKa values that carry no such normalisation.
"""

from __future__ import annotations

from dataclasses import dataclass
import logging
import math
from collections.abc import Iterable, Sequence
from typing import Any

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())


#: Schema version for the ``microspecies`` / ``microspecies_status`` fields and
#: the top-level ``microspecies_source`` provenance block. Bump when the
#: meaning of any of them changes.
MICROSPECIES_SCHEMA_VERSION: int = 1


# --- microspecies status vocabulary ------------------------------------------
#: A microspecies table was obtained and is stored.
MICROSPECIES_OK = "ok"
#: The compound resolved, but eQuilibrator has no microspecies for it — it was
#: never analysed by ChemAxon, so ``Compound.can_be_transformed()`` is False.
#: This is *not* the same as "not attempted": it says the authoritative source
#: has nothing, which is why such a metabolite falls back to the pKa ladder.
MICROSPECIES_ABSENT = "absent"
#: No eQuilibrator Compound resolved, so a table was never asked for.
MICROSPECIES_NOT_ATTEMPTED = "not_attempted"
#: The lookup itself could not run, or returned something unusable.
MICROSPECIES_UNAVAILABLE = "unavailable"


# --- transform-path vocabulary ------------------------------------------------
#: Δ_f G'° came from the microspecies log-sum-exp in this module.
PATH_MICROSPECIES = "microspecies"
#: Δ_f G'° came from the legacy reference-species + binding-polynomial ladder.
PATH_PKA_LADDER = "pka_ladder"
#: The metabolite is H⁺, whose Δ_f G'° is 0 by convention at any pH.
PATH_PROTON_CONVENTION = "proton_convention"
#: No transform ran: the input was missing, flagged, or out of range.
PATH_UNDEFINED = "undefined"


# --- physical constants, eQuilibrator's own values ----------------------------
#: eQuilibrator's gas constant (``equilibrator_cache.thermodynamic_constants.R``).
#: Deliberately not CODATA — see the module docstring.
EQ_R_KJ_PER_MOL_K: float = 8.31e-3

#: Temperature the stored ``ddg_over_rt`` values were computed at, in K.
REFERENCE_T_K: float = 298.15

#: Δ_f G°(Mg²⁺) and Δ_f H°(Mg²⁺) at 298.15 K, kJ/mol.
STANDARD_DG_FORMATION_MG_KJ: float = -455.3
STANDARD_DH_FORMATION_MG_KJ: float = -467.00

#: Extended Debye-Hückel α(T) polynomial coefficients, kJ/mol/M^0.5 per K^n.
DH_A1: float = 9.20483e-3
DH_A2: float = 1.284668e-5
DH_A3: float = 4.95199e-8
#: Extended Debye-Hückel B, 1/M^0.5.
DH_B: float = 1.6

#: ``-log10`` of the free Mg²⁺ concentration used when a caller does not say.
#: eQuilibrator's ``default_pMg``; means magnesium binding is not modelled.
DEFAULT_P_MG: float = 10.0

_LOG10: float = math.log(10.0)


@dataclass(frozen=True)
class Microspecies:
    """One protonation / magnesiation state of a compound.

    Mirrors ``equilibrator_cache.models.compound_microspecies.CompoundMicrospecies``.
    ``ddg_over_rt`` is this species' energy relative to the major one, in units
    of RT at :data:`REFERENCE_T_K`; the major species has ``ddg_over_rt == 0``.
    """

    charge: int
    num_protons: int
    num_magnesiums: int
    ddg_over_rt: float
    is_major: bool

    def as_dict(self) -> dict[str, Any]:
        """JSON-serialisable form, with the same key names as the attributes."""
        return {
            "charge": int(self.charge),
            "num_protons": int(self.num_protons),
            "num_magnesiums": int(self.num_magnesiums),
            "ddg_over_rt": float(self.ddg_over_rt),
            "is_major": bool(self.is_major),
        }


def encode_microspecies(compound: Any) -> tuple[list[dict[str, Any]] | None, str]:
    """Extract an eQuilibrator ``Compound``'s microspecies table for storage.

    Returns ``(rows_or_None, status)`` where ``status`` is one of
    :data:`MICROSPECIES_OK`, :data:`MICROSPECIES_ABSENT` or
    :data:`MICROSPECIES_UNAVAILABLE`. The three are kept distinguishable for
    the same reason the CC-vector statuses are: "eQuilibrator has nothing for
    this compound" and "we could not ask" are different facts, and only the
    first is a property of the data.
    """
    if compound is None:
        return None, MICROSPECIES_NOT_ATTEMPTED
    try:
        transformable = bool(compound.can_be_transformed())
    except Exception as exc:  # noqa: BLE001 — eQuilibrator raises broadly
        logger.debug(
            "can_be_transformed() failed for compound %s (%s)",
            getattr(compound, "id", "?"),
            exc.__class__.__name__,
        )
        return None, MICROSPECIES_UNAVAILABLE
    if not transformable:
        return None, MICROSPECIES_ABSENT

    rows: list[dict[str, Any]] = []
    try:
        for ms in compound.microspecies:
            ddg = ms.ddg_over_rt
            if ddg is None:
                # can_be_transformed() only checks that no *row* is None, not
                # that every row has an energy. A row without one cannot enter
                # the log-sum-exp, and silently dropping it would change the
                # ensemble, so the whole table is refused.
                logger.debug(
                    "compound %s has a microspecies with no ddg_over_rt; "
                    "table not stored.",
                    getattr(compound, "id", "?"),
                )
                return None, MICROSPECIES_UNAVAILABLE
            rows.append(
                Microspecies(
                    charge=int(ms.charge),
                    num_protons=int(ms.number_protons),
                    num_magnesiums=int(ms.number_magnesiums),
                    ddg_over_rt=float(ddg),
                    is_major=bool(ms.is_major),
                ).as_dict()
            )
    except (AttributeError, TypeError, ValueError) as exc:
        logger.debug(
            "could not read microspecies for compound %s (%s)",
            getattr(compound, "id", "?"),
            exc.__class__.__name__,
        )
        return None, MICROSPECIES_UNAVAILABLE
    if not rows:
        return None, MICROSPECIES_ABSENT
    return rows, MICROSPECIES_OK


def parse_microspecies(raw: Any) -> list[Microspecies] | None:
    """Decode a stored microspecies table, or return ``None`` if unusable.

    Returns ``None`` rather than raising: a metabolite whose table cannot be
    read must fall back to the pKa ladder, not abort the curation. The caller
    records which path ran, so the fallback is never silent.
    """
    if not raw:
        return None
    if not isinstance(raw, (list, tuple)):
        logger.warning("microspecies table is %s, not a list; ignoring.", type(raw).__name__)
        return None
    out: list[Microspecies] = []
    for row in raw:
        if not isinstance(row, dict):
            logger.warning("microspecies row is %s, not a dict; ignoring table.", type(row).__name__)
            return None
        try:
            ddg = row["ddg_over_rt"]
            if ddg is None:
                return None
            out.append(
                Microspecies(
                    charge=int(row["charge"]),
                    num_protons=int(row["num_protons"]),
                    num_magnesiums=int(row["num_magnesiums"]),
                    ddg_over_rt=float(ddg),
                    is_major=bool(row.get("is_major", False)),
                )
            )
        except (KeyError, TypeError, ValueError) as exc:
            logger.warning(
                "microspecies row %r is malformed (%s); ignoring table.",
                row,
                exc.__class__.__name__,
            )
            return None
    return out or None


def debye_hueckel_kj(ionic_strength_m: float, temperature_k: float) -> float:
    """Extended Debye-Hückel coefficient in kJ/mol.

    Port of ``equilibrator_cache.thermodynamic_constants.debye_hueckel``, which
    takes ``sqrt(I)``; this takes ``I`` so callers cannot pass the wrong one.
    Returns 0 at zero ionic strength.
    """
    if ionic_strength_m <= 0.0:
        return 0.0
    sqrt_i = math.sqrt(ionic_strength_m)
    alpha = (
        DH_A1 * temperature_k
        - DH_A2 * temperature_k**2
        + DH_A3 * temperature_k**3
    )
    return alpha / (1.0 / sqrt_i + DH_B)


def legendre_transform_over_rt(
    *,
    p_h: float,
    p_mg: float,
    ionic_strength_m: float,
    temperature_k: float,
    charge: float,
    num_protons: float,
    num_magnesiums: float,
) -> float:
    """Per-microspecies Legendre transform, in units of RT.

    Port of ``equilibrator_cache.thermodynamic_constants._legendre_transform``.
    The Debye-Hückel term uses ``(z² − n_H − 4·n_Mg)`` for **this** species,
    which is the correction the historic path applies to the reference species
    only.
    """
    rt = EQ_R_KJ_PER_MOL_K * temperature_k
    proton_term = num_protons * rt * _LOG10 * p_h
    dg_mg = (temperature_k / REFERENCE_T_K) * STANDARD_DG_FORMATION_MG_KJ + (
        1.0 - temperature_k / REFERENCE_T_K
    ) * STANDARD_DH_FORMATION_MG_KJ
    magnesium_term = num_magnesiums * (rt * _LOG10 * p_mg - dg_mg)

    if ionic_strength_m > 0:
        dh = debye_hueckel_kj(ionic_strength_m, temperature_k)
        is_term = dh * (charge**2 - num_protons - 4 * num_magnesiums)
    else:
        is_term = 0.0

    return (proton_term + magnesium_term - is_term) / rt


def _species_transform_over_rt(
    species: Microspecies,
    *,
    p_h: float,
    p_mg: float,
    ionic_strength_m: float,
    temperature_k: float,
) -> float:
    """``CompoundMicrospecies.transform``: ddg (rescaled for T) + Legendre."""
    ddg_over_rt = species.ddg_over_rt * REFERENCE_T_K / temperature_k
    return ddg_over_rt + legendre_transform_over_rt(
        p_h=p_h,
        p_mg=p_mg,
        ionic_strength_m=ionic_strength_m,
        temperature_k=temperature_k,
        charge=species.charge,
        num_protons=species.num_protons,
        num_magnesiums=species.num_magnesiums,
    )


def transform_kj(
    species: Sequence[Microspecies],
    *,
    p_h: float,
    ionic_strength_m: float,
    temperature_k: float,
    p_mg: float = DEFAULT_P_MG,
) -> float:
    """The additive Δ_f G'° − Δ_f G° offset for a compound, in kJ/mol.

    ``Δ_f G'°(pH, I, T, pMg) = Δ_f G° + transform_kj(...)``, where ``Δ_f G°`` is
    the untransformed formation energy of the **major microspecies at pH 7**
    (eQuilibrator's ``standard_dgf``, stored as ``deltaGf_std``).

    Port of ``Compound.transform``. The log-sum-exp is what keeps this stable:
    ``ddg_over_rt`` spans tens of RT across a table, so summing the exponentials
    directly overflows.
    """
    if not species:
        msg = "transform_kj requires at least one microspecies"
        raise ValueError(msg)
    terms = [
        -_species_transform_over_rt(
            s,
            p_h=p_h,
            p_mg=p_mg,
            ionic_strength_m=ionic_strength_m,
            temperature_k=temperature_k,
        )
        for s in species
    ]
    ceiling = max(terms)
    log_sum = ceiling + math.log(sum(math.exp(t - ceiling) for t in terms))
    return -EQ_R_KJ_PER_MOL_K * temperature_k * log_sum


def ensemble_composition(
    species: Sequence[Microspecies],
    *,
    p_h: float,
    ionic_strength_m: float,
    temperature_k: float,
    p_mg: float = DEFAULT_P_MG,
) -> tuple[float, float]:
    """Boltzmann-weighted ``(mean charge, mean proton count)`` of the ensemble.

    This is the *physical* average charge of the species mixture at these
    conditions. It is reported for diagnosis and is deliberately not what the
    membrane-potential term consumes — see ``thermo/transport.py``, where the
    curated ``met.charge`` is used instead, matching matTFA and pyTFA.
    """
    if not species:
        msg = "ensemble_composition requires at least one microspecies"
        raise ValueError(msg)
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
    weights = [math.exp(e - ceiling) for e in exponents]
    total = sum(weights)
    mean_charge = sum(
        w * s.charge for w, s in zip(weights, species, strict=True)
    ) / total
    mean_protons = sum(
        w * s.num_protons for w, s in zip(weights, species, strict=True)
    ) / total
    return mean_charge, mean_protons


def major_species(species: Sequence[Microspecies]) -> Microspecies | None:
    """The row flagged ``is_major``, or ``None`` if no row is.

    This is the state ``deltaGf_std`` is quoted for, so it is the reference the
    stored formation energy is anchored on.
    """
    for s in species:
        if s.is_major:
            return s
    return None


def source_provenance(
    status_counts: dict[str, int] | Any,
    *,
    p_mg_build: float | None = None,
) -> dict[str, Any]:
    """The ``microspecies_source`` block written alongside the tables.

    Recorded so a reader can tell what the stored rows mean and which transform
    they are meant to feed, without having to infer it from the values.
    """
    return {
        "schema_version": MICROSPECIES_SCHEMA_VERSION,
        "source": "equilibrator_cache compound_microspecies",
        "transform": (
            "dGf'° = dGf° - R·T·ln Σ_s exp(-(ddg_over_rt_s·T0/T + "
            "legendre_s/RT)); see stoika.thermo.microspecies"
        ),
        "reference_temperature_k": REFERENCE_T_K,
        "gas_constant_kj_per_mol_k": EQ_R_KJ_PER_MOL_K,
        "default_p_mg": DEFAULT_P_MG,
        "p_mg_at_build": p_mg_build,
        "status_counts": dict(status_counts),
        "note": (
            "Per-metabolite 'microspecies' rows carry (charge, num_protons, "
            "num_magnesiums, ddg_over_rt, is_major). 'deltaGf_std' is the "
            "untransformed formation energy of the row with is_major=True. "
            "pH, ionic strength, temperature and pMg are supplied at transform "
            "time by the model, not by this block; 'p_mg_at_build' only records "
            "what the builder was told and does not constrain the transform."
        ),
    }


def status_summary(statuses: Iterable[str]) -> dict[str, int]:
    """Count microspecies statuses, for logging and provenance."""
    counts: dict[str, int] = {}
    for s in statuses:
        counts[s] = counts.get(s, 0) + 1
    return counts
