# src/stoika/thermo/calculations.py
"""
Canonical thermodynamic curation calculations for stoika.

Implements the Debye-Hückel transformation and pseudoisomer binding-polynomial
machinery described in:

    Weilandt, Masid & Hatzimanikatis. "Thermodynamics of Metabolic Pathways"
    (book chapter; loaded into the repo at
    docs/legacy_comparison/MEbook_with_thermo_chapter.md).

Single canonical path — the historic dual "replication" / "corrected" modes
were unified on 2026-05-12; see docs/legacy_comparison/thermo_audit_v1.md for
the audit that motivated the consolidation.

Reaction-level transport corrections are added on top by
``calculate_dg_prime_o_reaction``. Both are **linear functionals of the
stoichiometric column**, and that is the whole design::

    Δ_r G'° = Σ_i ν_i · Φ_i ,
    Φ_i = Δ_f G'°_i(pH_c(i), I_c(i))  +  z_i · F · ψ_c(i)  −  R T ln(10) · h_i · pH_c(i)

with ``z_i`` the model's charge, ``h_i`` the model's own formula hydrogen count
and ``c(i)`` the metabolite's compartment. ``Φ`` depends on the
metabolite-in-its-compartment and on nothing else, so for any ``n`` with
``S n = 0``::

    Σ_r n_r Δ_r G'°_r = Σ_i Φ_i (S n)_i = 0

identically — path independence is a property of the *form*, not something to
be tested and tolerated. The two transport terms are the second and third
pieces of ``Φ``:

* ``F · Σ_i ν_i z_i ψ_c(i)`` — electrical work. Reference-invariant only when
  ``Σ_i ν_i z_i = 0``, because ψ has an arbitrary zero; hence the charge-balance
  **refusal** in ``_charge_balance_refusal``. If the model does not conserve
  charge in a reaction, that reaction has no single Δ_r G'° — it has one per
  choice of where ψ's zero was put — and it is refused, exactly as an
  H-unbalanced reaction is.
* ``− R T ln(10) · Σ_i ν_i h_i pH_c(i)`` — the proton bath term. pH has **no**
  arbitrary zero (``μ_H⁺ = R T ln a_H⁺`` under Δ_f G(H⁺) ≡ 0), so this half needs
  no reference-invariance guard: it is an absolute sum, with no reference pH, no
  reference compartment and no identity pairing. What it needs instead is a
  *validity* guard — if ``Σ_i ν_i h_i ≠ 0`` the reaction is not H-balanced in its
  own model and its Δ_r G'° is undefined for reasons that have nothing to do
  with this term.

The two guards are now symmetric, and the symmetry is what does the work: it is
what makes ``Δ_r G'° = Σ_i ν_i Φ_i`` an identity on the **whole** live set
rather than on the charge-balanced part of it. Before 2026-08-09 the electrical
half had no refusal, so a charge-unbalanced *single-compartment* reaction took
``_membrane_potential_work_kj``'s ``len(comps) < 2`` early exit, received 0.0,
and disagreed with the Φ form by ``F ψ_c Σ_i ν_i z_i`` — a cycle through it did
not telescope. Measured live: yeast9 8 reactions, iJN1462 6, e_coli_core 1
(its biomass pseudo-reaction, at Σ ν z = +21.96 and σ = 226 kJ/mol), iJO1366 0,
Recon3D 148.

Why the proton bath term is needed at all: ``calculate_transformed_dgf_metabolite``
transforms each metabolite at *its own compartment's* pH, so every Δ_f G'° carries
the proton chemical potential of that compartment's bath. Biotin's 15 covalent
hydrogens put +51.34 kJ/mol on ``BTNt2ipp`` from nothing but the 0.6 pH unit step
between periplasm and cytosol. On an intra-compartment reaction the term is
``− R T ln(10) · pH · Σ_i ν_i h_i`` = **exactly zero by the model's own hydrogen
mass balance**, so the safety property is proved from mass balance rather than
bought with a reference subtraction.

``R`` here is :data:`LEGENDRE_BATH_R_KJ_PER_MOL_K` — one constant for every
metabolite, and eQuilibrator's rather than CODATA's, because that is the ``R``
already inside every Δ_f G'° this term re-frames. Both halves of that choice are
forced, and the constant's own docstring records what each costs when it is
made the other way: a per-metabolite ``R`` breaks the intra-compartment zero,
and CODATA's ``R`` leaves 0.0031 kJ/mol per hydrogen per pH unit on a *pure
translocation*, whose correlated σ is exactly 0.0 — so the residue is not a
rounding error, it is a hard directional pin. On iML1515 that pin, worth 3.7
milli-kJ/mol on ``H2Otpp``, cost half the raw TFBA growth.
"""

import contextlib
import contextvars
import logging
import math
import os
import re
from collections.abc import Iterator
from typing import Any

# Pint import
try:
    import pint

    ureg = pint.UnitRegistry()
    Q_raw = ureg.Quantity
    _PINT_UNIT_ALIASES = {"kj/mol": "kJ/mol"}

    #: Resolved pint Unit objects, keyed by the string that produced them.
    #: Handing pint a STRING makes it re-parse and re-resolve that string on
    #: every call. `prepare_thermo_data` calls this factory 40,325 times on
    #: iJO1366 -- almost always with one of a handful of literals like
    #: "kJ/mol" -- and that was 6.07 s of a 10.4 s phase, 59 % of it, spent
    #: parsing the same few strings tens of thousands of times. A resolved Unit
    #: skips the parser entirely.
    _PINT_UNIT_CACHE: dict[str, Any] = {}

    def _resolved_unit(units: str) -> Any:
        unit = _PINT_UNIT_CACHE.get(units)
        if unit is None:
            unit = ureg.Unit(_PINT_UNIT_ALIASES.get(units, units))
            _PINT_UNIT_CACHE[units] = unit
        return unit

    def Q_(value: Any, units: Any | None = None) -> Any:
        """Pint Quantity factory that tolerates stoika's lowercased unit strings.

        The codebase stores ``thermo_db_units`` as a lowercased string (e.g.
        ``"kj/mol"``); pint requires the canonical ``"kJ/mol"``. Map any known
        lowercase alias to its canonical form before delegating to pint.

        Unit strings are resolved once and cached; the resulting Quantity is
        identical either way, pint simply does not re-parse the string.
        """
        if units is None:
            return Q_raw(value)
        if isinstance(units, str):
            return Q_raw(value, _resolved_unit(units))
        return Q_raw(value, units)

    PINT_AVAILABLE = True
except ImportError:
    ureg = None
    Q_ = None  # type: ignore
    PINT_AVAILABLE = False

    # Basic fallback if pint is not available
    class Q_fallback:  # type: ignore
        def __init__(self, value, unit_str=None):
            self.magnitude = value
            self.units = unit_str if unit_str else "dimensionless"

        def __str__(self):
            return f"{self.magnitude} {self.units}"

        def to(self, target_unit_str_or_quant):
            target_unit_str = (
                target_unit_str_or_quant.units
                if isinstance(target_unit_str_or_quant, Q_fallback)
                else target_unit_str_or_quant
            )
            if self.units == "kcal/mol" and target_unit_str == "kJ/mol":
                return Q_fallback(self.magnitude * JOULES_PER_CAL, "kJ/mol")
            if self.units == "kJ/mol" and target_unit_str == "kcal/mol":
                return Q_fallback(self.magnitude / JOULES_PER_CAL, "kcal/mol")
            if self.units == target_unit_str:
                return self
            msg = f"Pint fallback conversion from {self.units} to {target_unit_str} not implemented."
            raise NotImplementedError(msg)

        @property
        def m(self):
            return self.magnitude

        def __add__(self, other):
            if isinstance(other, Q_fallback) and self.units == other.units:
                return Q_fallback(self.magnitude + other.magnitude, self.units)
            if isinstance(other, (int, float)) and self.units is not None:
                return Q_fallback(self.magnitude + other, self.units)
            msg = f"Unsupported addition for Q_fallback: {type(self)} ({self.units}) and {type(other)} ({getattr(other, 'units', None)})"
            raise TypeError(msg)

        def __radd__(self, other):
            return self.__add__(other)

        def __sub__(self, other):
            if isinstance(other, Q_fallback) and self.units == other.units:
                return Q_fallback(self.magnitude - other.magnitude, self.units)
            if isinstance(other, (int, float)) and self.units is not None:
                return Q_fallback(self.magnitude - other, self.units)
            msg = f"Unsupported subtraction for Q_fallback: {type(self)} ({self.units}) and {type(other)} ({getattr(other, 'units', None)})"
            raise TypeError(msg)

        def __mul__(self, other):
            if isinstance(other, (int, float)):
                return Q_fallback(self.magnitude * other, self.units)
            msg = f"Unsupported multiplication for Q_fallback: {type(self)} and {type(other)}"
            raise TypeError(msg)

        def __rmul__(self, other):
            return self.__mul__(other)

        def __truediv__(self, other):
            if isinstance(other, (int, float)) and other != 0:
                return Q_fallback(self.magnitude / other, self.units)
            msg = f"Unsupported division for Q_fallback: {type(self)} and {type(other)}"
            raise TypeError(msg)

        def __pow__(self, power):
            if isinstance(power, (int, float)) and power == 2:
                new_mag = self.magnitude**2
                new_units = (
                    f"({self.units})^2" if self.units else None
                )
                if self.units == "kJ/mol":
                    new_units = "kJ^2/mol^2"
                elif self.units == "kcal/mol":
                    new_units = "kcal^2/mol^2"
                return Q_fallback(new_mag, new_units)
            msg = (
                f"Unsupported power operation for Q_fallback: {self.units} and {power}"
            )
            raise TypeError(msg)

        def __lt__(self, other):
            if isinstance(other, Q_fallback) and self.units == other.units:
                return self.magnitude < other.magnitude
            if isinstance(other, (int, float)) and self.units is not None:
                return self.magnitude < other
            msg = (
                f"Unsupported comparison for Q_fallback: {type(self)} and {type(other)}"
            )
            raise TypeError(msg)

        def __gt__(self, other):
            if isinstance(other, Q_fallback) and self.units == other.units:
                return self.magnitude > other.magnitude
            if isinstance(other, (int, float)) and self.units is not None:
                return self.magnitude > other
            msg = (
                f"Unsupported comparison for Q_fallback: {type(self)} and {type(other)}"
            )
            raise TypeError(msg)

    if not PINT_AVAILABLE:
        Q_ = Q_fallback  # type: ignore


from stoika.core.reaction import StoikaReaction
from stoika.utils.exceptions import ThermodynamicDataError
from stoika.utils.numerics import BIGM_DG, EPSILON

from .cc_basis import (
    COVERAGE_ABSENT,
    COVERAGE_COMPLETE,
    COVERAGE_INCOMPLETE,
    DEFAULT_RMSE_INF_KJ,
    VECTOR_NOT_ATTEMPTED,
    accumulate_sparse,
)
from .data import MetaboliteThermoData
from .microspecies import (
    DEFAULT_P_MG,
    EQ_R_KJ_PER_MOL_K,
    PATH_MICROSPECIES,
    PATH_PKA_LADDER,
    PATH_PROTON_CONVENTION,
    PATH_UNDEFINED,
    ensemble_composition,
    major_species,
    parse_microspecies,
    transform_kj,
)
from .transform_uncertainty import (
    DEFAULT_PKA_SIGMA,
    TRANSFORM_UNC_NO_TABLE,
    TRANSFORM_UNC_PROTON,
    sensitivities_from_species,
    species_key,
)
from .transport import (
    CPD_PROTON_SEED_ID as _TRANSPORT_CPD_PROTON_SEED_ID,
    CPD_WATER_SEED_ID,
    find_transported_mets,
)
from .units import (
    DEBYE_HUCKEL_B_PARAM,
    FARADAY_KJ_PER_VOLT_MOL,
    JOULES_PER_CAL,
    R_GAS_KJ_PER_MOL_K,
    STANDARD_LN10,
)

logger = logging.getLogger(__name__)
if not logger.hasHandlers():
    logger.addHandler(logging.NullHandler())

CPD_PROTON_SEED_ID = "cpd00067"
CPD_WATER_SEED_ID = "cpd00001"

# pH-filter window for considering pKa values "physiologically relevant"
MIN_PH_FILTER = 3.0
MAX_PH_FILTER = 9.0
DEBYE_HUCKEL_B = DEBYE_HUCKEL_B_PARAM

# Alberty's A_gamma (for natural log) * ln(10) — A_log10 * ln(10) at 298.15 K
# A_log10 ≈ 0.51, so A_log10 * ln(10) ≈ 0.51 * 2.3026 ≈ 1.17582.
DEBYE_HUCKEL_A_FACTOR_LN10 = 1.17582

# RT(298.15 K, kJ/mol) * A_log10(298.15 K) * ln(10) — pre-multiplied so the
# ionic-strength term reduces to (factor * (z² − N_H) * √I / (1 + B√I)).
DGSP_IONIC_FACTOR_KJ = 2.91482

VERY_LARGE_DG_THRESHOLD_KJ_MAG = 3.8e7
VERY_LARGE_DG_THRESHOLD_KCAL_MAG = VERY_LARGE_DG_THRESHOLD_KJ_MAG / JOULES_PER_CAL

SMALL_NUMBER_THRESHOLD = 1e-100
LARGE_NUMBER_THRESHOLD = 1e30

#: ``met.thermo`` key carrying ``d(Δ_f G'°)/d(pH)`` in kJ/mol per pH unit — the
#: linear Legendre proton term the transform that ran *actually applied*, at
#: that transform's own ``R``. The microspecies path uses eQuilibrator's
#: ``R = 8.31e-3`` and the pKa ladder uses CODATA's ``8.31446e-3``; the two
#: differ by 0.003 kJ/mol in ``RT·ln(10)``, which is 0.028 kJ/mol on a
#: 15-hydrogen compound across a 0.6 pH step — small, but larger than the
#: correlated σ of a pure translocation. Storing the slope the transform used
#: makes it impossible for the reaction layer to subtract a term the metabolite
#: layer never added. ``None`` means no transform ran (undefined thermo).
#:
#: Audit data only since 2026-08-09. The ΔpH transport term no longer reads it:
#: it uses one gas constant for every metabolite
#: (:data:`LEGENDRE_BATH_R_KJ_PER_MOL_K`, eQuilibrator's) and the model's own
#: formula hydrogen count, because those are what make the term a linear
#: functional of the stoichiometric column (see the module docstring). The
#: stored slope is
#: still the honest record of what each transform applied, and
#: :func:`audit_pseudoisomer_consistency` is where a disagreement now surfaces.
LEGENDRE_PH_SLOPE_KEY = "legendre_ph_slope_kj"

#: The gas constant the proton-bath transport term uses, for **every**
#: metabolite. One constant is forced: with a per-metabolite ``R`` the
#: intra-compartment sum ``− pH · T ln(10) · Σ ν_i h_i R_i`` no longer vanishes,
#: so exact-zero on single-compartment reactions and path independence around
#: closed cycles become mutually exclusive.
#:
#: It has to be **eQuilibrator's** ``R``, not CODATA's, because that is the one
#: already inside every Δ_f G'° the term is re-framing
#: (``microspecies.legendre_transform_over_rt``). Mixing the two leaves
#: ``h · (R_CODATA − R_eq) · T · ln(10) · ΔpH`` = 0.0031 kJ/mol per hydrogen per
#: pH unit on a *pure translocation*, and a pure translocation has correlated
#: σ = 0.0 **exactly** — its Component-Contribution vector cancels term by term
#: — so its DGSTD bracket is a point and three milli-kJ/mol pins the direction
#: absolutely. Measured on iML1515 with CODATA here: ``H2Otpp`` went from
#: −1.8e-15 to −0.0036764 kJ/mol at σ = 0, pinning water transport across the
#: periplasmic membrane one way, and raw TFBA growth fell from the FBA maximum
#: 3.0525 to 1.5371 h⁻¹ with ``m9_closed`` becoming unresolvable. One reaction,
#: 3.7 milli-kJ/mol, half the growth.
#:
#: The residual is therefore charged where it belongs — inside
#: :data:`~stoika.thermo.microspecies.EQ_R_KJ_PER_MOL_K`, which is
#: deliberately eQuilibrator's truncated 8.31e-3 for bit-parity with
#: ``standard_dgf_prime``. Unifying that with CODATA would make this term's
#: choice moot and is the cleaner end state; it is a data decision with its own
#: blast radius (every Δ_f G'° moves by ``n·0.0031·pH`` kJ/mol) and is not taken
#: here.
#:
#: The one case this leaves imperfect is a model whose metabolites took the pKa
#: ladder, which applies CODATA's ``R``: those carry the 0.0031 kJ/mol per
#: hydrogen per pH unit instead. No shipped model has one — the transform-path
#: survey on all seven is 100 % ``microspecies`` — and ``_check_pka_ladder_route``
#: already treats an undeclared ladder as a finding.
LEGENDRE_BATH_R_KJ_PER_MOL_K = EQ_R_KJ_PER_MOL_K

#: ``met.thermo`` key set by :func:`audit_pseudoisomer_consistency` when the
#: model's ``(formula, charge)`` and the curated ``(nH_transformed,
#: charge_transformed)`` do not describe the same pseudoisomer group **and** the
#: hydrogen count is implicated. Absent means the two agree, that only one of
#: them was available, or that the disagreement is entirely in the charge.
PSEUDOISOMER_MISMATCH_KEY = "pseudoisomer_h_mismatch"

#: The hydrogen count is implicated: ``h_formula != nH_transformed``, so the
#: model and the curated data do not even agree on how many hydrogens this
#: species carries. The proton-bath term refuses such a metabolite.
MISMATCH_HYDROGEN = "hydrogen"

#: ``h_formula == nH_transformed`` and only ``charge`` differs. The hydrogen
#: count is corroborated, so the proton-bath term keeps using it; what is wrong
#: is the model's ``charge``, which is :func:`audit_charge_annotation`'s
#: subject and reaches Δ_r G'° only through the electrical work.
MISMATCH_CHARGE_ONLY = "charge_only"

# Default base units for internal calculations
ENERGY_UNIT = "kJ/mol"
GAS_CONSTANT_VAL = (
    Q_(R_GAS_KJ_PER_MOL_K, "kJ/mol/K") if PINT_AVAILABLE else R_GAS_KJ_PER_MOL_K
)
TEMPERATURE_UNIT_STR = "K"


# --- Helper Functions ---
def _calc_dg_sp_a_properties(
    dg0_f_val: Any,
    charge_reference: int,
    num_protons_reference: int,
    pkas: list[float],
    met_id: str,
    current_rt_val: Any,
    min_ph_filter: float = MIN_PH_FILTER,
    max_ph_filter: float = MAX_PH_FILTER,
    debug_prefix: str = "",
) -> tuple[Any, float, float]:
    rt_val = current_rt_val
    if met_id == CPD_PROTON_SEED_ID:
        return dg0_f_val, float(charge_reference), float(num_protons_reference)

    # Two different pKa lists, on purpose — this mirrors the ancestors exactly.
    #
    #   ``pka_in_window``      = MIN_pH < pKa < MAX_pH. Used ONLY as a gate.
    #   ``pka_list_lt_max_ph`` = pKa < MAX_pH, no lower bound. Used for the
    #                            reference charge and the deprotonation ladder.
    #
    # matTFA ``calcDGspA.m`` builds ``acceptedpKas = getInRange(pKaList, MAX_pH,
    # MIN_pH)``, returns the database values untouched when it is empty, and
    # only then reduces to ``pKaList(pKaList < MAX_pH)`` for ``sp_charge``.
    # pyTFA ``Metabolite._calculate_reference_state_properties`` does the same
    # with ``physiological_pka_values`` and ``reference_pka_list``. The
    # asymmetry against ``_get_ionic_strength_adjusted_pkas`` (which *does*
    # apply the lower bound, matching matTFA's ``getpKa.m``) is therefore
    # matTFA's own design and is reproduced deliberately.
    #
    # The gate below is the part this port had dropped. Without it a compound
    # whose pKas all sit below MIN_pH entered the ladder anyway and picked up a
    # reference-species shift with no matching term in the binding polynomial,
    # where both ancestors would have returned its database values unchanged.
    # Restoring it moves 465 of the 11859 usable compounds in
    # ``data/thermo_legacy/thermo_data.thermodb`` by a median 33.8 kJ/mol
    # (max 3371 on cpd11442, whose six pKas all sit below 2.4 and so stacked
    # six spurious deprotonation steps). That is a parity fix, not a new
    # convention: it makes the ladder agree with matTFA and pyTFA again.
    pka_in_window = [pka for pka in pkas if min_ph_filter < pka < max_ph_filter]
    pka_list_lt_max_ph = [pka for pka in pkas if pka < max_ph_filter]

    if not pka_in_window or not pka_list_lt_max_ph:
        logger.debug(
            f"{debug_prefix} No pKa inside ({min_ph_filter}, {max_ph_filter}). "
            "Using input charge/nH as reference A properties."
        )
        dg0_a_val = dg0_f_val
        charge_a = float(charge_reference)
        nh_a = float(num_protons_reference)
    else:
        defined_sp_charge_a = float(-len(pka_list_lt_max_ph))
        charge_input_ref = float(charge_reference)
        dg0_a_val = dg0_f_val
        if abs(charge_input_ref - defined_sp_charge_a) < EPSILON:
            charge_a = charge_input_ref
            nh_a = float(num_protons_reference)
        else:
            num_proton_diff = charge_input_ref - defined_sp_charge_a
            nh_a = float(num_protons_reference) - num_proton_diff
            pkas_lt_max_ph_sorted_asc = sorted(pka_list_lt_max_ph)

            if num_proton_diff > 0:
                pks_for_transform = pkas_lt_max_ph_sorted_asc[-int(num_proton_diff) :]
                logger.debug(
                    f"{debug_prefix} Input more protonated. num_proton_diff={num_proton_diff}. "
                    f"Using pKas for deprotonation: {pks_for_transform}"
                )
                for pka_val in pks_for_transform:
                    term = rt_val * (-pka_val * STANDARD_LN10)
                    dg0_a_val = dg0_a_val - term
                    logger.debug(
                        f"{debug_prefix}   Applied pKa {pka_val}, term={term.m if PINT_AVAILABLE else term:.4f}, new dg0_a_val={dg0_a_val.m if PINT_AVAILABLE else dg0_a_val:.4f}"
                    )
            elif num_proton_diff < 0:
                num_to_protonate = int(abs(num_proton_diff))
                pks_for_transform = pkas_lt_max_ph_sorted_asc[:num_to_protonate]
                logger.debug(
                    f"{debug_prefix} Input less protonated. num_proton_diff={num_proton_diff}. "
                    f"Using pKas for protonation: {pks_for_transform}"
                )
                for pka_val in pks_for_transform:
                    term = rt_val * (-pka_val * STANDARD_LN10)
                    dg0_a_val = dg0_a_val + term
                    logger.debug(
                        f"{debug_prefix}   Applied pKa {pka_val}, term={term.m if PINT_AVAILABLE else term:.4f}, new dg0_a_val={dg0_a_val.m if PINT_AVAILABLE else dg0_a_val:.4f}"
                    )
            charge_a = defined_sp_charge_a
    return dg0_a_val, charge_a, nh_a


def _adjust_single_pka(
    pka_i0: float,
    charge_term_for_pk_correction: float,
    ionic_strength_m: float,
    debye_huckel_b: float = DEBYE_HUCKEL_B,
    debye_huckel_a_factor_ln10: float = DEBYE_HUCKEL_A_FACTOR_LN10,
    debug_prefix: str = "",
) -> float:
    """Convert a zero-I concentration dissociation pKa to the target I.

    For HA^(z+1) <=> H+ + A^z, the supplied charge-square sum is
    1 + z_base**2 - z_acid**2. With log10(gamma_j) = -D(I)*z_j**2,
    Ka(0) = (gamma_H*gamma_base/gamma_acid)*Ka(I), so
    pKa(I) = pKa(0) - D(I)*charge_term_for_pk_correction.
    This gives pKa(I) = pKa(0) + 2*z_base*D(I).
    """
    if ionic_strength_m < EPSILON:
        correction_to_pk = 0.0
    else:
        sqrt_i = math.sqrt(ionic_strength_m)
        a_log10 = debye_huckel_a_factor_ln10 / STANDARD_LN10

        numerator = a_log10 * charge_term_for_pk_correction * sqrt_i
        denominator = 1 + debye_huckel_b * sqrt_i

        correction_to_pk = numerator / denominator if abs(denominator) > EPSILON else 0.0

    return pka_i0 - correction_to_pk


def _get_ionic_strength_adjusted_pkas(
    raw_pka_list_i0: list[float],
    charge_a: float,
    ionic_strength_m: float,
    min_ph_filter: float = MIN_PH_FILTER,
    max_ph_filter: float = MAX_PH_FILTER,
    debye_huckel_b: float = DEBYE_HUCKEL_B,
    debye_huckel_a_factor_ln10: float = DEBYE_HUCKEL_A_FACTOR_LN10,
    debug_prefix: str = "",
) -> list[float]:
    pka_list_filtered_desc = sorted(
        [pka for pka in raw_pka_list_i0 if min_ph_filter < pka < max_ph_filter],
        reverse=True,
    )
    if not pka_list_filtered_desc:
        return []
    adjusted_pkas = []
    # charge_a is the charge of the most deprotonated species S0.
    # pka_list_filtered_desc[i] (0-indexed) is for S_{i+1} <=> S_i + H+
    # For this equilibrium:
    #   Acid form is S_{i+1}, its charge z_A_current = charge_a + (i+1)
    #   Base form is S_i,   its charge z_B_current = charge_a + i
    for i, pka_i0 in enumerate(pka_list_filtered_desc):
        # The charge term for pKa correction is (1 + z_base² - z_acid²)
        # = 1 + (charge_a + i)² - (charge_a + i + 1)²
        # = -2 * (charge_a + i)  which is -2 * z_base_current
        charge_term_for_pk = -2 * (charge_a + i)

        pka_prime = _adjust_single_pka(
            pka_i0,
            charge_term_for_pk,
            ionic_strength_m,
            debye_huckel_b,
            debye_huckel_a_factor_ln10,
            debug_prefix + f"    pKa_idx {i}:",
        )
        adjusted_pkas.append(pka_prime)
    adjusted_pkas.sort(reverse=True)
    return adjusted_pkas


def _calculate_binding_p(
    adjusted_pka_list_desc: list[float], ph: float, debug_prefix: str = ""
) -> float:
    p_sum = 1.0
    if not adjusted_pka_list_desc:
        return p_sum
    prod_denom = 1.0
    for i, pka_prime in enumerate(adjusted_pka_list_desc):
        numerator = 10 ** (-(i + 1) * ph)
        k_prime = 10 ** (-pka_prime)
        prod_denom *= k_prime
        if abs(prod_denom) < SMALL_NUMBER_THRESHOLD:
            p_sum = float("inf")
            break
        p_term = numerator / prod_denom
        if p_term == float("inf") or p_sum == float("inf"):
            p_sum = float("inf")
            break
        if abs(p_term) > LARGE_NUMBER_THRESHOLD and p_sum < float("inf"):
            p_sum = float("inf")
            break
        p_sum += p_term
    return p_sum


def _calc_dg_sp_transformed(
    dg0_a_val: Any,
    charge_a: float,
    nh_a: float,
    ph: float,
    ionic_strength_m: float,
    current_rt_val: Any,
    temperature_k: float,
    debye_huckel_b: float = DEBYE_HUCKEL_B,
    ionic_strength_factor_val: Any = (
        Q_(DGSP_IONIC_FACTOR_KJ, ENERGY_UNIT)
        if PINT_AVAILABLE
        else DGSP_IONIC_FACTOR_KJ
    ),
    debug_prefix: str = "",
) -> Any:
    """
    Δ_f G'_A(pH,I) = Δ_f G°_A(I=0) - N_H(A) * RT ln[H⁺]
                     - RT * [A_ln * (z_A² - N_H(A)) * √I / (1 + B_eff * √I)]

    code form: dg0_a_val + ph_adjustment - ionic_correction_dh_term
      ph_adjustment = nh_a * rt_val * STANDARD_LN10 * ph = -N_H(A) * RTln[H⁺]
      ionic_correction = ionic_strength_factor_val * (z_A² - N_H(A)) * √I / den
    """
    rt_val = current_rt_val
    ph_adjustment = nh_a * rt_val * STANDARD_LN10 * ph

    ionic_correction_dh_term = Q_(0, ENERGY_UNIT) if PINT_AVAILABLE else 0.0
    if ionic_strength_m > EPSILON:
        sqrt_i = math.sqrt(ionic_strength_m)
        if abs(temperature_k - 298.15) > EPSILON and PINT_AVAILABLE:
            logger.warning(
                f"{debug_prefix} DGSP_IONIC_FACTOR_KJ used for species ionic correction "
                f"is based on 298.15K. Current T is {temperature_k}K. Result may be approximate."
            )

        ionic_term_numerator = ionic_strength_factor_val * (charge_a**2 - nh_a) * sqrt_i
        ionic_term_denominator = 1 + debye_huckel_b * sqrt_i
        if abs(ionic_term_denominator) > EPSILON:
            ionic_correction_dh_term = ionic_term_numerator / ionic_term_denominator

    return dg0_a_val + ph_adjustment - ionic_correction_dh_term


#: What every non-microspecies return path reports for the derived transform
#: uncertainty: nothing, and the reason. Kept as one constant so a new return
#: path cannot quietly omit the fields and read as "no uncertainty".
NO_TRANSFORM_UNC: dict[str, Any] = {
    "transform_step_unc": {},
    "transform_unc_status": TRANSFORM_UNC_NO_TABLE,
}


class LadderOnMicrospeciesDataError(ThermodynamicDataError):
    """The legacy pKa ladder was about to run on microspecies-aware eQuilibrator data.

    Distinct from a plain :class:`ThermodynamicDataError` so callers that
    tolerate per-metabolite curation failures do **not** swallow this one: it
    is a defect in the routing, not missing data about one compound.
    """


#: Environment variable that declares the legacy pKa ladder. Set it to
#: ``PKA_LADDER_DECLARED_VALUE`` for a whole process; use
#: :func:`declare_pka_ladder_reproduction` for a scoped declaration instead.
PKA_LADDER_DECLARATION_ENV = "STOIKA_PKA_LADDER"
PKA_LADDER_DECLARED_VALUE = "reproduction"

#: Ladder accuracy, measured against literature Δ_f G'° at controlled pH:
#: 6.40 kJ/mol RMS for the ladder against 0.90 for the microspecies path.
PKA_LADDER_RMS_KJ = 6.40
MICROSPECIES_RMS_KJ = 0.90

_ladder_declaration: contextvars.ContextVar[str | None] = contextvars.ContextVar(
    "stoika_pka_ladder_declaration", default=None
)

#: One warning per process for the undeclared reproduction path, not one per
#: metabolite: a SEED database would emit thousands.
_ladder_warned = False


@contextlib.contextmanager
def declare_pka_ladder_reproduction(reason: str) -> Iterator[None]:
    """Declare, for this block, that the legacy pKa ladder is the intended route.

    The ladder is reproduction-only. Wrapping the curation call in this states
    that reproducing legacy numbers *is* the goal, which is a different claim
    from "no microspecies table was available", and it is the difference the
    guard below keys on.

        with declare_pka_ladder_reproduction("regression before-arm"):
            model.prepare_thermo_data()

    ``reason`` is recorded in the log line, so an artefact built this way says
    why. The declaration does **not** unlock the ladder on microspecies-aware
    data: that combination is a numerical defect (~37 kJ/mol RMS offset), not a
    choice, and stays refused whatever the caller declares.
    """
    token = _ladder_declaration.set(reason)
    logger.info("pKa ladder declared for this scope: %s", reason)
    try:
        yield
    finally:
        _ladder_declaration.reset(token)


def pka_ladder_declaration() -> str | None:
    """The ladder declaration in force, or ``None``.

    A scoped declaration wins over the environment variable.
    """
    scoped = _ladder_declaration.get()
    if scoped:
        return scoped
    if os.environ.get(PKA_LADDER_DECLARATION_ENV, "") == PKA_LADDER_DECLARED_VALUE:
        return f"{PKA_LADDER_DECLARATION_ENV}={PKA_LADDER_DECLARED_VALUE}"
    return None


def _check_pka_ladder_route(raw_met_data: MetaboliteThermoData) -> None:
    """Decide whether this metabolite may take the legacy pKa ladder.

    The ladder is **reproduction-only**. Measured against literature Δ_f G'° at
    controlled pH it carries 6.40 kJ/mol RMS where the microspecies path carries
    0.90, and its failure mode is a hard threshold rather than a spread: the
    reference charge is ``-len(pKa < 9.0)``, a step function of the pKa list, so
    a compound whose pKa sits just either side of the cut jumps a whole
    protonation state. Where it agrees with the microspecies answer it agrees by
    coincidence, per compound.

    Three outcomes:

    **Refused outright**, whatever the caller declares, because the numbers
    would be wrong rather than merely old: the entry is *microspecies-aware*,
    i.e. it carries ``microspecies_status`` because a build asked eQuilibrator
    for a table and recorded the answer. Running the ladder on eQuilibrator's
    Δ_f G° gives a ~37 kJ/mol RMS offset against eQuilibrator's own
    ``standard_dgf_prime``, because the ladder anchors on a *reference* species
    while eQuilibrator quotes the **major microspecies at pH 7**. Every thermo
    JSON in ``data/equilibrator_thermo/`` written by the microspecies build
    carries a status on **every** entry (measured: 1877/1877 on iML1515,
    2806/2806 on yeast9), so this one test covers a whole database whatever
    order its compounds are curated in.

    **Allowed on a declaration** — :func:`declare_pka_ladder_reproduction` or
    ``STOIKA_PKA_LADDER=reproduction`` — silently, because the caller said
    what it wanted.

    **Allowed with one warning per process, naming the accuracy**, for an entry
    with no microspecies signal at all. That is a pre-microspecies eQuilibrator
    database or a ``stoika-convert-thermodb`` SEED/GCM one, where the ladder
    is the only transform the data supports — the documented reproduction path,
    and how the "before" arm of a regression comparison is built. Blocking it
    would delete the baseline rather than protect it, so it stays open and says
    so once.

    A table that is present but unreadable never gets here at all. It used to:
    ``parse_microspecies`` returns ``None`` for a malformed table exactly as it
    does for an absent one, so the routing could not tell the two apart and a
    broken table silently bought a ladder number under a plausible
    ``transform_path``. The caller now separates them and reports
    ``PATH_UNDEFINED`` for the broken one, so "the ladder ran" continues to mean
    "the data supports nothing else".
    """
    status = raw_met_data.custom_data.get("microspecies_status")
    if isinstance(status, str) and status:
        msg = (
            f"{raw_met_data.id}: refusing to apply the legacy pKa ladder to "
            f"microspecies-aware eQuilibrator data (microspecies_status="
            f"{status!r}). The ladder anchors Δ_f G° on a reference species; "
            "eQuilibrator quotes it for the major microspecies at pH 7, and "
            "combining the two gives a ~37 kJ/mol RMS offset. Rebuild the "
            "thermo JSON so this compound carries a microspecies table, or use "
            "a thermodb the ladder was written for."
        )
        raise LadderOnMicrospeciesDataError(msg)

    if pka_ladder_declaration():
        return

    global _ladder_warned
    if not _ladder_warned:
        _ladder_warned = True
        logger.warning(
            "Legacy pKa ladder in use, undeclared (first: %s). The entry carries "
            "no microspecies data, so this reads as a pre-microspecies or "
            "SEED/GCM database where the ladder is the only transform available. "
            "The ladder is reproduction-only: %.2f kJ/mol RMS against literature "
            "Δ_f G'° at controlled pH versus %.2f for the microspecies path, and "
            "its reference charge -len(pKa < 9.0) is a step function of the pKa "
            "list, so per-compound agreement is coincidence rather than accuracy. "
            "Declare it with declare_pka_ladder_reproduction(reason) or %s=%s and "
            "this stops being a fallback you can arrive at without meaning to.",
            raw_met_data.id,
            PKA_LADDER_RMS_KJ,
            MICROSPECIES_RMS_KJ,
            PKA_LADDER_DECLARATION_ENV,
            PKA_LADDER_DECLARED_VALUE,
        )


def _transform_via_microspecies(
    dg0_f_internal: Any,
    dg0_f_unc_internal: Any,
    species: list[Any],
    ph: float,
    ionic_strength_m: float,
    temperature_k: float,
    p_mg: float,
    pka_sigma: float = DEFAULT_PKA_SIGMA,
) -> dict[str, Any]:
    """Δ_f G'° from the microspecies ensemble — no reference species, no threshold.

    ``Δ_f G'° = Δ_f G°(major MS at pH 7) + transform_kj(...)``, exactly
    ``component_contribution.predict.standard_dgf_prime``. See
    ``stoika.thermo.microspecies`` for the mechanism and for why the
    Debye-Hückel term belongs inside the per-species sum rather than being
    applied once to a reference species.

    ``charge_transformed`` / ``nH_transformed`` report the **major**
    microspecies, because that is the state ``Δ_f G°`` is quoted for — the same
    *kind* of quantity the ladder path puts there (a reference-species index),
    so the key keeps one meaning across both paths. The Boltzmann-weighted
    ensemble averages, which are the physically meaningful charge and proton
    count at these conditions, are reported separately under
    ``charge_ensemble_mean`` / ``nH_ensemble_mean``.
    """
    offset_kj = transform_kj(
        species,
        p_h=ph,
        ionic_strength_m=ionic_strength_m,
        temperature_k=temperature_k,
        p_mg=p_mg,
    )
    offset = Q_(offset_kj, ENERGY_UNIT) if PINT_AVAILABLE else offset_kj
    dg_prime_o_f = dg0_f_internal + offset

    mean_charge, mean_protons = ensemble_composition(
        species,
        p_h=ph,
        ionic_strength_m=ionic_strength_m,
        temperature_k=temperature_k,
        p_mg=p_mg,
    )
    major = major_species(species)

    # The transform's own residual uncertainty, per protonation step, derived
    # from this same ensemble. See thermo/transform_uncertainty.py.
    step_unc, unc_status = sensitivities_from_species(
        species,
        p_h=ph,
        ionic_strength_m=ionic_strength_m,
        temperature_k=temperature_k,
        p_mg=p_mg,
        pka_sigma=pka_sigma,
    )

    return {
        "transform_step_unc": step_unc,
        "transform_unc_status": unc_status,
        "dG_prime_o_f": dg_prime_o_f.m if PINT_AVAILABLE else dg_prime_o_f,
        "dG_prime_o_f_unc": (
            dg0_f_unc_internal.m
            if PINT_AVAILABLE and isinstance(dg0_f_unc_internal, ureg.Quantity)
            else dg0_f_unc_internal
        ),
        "nH_transformed": float(major.num_protons) if major is not None else None,
        "charge_transformed": float(major.charge) if major is not None else None,
        "charge_ensemble_mean": mean_charge,
        "nH_ensemble_mean": mean_protons,
        # eQuilibrator's own R, because that is the one ``transform_kj`` just
        # used inside ``legendre_transform_over_rt``.
        LEGENDRE_PH_SLOPE_KEY: (
            float(major.num_protons) * EQ_R_KJ_PER_MOL_K * temperature_k * STANDARD_LN10
            if major is not None
            else None
        ),
        "transform_path": PATH_MICROSPECIES,
        "transform_p_mg": p_mg,
    }


def _cc_passthrough(raw_met_data: MetaboliteThermoData) -> dict[str, Any]:
    """Carry the Component-Contribution vector from the raw entry onto ``met.thermo``.

    The Legendre / Debye–Hückel transformation is an additive offset that is a
    function of ``(pKa, charge, nH, pH, I, T)`` only — it never touches ``x`` —
    so the covariance structure passes through this layer unchanged and the
    vector can simply be forwarded. (Confirmed on both sides: this function
    returns ``dG_prime_o_f_unc`` verbatim from the input, and eQuilibrator's
    own ``transform()`` returns a plain quantity rather than a Measurement.)
    """
    return {
        "cc_compound_vector": raw_met_data.custom_data.get("cc_compound_vector"),
        "cc_vector_status": raw_met_data.custom_data.get(
            "cc_vector_status", VECTOR_NOT_ATTEMPTED
        ),
    }


def calculate_transformed_dgf_metabolite(
    raw_met_data: MetaboliteThermoData,
    ph: float,
    ionic_strength_m: float,
    temperature_k: float,
    potential_mv: float,  # unused at the species level; transport correction at reaction level
    input_dgf_units: str = "kcal/mol",
    *,
    p_mg: float = DEFAULT_P_MG,
    pka_sigma: float = DEFAULT_PKA_SIGMA,
) -> dict[str, Any]:
    """Δ_f G'° for one metabolite at one compartment's conditions.

    Two transforms live behind this one entry point and the returned
    ``transform_path`` says which ran:

    ``microspecies``
        The entry carries an eQuilibrator microspecies table. Δ_f G'° is the
        log-sum-exp over the ensemble (``stoika.thermo.microspecies``),
        which is eQuilibrator's own transform and reproduces
        ``standard_dgf_prime`` to floating-point noise.
    ``pka_ladder``
        The entry has only a bare pKa list — SEED/GCM data from
        ``stoika-convert-thermodb``, or an eQuilibrator compound ChemAxon
        never analysed. Δ_f G'° comes from the historic reference-species +
        binding-polynomial route, which is what matTFA and pyTFA implement.
    ``proton_convention`` / ``undefined``
        H⁺ (0 by definition), and inputs that were missing or flagged.

    The fallback is never silent: every return carries ``transform_path``, and
    ``ThermoModel.prepare_thermo_data`` logs and stores the tally.

    ``p_mg`` reaches the microspecies transform only; the ladder has no
    magnesium term. Its default is eQuilibrator's own ``default_pMg`` = 10,
    i.e. magnesium binding not modelled.
    """
    debug_prefix_main = f"STOIKA_CALC [{raw_met_data.id}]:"
    cc_fields = _cc_passthrough(raw_met_data)

    if not PINT_AVAILABLE:
        logger.warning(
            f"{debug_prefix_main} Pint is not available. Calculations will assume kJ/mol and manual conversions."
        )

    rt_val = GAS_CONSTANT_VAL * (
        Q_(temperature_k, TEMPERATURE_UNIT_STR) if PINT_AVAILABLE else temperature_k
    )

    dg0_f_input_val = raw_met_data.dg0_f
    dg0_f_unc_input_val = raw_met_data.dg0_f_uncertainty

    dg0_f_internal: Any
    dg0_f_unc_internal: Any

    if dg0_f_input_val is not None and abs(dg0_f_input_val - BIGM_DG) > EPSILON:
        try:
            dg0_f_internal = (
                Q_(dg0_f_input_val, input_dgf_units).to(ENERGY_UNIT)
                if PINT_AVAILABLE
                else (
                    dg0_f_input_val * JOULES_PER_CAL
                    if input_dgf_units.lower() == "kcal/mol"
                    else dg0_f_input_val
                )
            )

            if (
                dg0_f_unc_input_val is not None
                and abs(dg0_f_unc_input_val - BIGM_DG) > EPSILON
            ):
                dg0_f_unc_internal = (
                    Q_(dg0_f_unc_input_val, input_dgf_units).to(ENERGY_UNIT)
                    if PINT_AVAILABLE
                    else (
                        dg0_f_unc_input_val * JOULES_PER_CAL
                        if input_dgf_units.lower() == "kcal/mol"
                        else dg0_f_unc_input_val
                    )
                )
            else:
                dg0_f_unc_internal = (
                    Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
                )
        except Exception as e:
            logger.exception(
                f"{debug_prefix_main} Error converting input dG0f units: {e}"
            )
            dg0_f_internal = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
            dg0_f_unc_internal = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
    else:
        dg0_f_internal = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
        dg0_f_unc_internal = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG

    if raw_met_data.id == CPD_PROTON_SEED_ID:
        # Standard transformed Gibbs energy of formation of H+ is defined as 0
        # at any given pH. The pH-dependent activity is absorbed into the
        # formation energies of every other species via the pH adjustment term.
        dg_prime_o_f_h = Q_(0.0, ENERGY_UNIT) if PINT_AVAILABLE else 0.0
        return {
            "dG_prime_o_f": dg_prime_o_f_h.m if PINT_AVAILABLE else dg_prime_o_f_h,
            "dG_prime_o_f_unc": 0.0,
            "nH_transformed": 1.0,
            "charge_transformed": 1.0,
            "charge_ensemble_mean": 1.0,
            "nH_ensemble_mean": 1.0,
            # The proton is not transformed at all — Δ_f G'°(H⁺) ≡ 0 in every
            # compartment — so there is no transform whose R to match. What
            # this slope has to match instead is the ``RT`` the MILP layer puts
            # on ``LC_H⁺``, i.e. ``R_GAS_KJ_PER_MOL_K`` (see
            # ``optim/problem_builder.py::_resolve_dgr_units_and_rt``). With
            # that choice, moving the proton's pH term from the GIBBS row into
            # DGSTD leaves the reaction's total Δ_r G bit-for-bit unchanged.
            LEGENDRE_PH_SLOPE_KEY: (
                1.0 * R_GAS_KJ_PER_MOL_K * temperature_k * STANDARD_LN10
            ),
            "transform_path": PATH_PROTON_CONVENTION,
            "transform_p_mg": None,
            "transform_step_unc": {},
            "transform_unc_status": TRANSFORM_UNC_PROTON,
            **cc_fields,
        }

    original_error_field = raw_met_data.custom_data.get("original_db_error", "Nil")
    threshold_mag = (
        VERY_LARGE_DG_THRESHOLD_KCAL_MAG
        if input_dgf_units.lower() == "kcal/mol"
        else VERY_LARGE_DG_THRESHOLD_KJ_MAG
    )
    vlt_internal_units = (
        Q_(threshold_mag, input_dgf_units).to(ENERGY_UNIT)
        if PINT_AVAILABLE
        else (
            threshold_mag * JOULES_PER_CAL
            if input_dgf_units.lower() == "kcal/mol"
            else threshold_mag
        )
    )
    dg0_f_mag_to_compare = (
        dg0_f_internal.m
        if PINT_AVAILABLE and dg0_f_internal is not None
        else (dg0_f_internal if dg0_f_internal is not None else BIGM_DG)
    )
    vlt_mag_to_compare = vlt_internal_units.m if PINT_AVAILABLE else vlt_internal_units
    is_input_problematic = (
        dg0_f_internal is None
        or (original_error_field != "Nil")
        or (
            abs(dg0_f_mag_to_compare - vlt_mag_to_compare) < EPSILON
            and abs(dg0_f_mag_to_compare - (BIGM_DG if not PINT_AVAILABLE else Q_(BIGM_DG, ENERGY_UNIT).m) ) < EPSILON
        )
        or (
            dg0_f_mag_to_compare > vlt_mag_to_compare
            and abs(dg0_f_mag_to_compare - (BIGM_DG if not PINT_AVAILABLE else Q_(BIGM_DG, ENERGY_UNIT).m) ) > EPSILON
        )
    )

    if is_input_problematic:
        val_bigm_final = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
        return {
            "dG_prime_o_f": val_bigm_final.m if PINT_AVAILABLE else val_bigm_final,
            "dG_prime_o_f_unc": val_bigm_final.m if PINT_AVAILABLE else val_bigm_final,
            "nH_transformed": raw_met_data.num_protons_reference if raw_met_data.num_protons_reference is not None else 0.0,
            "charge_transformed": raw_met_data.charge_reference if raw_met_data.charge_reference is not None else 0.0,
            "charge_ensemble_mean": None,
            "nH_ensemble_mean": None,
            LEGENDRE_PH_SLOPE_KEY: None,  # no transform ran; nothing to unwind
            "transform_path": PATH_UNDEFINED,
            "transform_p_mg": None,
            **NO_TRANSFORM_UNC,
            **cc_fields,
        }

    # --- route: microspecies table if the data carries one, else the ladder ---
    raw_microspecies = raw_met_data.custom_data.get("microspecies")
    species = parse_microspecies(raw_microspecies)

    if species is None and raw_microspecies:
        # A table that is present but unreadable is a data fault. Sending it
        # down the ladder answers a question nobody asked: the ladder is
        # reproduction-only (6.40 kJ/mol RMS against literature Δ_f G'° at
        # controlled pH versus 0.90 for the microspecies path, with a hard
        # threshold failure mode), so the number would be worse than the data
        # supports and would carry a plausible transform_path. "Absent table"
        # and "broken table" are different facts and must not share a route.
        status = raw_met_data.custom_data.get("microspecies_status")
        if isinstance(status, str) and status:
            # A microspecies-aware entry — a build asked eQuilibrator and
            # recorded the answer — whose table will not parse is a defect in
            # the build, not missing data about one compound. That already
            # failed loudly before the routing split and continues to.
            msg = (
                f"{raw_met_data.id}: microspecies_status={status!r} says a "
                "build recorded a microspecies table for this compound, but "
                "the stored table does not parse. Rebuild the thermo JSON; "
                "the pKa ladder is not a substitute (it anchors Δ_f G° on a "
                "reference species while eQuilibrator quotes it for the major "
                "microspecies at pH 7, a ~37 kJ/mol RMS offset)."
            )
            raise LadderOnMicrospeciesDataError(msg)
        logger.warning(
            "%s: microspecies table present but unreadable — reporting "
            "undefined rather than falling back to the reproduction-only pKa "
            "ladder (%.2f kJ/mol RMS against literature versus %.2f for the "
            "microspecies path). Fix or remove the table.",
            raw_met_data.id,
            PKA_LADDER_RMS_KJ,
            MICROSPECIES_RMS_KJ,
        )
        val_bigm = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
        return {
            "dG_prime_o_f": val_bigm.m if PINT_AVAILABLE else val_bigm,
            "dG_prime_o_f_unc": val_bigm.m if PINT_AVAILABLE else val_bigm,
            "nH_transformed": (
                raw_met_data.num_protons_reference
                if raw_met_data.num_protons_reference is not None
                else 0.0
            ),
            "charge_transformed": (
                raw_met_data.charge_reference
                if raw_met_data.charge_reference is not None
                else 0.0
            ),
            "charge_ensemble_mean": None,
            "nH_ensemble_mean": None,
            LEGENDRE_PH_SLOPE_KEY: None,  # no transform ran; nothing to unwind
            "transform_path": PATH_UNDEFINED,
            "transform_p_mg": None,
            **NO_TRANSFORM_UNC,
            **cc_fields,
        }

    if species is not None:
        try:
            return {
                **cc_fields,
                **_transform_via_microspecies(
                    dg0_f_internal,
                    dg0_f_unc_internal,
                    species,
                    ph,
                    ionic_strength_m,
                    temperature_k,
                    p_mg,
                    pka_sigma,
                ),
            }
        except (ValueError, OverflowError):
            # A table that cannot be summed is a data fault, not a reason to
            # emit a number from the other transform under the same label.
            logger.exception(
                "%s microspecies transform failed; reporting undefined.",
                debug_prefix_main,
            )
            val_bigm = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
            return {
                "dG_prime_o_f": val_bigm.m if PINT_AVAILABLE else val_bigm,
                "dG_prime_o_f_unc": val_bigm.m if PINT_AVAILABLE else val_bigm,
                "nH_transformed": raw_met_data.num_protons_reference,
                "charge_transformed": raw_met_data.charge_reference,
                "charge_ensemble_mean": None,
                "nH_ensemble_mean": None,
                LEGENDRE_PH_SLOPE_KEY: None,  # no transform ran; nothing to unwind
                "transform_path": PATH_UNDEFINED,
                "transform_p_mg": p_mg,
                **NO_TRANSFORM_UNC,
                **cc_fields,
            }

    # --- the ladder path -----------------------------------------------------
    _check_pka_ladder_route(raw_met_data)

    # The ladder — and only the ladder — needs a reference charge and nH.
    if (
        raw_met_data.charge_reference is None
        or raw_met_data.num_protons_reference is None
    ):
        msg = f"Essential charge/nH reference missing for {raw_met_data.id}"
        raise ThermodynamicDataError(msg)

    try:
        dg0_a_val, charge_a, nh_a = _calc_dg_sp_a_properties(
            dg0_f_val=dg0_f_internal,
            charge_reference=raw_met_data.charge_reference,
            num_protons_reference=raw_met_data.num_protons_reference,
            pkas=raw_met_data.pkas,
            met_id=raw_met_data.id,
            current_rt_val=rt_val,
            debug_prefix=debug_prefix_main + "  sp_a:",
        )
        adjusted_pka_list_desc = _get_ionic_strength_adjusted_pkas(
            raw_met_data.pkas,
            charge_a,
            ionic_strength_m,
            debye_huckel_a_factor_ln10=DEBYE_HUCKEL_A_FACTOR_LN10,
            debug_prefix=debug_prefix_main + "  adj_pKa:",
        )
        binding_p = _calculate_binding_p(
            adjusted_pka_list_desc, ph, debug_prefix=debug_prefix_main + "  bind_P:"
        )
        dg_sp_val = _calc_dg_sp_transformed(
            dg0_a_val=dg0_a_val,
            charge_a=charge_a,
            nh_a=nh_a,
            ph=ph,
            ionic_strength_m=ionic_strength_m,
            current_rt_val=rt_val,
            temperature_k=temperature_k,
            ionic_strength_factor_val=(
                Q_(DGSP_IONIC_FACTOR_KJ, ENERGY_UNIT) if PINT_AVAILABLE else DGSP_IONIC_FACTOR_KJ
            ),
            debug_prefix=debug_prefix_main + "  dg_sp_trans:",
        )

        # (Δ_f G'_sum)_pH,I,T = (Δ_f G'_A)_pH,I,T - RTln(P)
        dg_prime_o_f_ensemble_val = (
            Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
        )
        if not (binding_p < EPSILON or binding_p == float("inf")):
            term_rt_ln_p = rt_val * math.log(binding_p)
            dg_prime_o_f_ensemble_val = dg_sp_val - term_rt_ln_p

        final_unc_val = (
            dg0_f_unc_internal
            if dg0_f_unc_internal is not None
            else (Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG)
        )

        dg_prime_o_f_mag_ensemble = (
            dg_prime_o_f_ensemble_val.m if PINT_AVAILABLE else dg_prime_o_f_ensemble_val
        )
        if abs(dg_prime_o_f_mag_ensemble - (BIGM_DG if not PINT_AVAILABLE else Q_(BIGM_DG, ENERGY_UNIT).m)) < EPSILON:
            final_unc_val = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG

        result_dict = {
            "dG_prime_o_f": (
                dg_prime_o_f_ensemble_val.m
                if PINT_AVAILABLE
                else dg_prime_o_f_ensemble_val
            ),
            "dG_prime_o_f_unc": (
                final_unc_val.m
                if PINT_AVAILABLE and isinstance(final_unc_val, ureg.Quantity)
                else final_unc_val
            ),
            "nH_transformed": nh_a,
            "charge_transformed": charge_a,
            # The ladder has no ensemble: it picks one reference species and
            # folds the rest into a scalar binding polynomial, so there is no
            # per-species weight to average over.
            "charge_ensemble_mean": None,
            "nH_ensemble_mean": None,
            # Exactly ``ph_adjustment`` from ``_calc_dg_sp_transformed``, per
            # unit pH: ``nh_a · RT · ln(10)`` at the ladder's own RT. The
            # binding polynomial ``− RT·ln P(pH)`` is this path's speciation
            # remainder and is deliberately not in the slope.
            LEGENDRE_PH_SLOPE_KEY: float(
                nh_a * (rt_val.m if PINT_AVAILABLE else rt_val) * STANDARD_LN10
            ),
            "transform_path": PATH_PKA_LADDER,
            "transform_p_mg": None,
            **NO_TRANSFORM_UNC,
            **cc_fields,
        }
    except ThermodynamicDataError as e:
        logger.exception(
            f"{debug_prefix_main} Thermo data error in calc: {e}"
        )
        val_bigm = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG
        return {
            "dG_prime_o_f": val_bigm.m if PINT_AVAILABLE else val_bigm,
            "dG_prime_o_f_unc": val_bigm.m if PINT_AVAILABLE else val_bigm,
            "nH_transformed": raw_met_data.num_protons_reference if raw_met_data.num_protons_reference is not None else 0.0,
            "charge_transformed": raw_met_data.charge_reference if raw_met_data.charge_reference is not None else 0.0,
            "charge_ensemble_mean": None,
            "nH_ensemble_mean": None,
            LEGENDRE_PH_SLOPE_KEY: None,  # no transform ran; nothing to unwind
            "transform_path": PATH_UNDEFINED,
            "transform_p_mg": None,
            **NO_TRANSFORM_UNC,
            **cc_fields,
        }
    return result_dict


def _is_proton(met: Any) -> bool:
    """Return True if ``met`` is the H+ ion under any supported identification."""
    annotation = getattr(met, "annotation", None)
    if isinstance(annotation, dict):
        sid = annotation.get("seed_id") or annotation.get("seed.compound")
        if isinstance(sid, (list, tuple)) and sid:
            sid = sid[0]
        if isinstance(sid, str) and sid == _TRANSPORT_CPD_PROTON_SEED_ID:
            return True
    formula = (getattr(met, "formula", None) or "").strip().upper()
    if formula == "H":
        return True
    met_id = getattr(met, "id", None) or ""
    # BiGG-style "h_c", "h_e", "h_p" — match the stripped base.
    if met_id and met_id.rsplit("_", 1)[0].lower() == "h":
        return True
    return False


#: The proton's charge. Not a curated quantity — ``z(H⁺) = +1`` is what makes
#: it the proton. A model that ships any other value has lost the annotation,
#: not measured a different ion.
PROTON_CHARGE = 1.0

#: Finding codes emitted by :func:`audit_charge_annotation`.
CHARGE_FINDING_PROTON = "proton_charge_uninformative"
CHARGE_FINDING_VECTOR = "charge_vector_uninformative"
#: The charge column carries information and the protons are right, and yet not
#: one reaction in the model produces a non-zero ``F Σ_i ν_i z_i ψ_c(i)``. See
#: :func:`_membrane_term_liveness` for why this is a WARNING and the two above
#: are not.
CHARGE_FINDING_MEMBRANE_DEAD = "membrane_term_identically_zero"

#: A finding that makes the model unusable for electrochemical transport, and
#: that no curation-free repair can fix. :meth:`ThermoModel._check_charge_annotation`
#: raises on these unless the caller declares the arm.
CHARGE_SEVERITY_FATAL = "fatal"
#: A finding worth saying out loud that is not, on any measurement in this
#: repository, evidence of a dead column.
CHARGE_SEVERITY_WARNING = "warning"

#: Which codes are fatal. ``CHARGE_FINDING_PROTON`` is on this list even though
#: :meth:`ThermoModel._check_charge_annotation` repairs it first — it is fatal
#: only if it SURVIVES that repair, which on today's models means the repair was
#: deliberately suppressed because the whole column was dead.
CHARGE_FATAL_FINDINGS = frozenset({CHARGE_FINDING_PROTON, CHARGE_FINDING_VECTOR})


def _spans_a_potential_difference(
    reactions: Any,
    compartment_potential_mv: dict[str, float],
) -> list[tuple[str, str]]:
    """Compartment pairs some reaction crosses that sit at different ψ.

    This is the exact condition under which ``met.charge`` reaches a number at
    all. ``_membrane_potential_work_kj`` returns 0.0 immediately for a
    single-compartment reaction; and when every compartment a reaction spans
    is at the same ψ, the exact route collapses to ``ψ · Σ_i ν_i z_i`` and the
    fallback to ``z · F · 0 · coeff`` — both zero whatever the charges are.
    ``met.charge`` enters Δ_r G'° here and nowhere else: the Debye-Hückel term
    and the pKa ladder read ``charge_reference`` off the curated thermo data,
    not off the model. So with no ψ difference spanned there is nothing for a
    charge audit to be about, and an empty list here means the audit must stay
    quiet — a single-compartment test fixture is not a defective model.
    """
    pairs: set[tuple[str, str]] = set()
    for reaction in reactions:
        comps = sorted(
            {
                met.compartment
                for met in getattr(reaction, "metabolites", {})
                if getattr(met, "compartment", None) is not None
            }
        )
        if len(comps) < 2:
            continue
        for i, a in enumerate(comps):
            for b in comps[i + 1 :]:
                psi_a = compartment_potential_mv.get(a)
                psi_b = compartment_potential_mv.get(b)
                if psi_a is None or psi_b is None:
                    continue
                if abs(float(psi_a) - float(psi_b)) > EPSILON:
                    pairs.add((a, b))
    return sorted(pairs)


def _membrane_term_liveness(
    reactions: Any,
    compartment_potential_mv: dict[str, float],
) -> dict[str, Any]:
    """How many reactions can actually produce a non-zero electrical term.

    The F3 defect of ``docs/strata/methods_thermo_generation.md`` §7.1 is stated
    as a *consequence*: "every ``F Σ_i ν_i z_i ψ_c(i)`` is identically zero".
    This measures that consequence directly, which is the one predicate that
    needs no threshold — the count is either zero or it is not.

    Only charge-BALANCED reactions are counted, because since 2026-08-09 an
    unbalanced one never reaches :func:`_membrane_potential_work_kj` at all
    (:func:`_charge_balance_refusal` refuses its Δ_r G'° outright), so its
    electrical work is not something the model gets to keep. A reaction with an
    unknown charge is likewise not counted: ``None`` is "the model does not
    say", and a term the model does not state is not a term it has.

    Measured 2026-08-10 over every model in the repository, each under its own
    curated compartment file (count of reactions with ``|W_el| > 0``):

    ==================  =====  ============================================
    model               count  note
    ==================  =====  ============================================
    e_coli_core            10  smallest informative model
    iJO1366               280
    iJN1462               304
    yeast9                281
    iML1515               302
    Recon3D              1897  proton at 0 and the column still alive
    Recon3D_curated      2222
    **iSO783**              0  713/713 charges at zero
    **geobacter toy**       0  541/541 charges unset
    **rhodoferax toy**      0  786/786 charges unset
    ==================  =====  ============================================

    So the separation between "this column can express a membrane term" and
    "it cannot" is 10 against 0, with nothing in between, and the boundary is
    exactly zero rather than a chosen fraction.

    It is nonetheless reported at :data:`CHARGE_SEVERITY_WARNING`, not as a
    refusal, and the reason is that it is only ever reached on a column that is
    NOT dead — :func:`audit_charge_annotation` skips it when
    ``charge_vector_uninformative`` or ``proton_charge_uninformative`` already
    fired, because on those the count is zero *by* the finding already made.
    What is left is the partially-annotated model whose annotated species
    happen never to cross a potential: a shape that **no model in this
    repository exhibits**, so there is no measurement on which to make it
    fatal, and inventing one is how a gate acquires a false positive nobody can
    reproduce.
    """
    n_live = 0
    n_scored = 0
    worst = 0.0
    worst_id: str | None = None
    for reaction in reactions:
        total_z = 0.0
        work_v = 0.0
        unknown = False
        for met, stoich in reaction.metabolites.items():
            charge = getattr(met, "charge", None)
            if charge is None:
                unknown = True
                break
            z = float(charge)
            total_z += float(stoich) * z
            psi = compartment_potential_mv.get(getattr(met, "compartment", None))
            if psi is None:
                continue
            work_v += float(stoich) * z * float(psi) / 1000.0
        if unknown or abs(total_z) > EPSILON:
            continue
        n_scored += 1
        work_kj = FARADAY_KJ_PER_VOLT_MOL * work_v
        if abs(work_kj) > EPSILON:
            n_live += 1
            if abs(work_kj) > abs(worst):
                worst = work_kj
                worst_id = getattr(reaction, "id", None)
    return {
        "n_reactions_scored": n_scored,
        "n_reactions_with_membrane_term": n_live,
        "max_abs_membrane_term_kj": worst,
        "max_abs_membrane_term_reaction": worst_id,
    }


def audit_charge_annotation(
    metabolites: Any,
    reactions: Any = (),
    compartment_potential_mv: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Decide whether a model's ``charge`` column carries information at all.

    ``z = 0`` is ambiguous, and the ambiguity is not resolvable one metabolite
    or one reaction at a time. Water, O₂ and ubiquinone really are uncharged;
    a metabolite that was never annotated also reads ``0``. Both make
    ``Σ_i ν_i z_i`` vanish, both send ``F · Σ_i ν_i z_i ψ_i`` to exactly
    ``0.0``, and ``0.0`` is a legitimate answer for a genuinely uncharged
    translocation. So a per-reaction test cannot tell an uncharged reaction
    from an unannotated one, and neither can the ``charge is None`` guard in
    :func:`_membrane_potential_work_kj` — ``None`` is the one case these models
    never produce. Informativeness is a property of the annotation, so it has
    to be measured over the whole model, once, which is what this does.

    Both findings are gated on :func:`_spans_a_potential_difference`, because
    a model that crosses no membrane potential never reads ``met.charge`` and
    so cannot be wrong about it.

    Two findings, both exact — neither is a threshold or a heuristic, because
    the fraction of zero charges is *not* a usable signal: yeast9 carries 58 %
    zeros and is well annotated, Recon3D carries 40 % and has lost its proton.

    ``proton_charge_uninformative``
        Some metabolite the engine recognises as H⁺ (:func:`_is_proton`, the
        same predicate :func:`_model_proton_count` already trusts for the
        proton-bath term)
        carries a charge other than ``+1``. The proton is the species every
        membrane term is about; with ``z(H⁺) = 0`` a pump's electrical work is
        identically zero and stops responding to ψ altogether. Measured on
        Recon3D: ``ATPS4mi`` reports Δ_r G'° = +17.02 kJ/mol whether the
        mitochondrial matrix is held 155 mV positive or 155 mV negative — a
        310 mV swing that the number does not notice. With ``z(H⁺) = +1`` the
        same two settings give +76.84 and −42.80 kJ/mol.

    ``charge_vector_uninformative``
        *No* metabolite in the model carries a non-zero charge. Then every
        reaction is charge-balanced trivially, the exact route applies
        everywhere, and every electrical term in the model is ``0.0``.
        Measured on iSO783: 713/713 metabolites at ``0``, all 13 pure
        translocations at Δ_r G'° = 0, and the curated ``ψ_c = −100 mV`` in
        ``shewanella.json`` reaches nothing.

    ``membrane_term_identically_zero``
        The column carries information, the protons are right, and yet not one
        reaction produces a non-zero ``F Σ_i ν_i z_i ψ_c(i)``. Reported at
        :data:`CHARGE_SEVERITY_WARNING` only; see :func:`_membrane_term_liveness`
        for the measurement and for why it is not fatal.

    The two findings are ORDERED, and the order decides what may be done about
    them. See :func:`repair_proton_charges` and
    :func:`proton_repair_impact`: repairing the proton is right when the rest
    of the charge column is informative and wrong when it is not, and this
    function is what tells the two cases apart.

    **Severity, since 2026-08-10.** Every finding carries a ``severity``, and
    the two originals are :data:`CHARGE_SEVERITY_FATAL`. This function still
    only *reports*; the refusal is made by
    :meth:`ThermoModel._check_charge_annotation`, which repairs the proton
    first, re-audits, and raises on whatever fatal finding survives unless the
    caller has declared the arm. That ordering is why ``proton_charge_uninformative``
    can be fatal without costing Recon3D its load: the repair clears it.

    An earlier revision of this docstring asserted that repairing Recon3D's
    proton "would unbalance reactions that its own curation balanced against
    ``z(H⁺) = 0``". Measured 2026-08-09 over Recon3D's 3777
    potential-spanning reactions, that is false: 0 reactions lose charge
    balance and 12 GAIN it, ``CYOOm2i``, ``CYOR_u10mi`` and ``NADH2_u10mi``
    among them. Recon3D's charge column is wrong in other places too (``pi_m``
    carries ``0`` with formula ``HO4P``), so the repaired model is not
    perfectly curated — but on the axis this audit is about it is strictly
    better, and the ETC gets its electrical work back.

    Returns a report dict. ``findings`` is empty when the annotation is usable.
    """
    psi = compartment_potential_mv or {}
    charged_pairs = _spans_a_potential_difference(reactions, psi)

    n_total = 0
    n_missing = 0
    n_zero = 0
    n_informative = 0
    bad_protons: list[dict[str, Any]] = []
    n_protons = 0

    for met in metabolites:
        n_total += 1
        charge = getattr(met, "charge", None)
        if charge is None:
            n_missing += 1
        elif float(charge) == 0.0:
            n_zero += 1
        else:
            n_informative += 1
        if _is_proton(met):
            n_protons += 1
            if charge is None or float(charge) != PROTON_CHARGE:
                bad_protons.append(
                    {
                        "id": getattr(met, "id", None),
                        "compartment": getattr(met, "compartment", None),
                        "charge": None if charge is None else float(charge),
                    }
                )

    findings: list[dict[str, Any]] = []
    spanned = ", ".join(f"{a}/{b}" for a, b in charged_pairs[:6])
    if charged_pairs and bad_protons:
        shown = ", ".join(
            f"{p['id']} (compartment {p['compartment']}, charge {p['charge']})"
            for p in bad_protons[:6]
        )
        findings.append(
            {
                "code": CHARGE_FINDING_PROTON,
                "severity": CHARGE_SEVERITY_FATAL,
                "detail": (
                    f"{len(bad_protons)} of {n_protons} proton metabolites carry a "
                    f"charge other than {PROTON_CHARGE:+.0f}: {shown}"
                    f"{' ...' if len(bad_protons) > 6 else ''}. z(H+) = +1 is a "
                    f"definition, so this is missing charge data, not neutral "
                    f"chemistry. The model does cross a membrane potential "
                    f"({spanned}), so every membrane-potential term on a "
                    f"proton-translocating reaction is identically zero and no "
                    f"longer responds to the compartment potentials at all."
                ),
                "examples": bad_protons[:20],
            }
        )
    if charged_pairs and n_total > 0 and n_informative == 0:
        findings.append(
            {
                "code": CHARGE_FINDING_VECTOR,
                "severity": CHARGE_SEVERITY_FATAL,
                "detail": (
                    f"none of the {n_total} metabolites carries a non-zero charge "
                    f"({n_zero} at zero, {n_missing} unset), while reactions do cross "
                    f"a membrane potential ({spanned}). Sum(nu*z) then vanishes for "
                    f"every reaction, so the exact membrane-potential route applies "
                    f"everywhere and returns 0.0 everywhere, and the curated "
                    f"compartment potentials constrain nothing."
                ),
                "examples": [],
            }
        )

    # Only worth computing — and only meaningful — once the two exact findings
    # above have come out clean: on a dead column or a dead proton the count is
    # zero BY those findings, and saying so twice would read as two defects.
    liveness: dict[str, Any] = {
        "n_reactions_scored": None,
        "n_reactions_with_membrane_term": None,
        "max_abs_membrane_term_kj": None,
        "max_abs_membrane_term_reaction": None,
    }
    if charged_pairs and not findings:
        liveness = _membrane_term_liveness(reactions, psi)
        if liveness["n_reactions_scored"] and not liveness[
            "n_reactions_with_membrane_term"
        ]:
            findings.append(
                {
                    "code": CHARGE_FINDING_MEMBRANE_DEAD,
                    "severity": CHARGE_SEVERITY_WARNING,
                    "detail": (
                        f"{n_informative} of {n_total} metabolites carry a non-zero "
                        f"charge and every recognised proton is at "
                        f"{PROTON_CHARGE:+.0f}, but of the "
                        f"{liveness['n_reactions_scored']} charge-balanced reactions "
                        f"NOT ONE produces a non-zero F*Sum(nu*z*psi), while "
                        f"reactions do cross a membrane potential ({spanned}). The "
                        f"charge that is annotated is charge that never crosses, so "
                        f"the curated compartment potentials still reach nothing. "
                        f"This is a WARNING, not a refusal: no model in this "
                        f"repository has ever been measured in this state, so there "
                        f"is nothing to calibrate a refusal against."
                    ),
                    "examples": [],
                }
            )

    fatal = [f for f in findings if f["severity"] == CHARGE_SEVERITY_FATAL]
    return {
        "n_metabolites": n_total,
        "n_charge_missing": n_missing,
        "n_charge_zero": n_zero,
        "n_charge_informative": n_informative,
        "n_protons": n_protons,
        "n_protons_uninformative": len(bad_protons),
        "n_potential_spanning_pairs": len(charged_pairs),
        "potential_spanning_pairs": [list(p) for p in charged_pairs],
        **liveness,
        "findings": findings,
        "fatal_codes": sorted({f["code"] for f in fatal}),
        "fatal": bool(fatal),
        "ok": not findings,
    }


def proton_repair_impact(
    metabolites: Any,
    reactions: Any,
    compartment_potential_mv: dict[str, float] | None = None,
) -> dict[str, Any]:
    """What setting ``z(H⁺) = +1`` would do to this model's charge balance.

    Measured, not assumed. ``_membrane_potential_work_kj`` uses the exact route
    ``F · Σ_i ν_i z_i ψ_i`` only on reactions where ``Σ_i ν_i z_i = 0``; a
    reaction that loses charge balance is diverted to the legacy
    identity-matched fallback instead. So the question that decides whether the
    repair is an improvement is: over the reactions that actually cross a
    potential difference, how many gain balance and how many lose it.

    Measured 2026-08-09:

    ==========  ========  ==============  ============  ===========
    model       spanning  balanced before  gains         losses
    ==========  ========  ==============  ============  ===========
    Recon3D       3777        3295           12             0
    iSO783         132         132            0            49
    ==========  ========  ==============  ============  ===========

    The two rows are the whole argument. Recon3D carries real charges on 3510
    of 5835 metabolites and has lost only the proton, so putting it back costs
    nothing and restores the electron transport chain. iSO783 carries ``0`` on
    all 713, so repairing the proton alone makes 49 of its 132 spanning
    reactions charge-unbalanced against a vector where every other species is
    still unknown — the model would come out differently wrong, not right.
    Repair is therefore gated on the charge vector being informative, which is
    what :data:`CHARGE_FINDING_VECTOR` reports.
    """
    psi = compartment_potential_mv or {}
    spanning = _spans_a_potential_difference(reactions, psi)
    spanning_pairs = set(spanning)

    def _spans(reaction: Any) -> bool:
        comps = sorted(
            {
                met.compartment
                for met in getattr(reaction, "metabolites", {})
                if getattr(met, "compartment", None) is not None
            }
        )
        for i, a in enumerate(comps):
            for b in comps[i + 1 :]:
                if (a, b) in spanning_pairs:
                    return True
        return False

    def _imbalance(reaction: Any, repaired: bool) -> float | None:
        total = 0.0
        for met, stoich in reaction.metabolites.items():
            charge = getattr(met, "charge", None)
            if repaired and _is_proton(met):
                charge = PROTON_CHARGE
            if charge is None:
                return None
            total += float(stoich) * float(charge)
        return total

    n_spanning = 0
    n_balanced_before = 0
    n_balanced_after = 0
    gains: list[str] = []
    losses: list[str] = []
    for reaction in reactions:
        if not _spans(reaction):
            continue
        n_spanning += 1
        before = _imbalance(reaction, repaired=False)
        after = _imbalance(reaction, repaired=True)
        ok_before = before is not None and abs(before) < EPSILON
        ok_after = after is not None and abs(after) < EPSILON
        n_balanced_before += int(ok_before)
        n_balanced_after += int(ok_after)
        if ok_after and not ok_before:
            gains.append(reaction.id)
        elif ok_before and not ok_after:
            losses.append(reaction.id)

    return {
        "n_potential_spanning": n_spanning,
        "n_balanced_before": n_balanced_before,
        "n_balanced_after": n_balanced_after,
        "n_gains_balance": len(gains),
        "n_loses_balance": len(losses),
        "gains_examples": sorted(gains)[:20],
        "losses_examples": sorted(losses)[:20],
    }


def repair_proton_charges(metabolites: Any) -> list[dict[str, Any]]:
    """Set ``z = +1`` on every metabolite the engine recognises as H⁺.

    ``z(H⁺) = +1`` is what makes a species the proton; a model that ships any
    other value has lost the annotation rather than measured different
    chemistry. So this is not a modelling choice being imposed — it is missing
    data being restored, and the caller is expected to say so at WARNING.

    Mutates ``metabolites`` in place and returns one record per repaired
    metabolite (``id``, ``compartment``, ``charge_before``). The list is empty
    when nothing needed repairing.

    ``met.charge`` reaches Δ_r G'° through :func:`_membrane_potential_work_kj`
    and nowhere else — the Debye-Hückel term and the pKa ladder read
    ``charge_reference`` off the curated thermo data, and ``transport.py``
    documents why the membrane term may not source from
    ``thermo["charge_transformed"]``. So the blast radius of this repair is
    exactly the electrical term, which is the term the defect zeroed.
    """
    repaired: list[dict[str, Any]] = []
    for met in metabolites:
        if not _is_proton(met):
            continue
        charge = getattr(met, "charge", None)
        if charge is not None and float(charge) == PROTON_CHARGE:
            continue
        repaired.append(
            {
                "id": getattr(met, "id", None),
                "compartment": getattr(met, "compartment", None),
                "charge_before": None if charge is None else float(charge),
            }
        )
        met.charge = PROTON_CHARGE
    return repaired


#: Refuse nothing on charge balance — the pre-2026-08-09 behaviour, kept only
#: so a regression can be measured against it. It leaves §5.6a of
#: ``docs/strata/methods_thermo_generation.md`` open.
CHARGE_REFUSAL_OFF = "off"

#: Refuse only charge-unbalanced **single-compartment** reactions. Closes the
#: exception in §5.6a and nothing else; the cross-compartment case keeps the
#: identity-matched fallback, which is a function of the reaction rather than
#: of the metabolite-in-its-compartment and so does not telescope either.
CHARGE_REFUSAL_INTRA_COMPARTMENT = "intra_compartment"

#: Refuse **any** charge-unbalanced reaction. The default, and the only one of
#: the three that makes ``Δ_r G'° = Σ_i ν_i Φ_i`` hold on the whole live set.
CHARGE_REFUSAL_ALL = "all"

_CHARGE_REFUSAL_SCOPES = frozenset(
    {CHARGE_REFUSAL_OFF, CHARGE_REFUSAL_INTRA_COMPARTMENT, CHARGE_REFUSAL_ALL}
)

#: Environment variable overriding the charge-balance refusal scope for a whole
#: process. Use :func:`charge_balance_refusal` for a scoped override instead.
CHARGE_REFUSAL_ENV = "STOIKA_CHARGE_BALANCE_REFUSAL"

_charge_refusal_scope: contextvars.ContextVar[str | None] = contextvars.ContextVar(
    "stoika_charge_balance_refusal", default=None
)

#: One warning per process for an unreadable environment value, not one per
#: reaction: the resolver runs once per reaction and Recon3D has 10 600 of them.
_charge_refusal_env_warned = False


@contextlib.contextmanager
def charge_balance_refusal(scope: str) -> Iterator[None]:
    """Run this block with a different charge-balance refusal scope.

    One of :data:`CHARGE_REFUSAL_ALL` (the default),
    :data:`CHARGE_REFUSAL_INTRA_COMPARTMENT` or :data:`CHARGE_REFUSAL_OFF`.
    Exists so the cost of the refusal can be *measured* against the engine that
    does not make it, on the same model in the same process — not so that a
    production run can turn the physics off.

    **In the same process.** A ``ContextVar`` does not cross a process boundary,
    and this codebase's parallelism is ``ProcessPoolExecutor`` with **spawn**, so
    a worker started inside this block resolves the scope from its own
    environment and gets the default. That is the safe direction — a spawned
    worker cannot silently inherit a weakened guard — but it means a *parallel*
    measurement has to use :data:`CHARGE_REFUSAL_ENV`, which is inherited, and
    not this manager.
    """
    if scope not in _CHARGE_REFUSAL_SCOPES:
        msg = (
            f"unknown charge-balance refusal scope {scope!r}; "
            f"expected one of {sorted(_CHARGE_REFUSAL_SCOPES)}"
        )
        raise ValueError(msg)
    token = _charge_refusal_scope.set(scope)
    logger.info("charge-balance refusal scope for this block: %s", scope)
    try:
        yield
    finally:
        _charge_refusal_scope.reset(token)


def charge_balance_refusal_scope() -> str:
    """The charge-balance refusal scope in force.

    A scoped override (:func:`charge_balance_refusal`) wins over
    :data:`CHARGE_REFUSAL_ENV`, which wins over the default
    :data:`CHARGE_REFUSAL_ALL`. An unrecognised environment value is ignored
    with a warning — once per process, because this resolver runs once per
    reaction — rather than silently weakening the guard.
    """
    global _charge_refusal_env_warned
    scoped = _charge_refusal_scope.get()
    if scoped:
        return scoped
    env = os.environ.get(CHARGE_REFUSAL_ENV, "").strip()
    if not env:
        return CHARGE_REFUSAL_ALL
    if env in _CHARGE_REFUSAL_SCOPES:
        return env
    if not _charge_refusal_env_warned:
        _charge_refusal_env_warned = True
        logger.warning(
            "%s=%r is not a recognised charge-balance refusal scope (%s); "
            "keeping the default %r.",
            CHARGE_REFUSAL_ENV,
            env,
            ", ".join(sorted(_CHARGE_REFUSAL_SCOPES)),
            CHARGE_REFUSAL_ALL,
        )
    return CHARGE_REFUSAL_ALL


def _charge_imbalance(reaction: StoikaReaction) -> float | None:
    """``Σ_i ν_i z_i`` over the reaction, or ``None`` if a charge is unknown.

    ``None`` is not "balanced": it is "the model does not say". The engine's
    models never produce it — an unannotated metabolite reads ``0``, which is
    :func:`audit_charge_annotation`'s subject, not this one — but the
    distinction has to be kept here because a missing charge cannot support a
    refusal *or* a clearance.
    """
    total = 0.0
    for met, stoich in reaction.metabolites.items():
        charge = getattr(met, "charge", None)
        if charge is None:
            return None
        total += float(stoich) * float(charge)
    return total


def _charge_balance_refusal(
    reaction: StoikaReaction,
    compartment_potential_mv: dict[str, float],
) -> float | None:
    """The charge imbalance that refuses this reaction's Δ_r G'°, or ``None``.

    Symmetric with the H-balance refusal in :func:`_legendre_ph_frame_kj`, and
    for the same reason. That one says: a reaction not H-balanced under its own
    formulas has no defined Δ_r G'°, because the proton-bath term
    ``− R T ln(10) Σ_i ν_i h_i pH_c(i)`` is then not the offset of anything.
    Exactly the same argument applies to charge. The electrical half of ``Φ`` is

        W_el = F · Σ_i ν_i z_i ψ_c(i)

    and ψ has an **arbitrary zero**: shift every compartment potential by a
    common ``ψ_0`` — the same physical arrangement, differently referenced — and
    ``W_el`` moves by ``F ψ_0 Σ_i ν_i z_i``. That is zero for every reaction the
    model conserves charge in, and for no other. So a charge-unbalanced
    reaction does not have one Δ_r G'°; it has a family of them indexed by a
    convention, and the engine's number is whichever member the compartment
    file happened to name. Refuse it.

    Two things this replaces, both of which quietly broke
    ``Δ_r G'° = Σ_i ν_i Φ_i``:

    * a **single-compartment** charge-unbalanced reaction used to take
      :func:`_membrane_potential_work_kj`'s ``len(comps) < 2`` early exit and
      receive ``0.0`` electrical work, while the ``Φ`` form predicts
      ``F ψ_c Σ_i ν_i z_i ≠ 0``. Half-correcting these — charging them the
      ``F ψ_c Σ ν z`` the form predicts — is not an option: it *is* the
      reference-dependent number, and it would make Δ_r G'° a function of where
      the compartment file put its zero;
    * a **cross-compartment** charge-unbalanced reaction used to fall through to
      the identity-matched estimate, which is assembled per transported-species
      pair and so is a function of the reaction rather than of the
      metabolite-in-its-compartment. It fails the linear-functional criterion of
      §5.1 and does not telescope: measured, it is 100 % of Recon3D's residual
      cycle drive.

    Scope. :data:`CHARGE_REFUSAL_ALL` (the default) refuses both classes;
    :data:`CHARGE_REFUSAL_INTRA_COMPARTMENT` refuses only the first. Measured
    2026-08-09, live reactions on the six survey models, the two scopes differ
    on **one** model and only through a known data defect: Recon3D at 148 vs
    623, where the 475-reaction gap is entirely ``pi_*`` annotated ``charge 0``
    against a formula ``HO4P`` that fixes it at −2. Repair that annotation and
    both scopes cost Recon3D the same 13 reactions. Everywhere else the two are
    identical: e_coli_core 1/1, iJO1366 0/0, iSO783 0/0, iJN1462 6/6,
    yeast9 8/8.

    Applicability. Returns ``None`` — refuses nothing — when the caller supplies
    no compartment potentials, because then no ``z`` reaches Δ_r G'° at all,
    ``Φ`` carries no electrical piece, and the form telescopes whatever the
    charges are. Also returns ``None`` when a charge is unknown: that is
    :func:`audit_charge_annotation`'s finding to make over the whole model, and
    a per-reaction refusal cannot tell an unannotated metabolite from an
    uncharged one.
    """
    scope = charge_balance_refusal_scope()
    if scope == CHARGE_REFUSAL_OFF or not compartment_potential_mv:
        return None
    imbalance = _charge_imbalance(reaction)
    if imbalance is None or abs(imbalance) < EPSILON:
        return None
    comps = {met.compartment for met in reaction.metabolites}
    if scope == CHARGE_REFUSAL_INTRA_COMPARTMENT and len(comps) >= 2:
        return None
    return imbalance


def _membrane_potential_work_kj(
    reaction: StoikaReaction,
    compartment_potential_mv: dict[str, float],
) -> float:
    """Electrical work of ``reaction``, in kJ/mol, from the membrane potential.

    Every species *i* sitting in compartment *k* carries electrochemical
    potential ``μ_i + z_i·F·ψ_k``, so the electrical part of Δ_r G'° is

        W_el = F · Σ_i ν_i · z_i · ψ_comp(i)

    with ``ν_i`` the signed stoichiometry. That expression is the physics and
    needs no notion of "which species is transported": it handles uniport,
    symport, antiport, ABC transporters and PTS group translocation alike,
    uncharged species drop out on their own (``z = 0``) so water needs no
    special case, and it counts the charge that actually crosses rather than a
    stoichiometric coefficient that may be partly consumed by chemistry on
    arrival.

    Applicability. ``W_el`` is well defined only when the reaction is
    charge-balanced. Then ``Σ_i ν_i z_i = 0``, the sum collapses onto potential
    *differences*, and the arbitrary zero of ψ cancels. A charge-unbalanced
    pseudo-reaction (biomass, a demand sink) would instead scale with that
    arbitrary offset — yeast9's curated potentials sit near −2700 mV, where the
    offset alone is worth ~260 kJ/mol per unit of unbalanced charge.

    **Since 2026-08-09 a charge-unbalanced reaction never reaches this function
    on the default scope.** :func:`_charge_balance_refusal`, called first by
    :func:`calculate_dg_prime_o_reaction`, refuses its Δ_r G'° outright — the
    reaction has no single one, only a family indexed by the reference. So the
    identity-matched fallback below is now reachable *only* through the
    ``charge is None`` / ``potential is None`` route, i.e. a model that does not
    say what a charge is. It is retained for that case and for
    ``CHARGE_REFUSAL_INTRA_COMPARTMENT`` / ``CHARGE_REFUSAL_OFF``, and it should
    be regarded as legacy: assembled per transported-species pair, it is a
    function of the reaction rather than of the metabolite-in-its-compartment,
    fails the linear-functional criterion, and does not telescope. Measured, it
    carried 100 % of Recon3D's residual cycle drive.

    Measured on iML1515, e_coli_core and yeast9 *before* that refusal existed:
    no reaction reached the fallback with a non-zero value — every
    charge-unbalanced reaction in all three has no cross-compartment identity
    match, and no metabolite is missing a charge or a potential. Recon3D was the
    exception, with 475.

    What the ``charge is None`` test below does *not* catch is a model whose
    charges are present and uninformative — every metabolite at ``0``, or the
    proton at ``0``. Both make ``Σ_i ν_i z_i`` vanish, so the exact route
    applies and returns ``0.0``, which is also the right answer for a
    genuinely uncharged translocation. Nothing here can separate the two: a
    single reaction of uncharged species looks identical either way. That
    separation is made once per model by
    :func:`audit_charge_annotation`, called from
    ``ThermoModel.prepare_thermo_data``. A proton at ``0`` is REPAIRED there
    (:func:`repair_proton_charges`, at WARNING); a wholly uninformative charge
    vector **raises** there, since 2026-08-10, unless the arm is declared
    (``ThermoModel.allow_uninformative_charge_vector``,
    ``ThermoSetupConfig(allow_uninformative_charge_vector=True)``, or
    ``STOIKA_ALLOW_UNINFORMATIVE_CHARGE_VECTOR=1``).
    """
    mets = list(reaction.metabolites.items())

    # A reaction confined to one compartment does no electrical work, by either
    # route: the exact sum factorises to ψ·Σ ν_i z_i = 0 for a charge-balanced
    # reaction, and the fallback finds no cross-compartment identity match. Say
    # so up front rather than letting a common ψ cancel term by term in floating
    # point, and skip ``find_transported_mets`` for the ~85 % of a genome-scale
    # model's reactions that are intracellular.
    if len({met.compartment for met, _stoich in mets}) < 2:
        return 0.0

    charges: list[float] = []
    potentials_v: list[float] = []
    exact_applies = True
    for met, _stoich in mets:
        charge = getattr(met, "charge", None)
        potential = compartment_potential_mv.get(met.compartment)
        if charge is None or potential is None:
            exact_applies = False
            break
        charges.append(float(charge))
        potentials_v.append(float(potential) / 1000.0)

    if exact_applies:
        charge_imbalance = sum(
            float(stoich) * z for (_met, stoich), z in zip(mets, charges, strict=True)
        )
        if abs(charge_imbalance) < EPSILON:
            return FARADAY_KJ_PER_VOLT_MOL * sum(
                float(stoich) * z * psi_v
                for (_met, stoich), z, psi_v in zip(
                    mets, charges, potentials_v, strict=True
                )
            )
        logger.debug(
            "Reaction %s carries a net charge of %+.3g, so its membrane-potential "
            "work is not reference-invariant; using the identity-matched estimate.",
            reaction.id,
            charge_imbalance,
        )

    # Fallback: the legacy matTFA / pyTFA estimate. For each species found on
    # both sides of the reaction in different compartments, move ``coeff``
    # elementary charges from the reactant-side compartment to the product-side
    # one. The work of moving charge z from source to destination is
    # ``z·F·(ψ_dest − ψ_source)``.
    transport_dg_kj = 0.0
    for _key, info in find_transported_mets(reaction).items():
        if info.get("source") == "seed_id" and _key == CPD_WATER_SEED_ID:
            continue
        reactant_met = info["reactant"]
        product_met = info["product"]
        # Skip water by formula too, for non-SEED-annotated models.
        if (reactant_met.formula or "").strip().upper() == "H2O":
            continue
        charge = info.get("charge")
        if charge is None:
            charge = getattr(reactant_met, "charge", 0) or 0
        if abs(float(charge)) < EPSILON:
            continue  # uncharged species — no membrane-potential contribution
        comp_source = reactant_met.compartment
        comp_dest = product_met.compartment
        if comp_source is None or comp_dest is None or comp_source == comp_dest:
            continue
        v_source = compartment_potential_mv.get(comp_source)
        v_dest = compartment_potential_mv.get(comp_dest)
        if v_source is None or v_dest is None:
            continue
        delta_psi_v = (v_dest - v_source) / 1000.0
        transport_dg_kj += (
            FARADAY_KJ_PER_VOLT_MOL * delta_psi_v * info["coeff"] * float(charge)
        )
    return transport_dg_kj


#: One chemical-formula token: an element symbol and an optional count.
_FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)")

#: Element symbols a metabolite formula may contain. Anything else — the ``X``
#: Recon3D writes for thioredoxin, an ``R`` alkyl placeholder, the literal
#: ``"None"`` iSO783 ships — makes the formula unusable as a hydrogen count
#: rather than silently worth zero hydrogens.
_ELEMENTS = frozenset(
    """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni
    Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe
    Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg
    Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr""".split()
)


def _formula_proton_count(met: Any) -> float | None:
    """Hydrogen atoms in the metabolite's **own** formula, or ``None``.

    This is the ``h`` of the module docstring: the quantity the model balances
    its own reactions in. Deliberately not eQuilibrator's ``nH_transformed``,
    which counts protons on the major microspecies of a pseudoisomer group and
    is a different number for the same compound (nitrite in
    ``data/equilibrator_thermo/iJO1366.json`` is stored as ``HNO2`` with
    ``nH_std = 1`` while iJO1366 writes ``NO2`` with charge −1).

    Returns ``None`` rather than guessing whenever the formula is absent, does
    not parse cleanly end-to-end, or names something that is not an element.
    Both halves of that strictness are needed: iSO783 ships the literal string
    ``"None"`` on all 713 of its metabolites, which is truthy and parses as
    nobelium; and Recon3D writes ``X`` for thioredoxin, which would otherwise
    read as a compound with exactly zero hydrogens.
    """
    formula = (getattr(met, "formula", None) or "").strip()
    if not formula:
        return None
    position = 0
    total = 0.0
    matched_any = False
    for match in _FORMULA_TOKEN.finditer(formula):
        if match.start() != position:
            return None  # unparsed junk between tokens (brackets, R groups, ...)
        if match.group(1) not in _ELEMENTS:
            return None
        position = match.end()
        matched_any = True
        if match.group(1) == "H":
            count = match.group(2)
            total += float(count) if count else 1.0
    if not matched_any or position != len(formula):
        return None
    return total


def _reconstructed_proton_count(met: Any) -> float | None:
    """``h`` from the curated pseudoisomer group, for formula-free models.

    Adding a proton to any microspecies adds ``+1`` charge and ``+1``
    hydrogen, so ``q = z − h`` — the proton-stripped core charge — is the same
    for every member of the group. If the model names *some* protonation state
    of the curated group then ``h = nH_transformed + (z_model − z_transformed)``
    exactly. Returns ``None`` when any of the three inputs is missing.
    """
    thermo = getattr(met, "thermo", None) or {}
    n_h = thermo.get("nH_transformed")
    z_transformed = thermo.get("charge_transformed")
    z_model = getattr(met, "charge", None)
    if n_h is None or z_transformed is None or z_model is None:
        return None
    return float(n_h) + (float(z_model) - float(z_transformed))


def _model_proton_count(met: Any) -> float | None:
    """The hydrogen count the ΔpH transport term uses for ``met``, or ``None``.

    Order: the proton is ``1`` by definition (the same reading-the-definition
    rule :func:`_is_proton` exists for), then the model's own formula, then the
    pseudoisomer reconstruction for formula-free models. ``None`` means the
    count is simply unknown.

    Deliberately blind to :data:`PSEUDOISOMER_MISMATCH_KEY`. This is the number
    the model balances its own hydrogen atoms in, and it stays usable for that
    purpose whichever half of the annotation is wrong; the mismatch is a
    statement about the metabolite's *energy*, and :func:`_may_carry_bath_offset`
    is where it is acted on.
    """
    if _is_proton(met):
        return 1.0
    from_formula = _formula_proton_count(met)
    if from_formula is not None:
        return from_formula
    return _reconstructed_proton_count(met)


def _may_carry_bath_offset(met: Any) -> bool:
    """Is this metabolite's Δ_f G'° the transformed energy of what the model wrote?

    ``False`` when :func:`audit_pseudoisomer_consistency` marked it: the model's
    ``(formula, charge)`` and the curated ``(nH, charge)`` then describe
    different pseudoisomer groups, so ``Φ_i`` is not this species' potential and
    no bath offset of it can be unwound. The reaction is refused rather than
    corrected — there is nothing here that could be corrected *to*.
    """
    return not (getattr(met, "thermo", None) or {}).get(PSEUDOISOMER_MISMATCH_KEY)


def audit_pseudoisomer_consistency(metabolites: Any) -> dict[str, Any]:
    """Do the model's ``(formula, charge)`` and the curated data agree on the group?

    Two independent routes to the same hydrogen count:

    a. :func:`_formula_proton_count` — the model's own formula.
    b. :func:`_reconstructed_proton_count` —
       ``nH_transformed + (z_model − z_transformed)``, which is exact whenever
       the model names *a* protonation state of the curated pseudoisomer group,
       because ``z − h`` is a group invariant.

    A disagreement is not a rounding difference: it says the model's species and
    eQuilibrator's compound are not the same group at all, so the stored
    Δ_f G'° is not a transformed formation energy for the species the model
    wrote. The disagreement was invisible before 2026-08-09 because the ΔpH
    term used route (b) alone on both sides of the subtraction, where a wrong
    ``h`` cancels; the absolute form makes ``h`` energetically consequential
    across a pH gradient — correctly, this is ion trapping — and so exposes it.

    Only metabolites whose transform actually ran are checked. On the
    ``undefined`` return paths ``calculate_transformed_dgf_metabolite`` still
    fills ``nH_transformed`` / ``charge_transformed``, from
    ``num_protons_reference`` / ``charge_reference`` — the raw database entry —
    so route (b) is not a transformed quantity there and comparing it to the
    formula measures nothing. Auditing those anyway flags 370 metabolites on
    iJO1366 instead of 35, almost all of them compounds the thermo JSON has no
    usable entry for at all (``12dgr120_c``, ``14glucan_c``), and would refuse
    transport reactions whose Δ_f G'° was never in play.

    Marks each offender with :data:`PSEUDOISOMER_MISMATCH_KEY` on
    ``met.thermo`` and returns a report. The mark is per **metabolite**, which
    is what keeps Δ_r G'° a linear functional of the stoichiometric column: a
    reaction is never half-corrected.

    Two kinds, and they are not treated alike, because the two transport terms
    read different quantities — the proton bath reads ``h``, the electrical work
    reads ``z``. :data:`MISMATCH_HYDROGEN` (``h_formula != nH_transformed``)
    means the two sources do not agree on how many hydrogens the species has;
    that one is marked and the proton-bath term refuses it.
    :data:`MISMATCH_CHARGE_ONLY` (``h_formula == nH_transformed``) means the
    hydrogen count is corroborated and only ``charge`` disagrees; that one is
    reported and nothing else, because ``h`` is exactly as good as it was.

    Recon3D is why the distinction is worth making. Its ``pi_*`` carry formula
    ``HO4P`` (h = 1) with ``charge = 0`` against a curated ``(nH = 1,
    z = −2)`` — orthophosphate annotated two charges short, with its hydrogen
    count perfectly right. Treating that as a hydrogen fault refuses 482
    cross-pH reactions including ``ATPS4mi``, the mitochondrial ATP synthase,
    for a defect that cannot reach the proton-bath term at all.

    Measured 2026-08-09 (hydrogen / charge-only / metabolites with both routes):
    e_coli_core 0/0/72, iJO1366 33/2/1358, iSO783 0/0/0, iJN1462 30/2/1168,
    yeast9 28/3/2099, Recon3D 40/17/1828. The hydrogen list is the pathological
    one — Recon3D ``ha_e``/``ha_l`` (formula ``C28H40N2O22``, h = 40 against
    nH = 22: a mis-mapped compound), Recon3D ``taxol_c`` (``C47H31NO14``
    against nH = 51 — taxol is C47H51NO14, a transcription slip in the
    reconstruction), yeast9 ``s_0773``/``s_0774`` (``C6H10O5``, h = 10 against
    nH = 42), iJO1366 ``fe3dhbzs_c``.
    """
    transformed = {PATH_MICROSPECIES, PATH_PKA_LADDER}
    flagged: list[dict[str, Any]] = []
    n_both = 0
    n_neither = 0
    for met in metabolites:
        thermo = getattr(met, "thermo", None)
        if isinstance(thermo, dict):
            thermo.pop(PSEUDOISOMER_MISMATCH_KEY, None)
        if _is_proton(met):
            continue
        if (thermo or {}).get("transform_path") not in transformed:
            continue
        from_formula = _formula_proton_count(met)
        reconstructed = _reconstructed_proton_count(met)
        if from_formula is None and reconstructed is None:
            n_neither += 1
            continue
        if from_formula is None or reconstructed is None:
            continue
        n_both += 1
        if abs(from_formula - reconstructed) < EPSILON:
            continue
        n_h = (thermo or {}).get("nH_transformed")
        # q_model - q_curated = (z_model - z_curated) - (h_formula - nH). When
        # the second bracket is zero the whole discrepancy sits in the charge:
        # the model's hydrogen count is corroborated by the curated species and
        # only its ``charge`` disagrees. That distinction decides what may be
        # done about it, because the two transport terms read different
        # quantities -- h for the proton bath, z for the electrical work.
        kind = (
            MISMATCH_CHARGE_ONLY
            if n_h is not None and abs(from_formula - float(n_h)) < EPSILON
            else MISMATCH_HYDROGEN
        )
        record = {
            "id": getattr(met, "id", None),
            "compartment": getattr(met, "compartment", None),
            "formula": getattr(met, "formula", None),
            "formula_h": from_formula,
            "reconstructed_h": reconstructed,
            "charge_model": getattr(met, "charge", None),
            "charge_transformed": (thermo or {}).get("charge_transformed"),
            "nH_transformed": n_h,
            "kind": kind,
        }
        flagged.append(record)
        if isinstance(thermo, dict) and kind == MISMATCH_HYDROGEN:
            thermo[PSEUDOISOMER_MISMATCH_KEY] = record
    return {
        "n_hydrogen": sum(1 for r in flagged if r["kind"] == MISMATCH_HYDROGEN),
        "n_charge_only": sum(1 for r in flagged if r["kind"] == MISMATCH_CHARGE_ONLY),
        "n_checked": n_both,
        "n_no_proton_count": n_neither,
        "n_mismatched": len(flagged),
        "mismatched": flagged,
        "ok": not flagged,
    }


def _legendre_ph_frame_kj(
    reaction: StoikaReaction,
    compartment_ph: dict[str, float],
    temperature_k: float,
    skip_met_ids: frozenset[str] = frozenset(),
) -> float:
    """The proton-bath half of Δ_r G'°_tpt, in kJ/mol. ``nan`` means undefined.

    ::

        − R T ln(10) · Σ_i ν_i · h_i · pH_c(i)

    An **absolute** sum: no reference pH, no reference compartment, no identity
    pairing, no fallback. ``h_i`` is the model's own formula hydrogen count
    (:func:`_model_proton_count`) and ``R`` is
    :data:`LEGENDRE_BATH_R_KJ_PER_MOL_K`, one constant for every metabolite.
    The derivation is in the module docstring; the short version is
    that transferring one mole of compound *i* into compartment *k* obliges the
    bath there to supply ``h_i`` free protons at ``μ_H⁺ = −R T ln(10)·pH_k +
    F ψ_k``, and the compound's own ensemble-average protonation cancels out of
    that bookkeeping exactly.

    Three checks the form has to pass, and does:

    * **Intra-compartment.** One bath, so the sum is
      ``− R T ln(10) · pH · Σ_i ν_i h_i`` = 0 by the model's own hydrogen mass
      balance. Measured: 0 intra-compartment H-balanced reactions move on all
      six survey models. The early exit below makes it exact rather than
      exact-to-rounding, and also protects the H-*un*balanced pseudo-reactions
      (biomass, demands) whose Δ_r G'° is not a state function anyway —
      ``BIOMASS_Ecoli_core_w_GAM`` is short 75.97 hydrogens and would otherwise
      be charged +3295.7 kJ/mol for it.
    * **Proton.** ``Δ_f G'°(H⁺) ≡ 0`` and ``h = 1``, so ``Φ_H⁺ = −R T ln(10)·pH
      + F ψ`` — exactly ``μ̃_H⁺``. This is why the free proton must stay out of
      the GIBBS row's ``Σ ν R T LC`` (``optim/problem_builder.py``); that
      pairing is unchanged. The two halves do not use the same ``R``: the GIBBS
      row uses CODATA's and this term uses
      :data:`LEGENDRE_BATH_R_KJ_PER_MOL_K`, so the proton's own ``μ̃`` carries
      ``(R_CODATA − R_eq)·T·ln(10) = 0.0031 kJ/mol`` per pH unit against the
      row it pairs with — 0.0018 kJ/mol across E. coli's 0.6-unit step. That is
      the price of one constant for every metabolite; see that constant's
      docstring for what the other choice costs.
    * **Water.** ``h = 2``, so a pure H₂O translocation across a pH step comes
      out at ``Δ_f G'°(pH_a) − Δ_f G'°(pH_b) − 2 R T ln(10)(pH_a − pH_b)`` =
      **exactly** 0, which is why :data:`LEGENDRE_BATH_R_KJ_PER_MOL_K` has to be
      the transform's own ``R``. Legacy's skip of ``cpd00001`` was wrong;
      including water is right, and ``H2Otpp`` is the reaction that proves both.

    ``nan`` — the caller refuses the reaction's Δ_r G'° — in exactly four
    cases, all of them statements about the data rather than about this term:
    a compartment with no pH; a metabolite whose annotation and curated thermo
    describe different pseudoisomer groups
    (:func:`audit_pseudoisomer_consistency`); a metabolite with no hydrogen
    count at all; and a reaction that is not H-balanced under its own formulas.
    The last is the *validity* guard, and it is not the reference-invariance
    guard the electrical half needs: ψ has an arbitrary zero and pH does not.

    ``skip_met_ids`` drops residual metabolites — on the correlated path they
    contribute no Δ_f G'° to the mean, so they have no bath offset in the mean
    either. That is a per-metabolite decision (``Φ_i = z_i F ψ_i`` for them),
    so the state-function property survives it. Two guards are therefore scoped
    differently on purpose: the pseudoisomer guard runs over the **kept**
    metabolites, because it is about whose Δ_f G'° entered the mean, while the
    H-balance guard runs over **all** of them, because H balance is a property
    of the reaction the model wrote and not of the subset that happens to carry
    a Component-Contribution vector.
    """
    all_mets = [(met, float(stoich)) for met, stoich in reaction.metabolites.items()]

    # H balance is a property of the reaction the model wrote. It is tested
    # BEFORE the single-compartment exit, and that ordering is the whole point.
    #
    # Until 2026-08-09 this test sat *behind* the exit, so a live, H-unbalanced,
    # intra-compartment reaction was charged a bath term of exactly 0.0 while
    # the potential form predicts −RT·ln(10)·pH_c·Σ ν h — measured at 79.869
    # kJ/mol on yeast9 ``r_1603`` (Σ ν h = +2, one compartment, σ = 4.26) and
    # 41.076 on Recon3D ``HMR_6397``. That is the hydrogen twin of the charge
    # defect closed in the same commit: identical shape, identical cause (an
    # early return placed ahead of the guard that decides whether the quantity
    # is defined at all), and it breaks the same identity Δ_r G'° = Σ ν_i Φ_i.
    # Deliberately :func:`_formula_proton_count`, not :func:`_model_proton_count`.
    # The refusal says "not H-balanced under its own **formulas**", and it may
    # only fire where the model states them. The pseudoisomer reconstruction
    # ``h = n_H + (z_model − z_curated)`` is exact only when ``z_model`` is the
    # real charge of the species the model wrote; on a model whose charge column
    # is dead it silently returns the count of a *different* protonation state.
    # Measured: driving this test from the reconstruction refuses 224 of
    # iSO783's 539 live reactions — that model carries the literal string
    # ``"None"`` as the formula of all 713 metabolites AND ``charge = 0`` on all
    # 713, so every count is inferred from an annotation that says nothing.
    # A dead charge column is a real defect, but it is
    # :func:`audit_charge_annotation`'s to report at model level, not something
    # to infer per reaction and punish with a hard refusal.
    formula_counts = {met.id: _formula_proton_count(met) for met, _stoich in all_mets}
    if all(h is not None for h in formula_counts.values()):
        imbalance_all = sum(stoich * formula_counts[met.id] for met, stoich in all_mets)
        if abs(imbalance_all) > EPSILON:
            logger.warning(
                "Reaction %s is not H-balanced under its own formulas "
                "(Σ ν h = %+.4g), so it has no defined Δ_r G'°; refusing it. "
                "This holds whether or not the reaction crosses a pH step: an "
                "unbalanced hydrogen count is a statement about the reaction "
                "the model wrote, not about the compartments it spans.",
                reaction.id,
                imbalance_all,
            )
            return math.nan

    if len({met.compartment for met, _stoich in all_mets}) < 2:
        return 0.0

    kept = [(met, stoich) for met, stoich in all_mets if met.id not in skip_met_ids]
    comps = {met.compartment for met, _stoich in kept}
    if len(comps) < 2:
        return 0.0

    phs = {comp: compartment_ph.get(comp) for comp in comps}
    if any(ph is None for ph in phs.values()):
        logger.warning(
            "Reaction %s spans a compartment with no pH, so its proton-bath "
            "term is undefined; refusing its Δ_r G'°.",
            reaction.id,
        )
        return math.nan
    if len(set(phs.values())) < 2:
        # One bath again — the sum would be pH·Σ ν h, which the H-balance guard
        # below would then require to be zero. Exit before demanding hydrogen
        # counts the model may not carry (iSO783 has no usable formulas at all,
        # and both its compartments sit at pH 7.0).
        return 0.0

    mismatched = sorted(met.id for met, _stoich in kept if not _may_carry_bath_offset(met))
    if mismatched:
        logger.warning(
            "Reaction %s crosses a pH step carrying %d metabolite(s) whose "
            "annotation and curated thermo describe different pseudoisomer "
            "groups (%s); refusing its Δ_r G'°.",
            reaction.id,
            len(mismatched),
            ", ".join(mismatched[:6]) + (" ..." if len(mismatched) > 6 else ""),
        )
        return math.nan

    counts = {met.id: _model_proton_count(met) for met, _stoich in all_mets}
    missing = sorted(mid for mid, h in counts.items() if h is None)
    if missing:
        logger.warning(
            "Reaction %s crosses a pH step but %d of its metabolites have no "
            "hydrogen count at all (%s); refusing its Δ_r G'°.",
            reaction.id,
            len(missing),
            ", ".join(missing[:6]) + (" ..." if len(missing) > 6 else ""),
        )
        return math.nan

    imbalance = sum(stoich * counts[met.id] for met, stoich in all_mets)
    if abs(imbalance) > EPSILON:
        logger.warning(
            "Reaction %s is not H-balanced under its own formulas "
            "(Σ ν h = %+.4g), so its Δ_r G'° is undefined across a pH step; "
            "refusing it.",
            reaction.id,
            imbalance,
        )
        return math.nan

    rt_ln10 = LEGENDRE_BATH_R_KJ_PER_MOL_K * temperature_k * STANDARD_LN10
    return -rt_ln10 * sum(
        stoich * counts[met.id] * float(phs[met.compartment]) for met, stoich in kept
    )


def calculate_dg_prime_o_reaction(
    reaction: StoikaReaction,
    temperature_k: float,
    compartment_ph: dict[str, float] | None = None,
    compartment_potential_mv: dict[str, float] | None = None,
    *,
    correlated_details: dict[str, Any] | None = None,
    rmse_inf_kj: float = DEFAULT_RMSE_INF_KJ,
    sigma_floor_kj: float | None = None,
    use_correlated_sigma: bool = False,
) -> tuple[float, float]:
    """
    Compute the transformed standard Gibbs free energy of reaction (Δ_r G'°)
    in kJ/mol.

    The result is ``Σ_i ν_i Φ_i`` with ``Φ_i`` a function of the
    metabolite-in-its-compartment alone (module docstring), assembled here in
    three pieces. Two of them are the transport corrections, and both are
    needed whenever a reaction spans compartments:

    * ``F · Σ_i ν_i z_i ψ_i`` — the electrical work, when
      ``compartment_potential_mv`` is supplied. See
      ``_membrane_potential_work_kj``, and ``_charge_balance_refusal`` for the
      reactions that never get that far.
    * ``− R T ln(10) · Σ_i ν_i h_i pH_c(i)`` — the proton-bath term, when
      ``compartment_ph`` is supplied. See ``_legendre_ph_frame_kj``.

    The second one covers **every** hydrogen the model's own formulas put on
    the two sides, not just the free protons: the 12 H's covalently bound in
    glucose, the 15 in biotin, the 2 in water. Those are *not* handled by the
    per-compartment ``Δ_f G'_o_f`` terms — they are precisely what those terms
    get wrong, because each is transformed against its own compartment's proton
    bath and the two baths differ. Nor are they reachable from the MILP layer's
    ``LC_H⁺`` pinning, which sees only the free protons written in the
    stoichiometry.

    Under the H/H₂O exclusion in ``optim/problem_builder.py``'s GIBBS row, the
    free proton's own gradient arrives here too, through the same term. That
    pairing is deliberate and the two halves must agree: with the protons in
    the correction they must be out of the ``Σ ν·RT·LC`` summation, or their
    contribution is counted twice.

    Returns ``(BIGM_DG, BIGM_DG)`` — Δ_r G'° refused — when a metabolite's
    Δ_f G'° is undefined; when the reaction does not conserve charge under the
    model's own annotation, so its electrical work moves with the arbitrary zero
    of ψ (:func:`_charge_balance_refusal`); and when the proton-bath term is
    undefined (unknown compartment pH, untrustworthy hydrogen count, or a
    reaction that is not H-balanced under its own formulas).

    All of those *enlarge* the feasible set — they remove MILP rows — so none
    can make a problem infeasible. What they do instead is leave the refused
    reaction running unconstrained, which is a real cost and is why the scope of
    the charge refusal is measured rather than assumed.

    Parameters
    ----------
    reaction:
        The reaction to compute Δ_r G'° for.
    temperature_k:
        Temperature in Kelvin. Sets ``R T ln(10)`` in the proton-bath term, at
        :data:`LEGENDRE_BATH_R_KJ_PER_MOL_K` — eQuilibrator's ``R``, one
        constant for every metabolite, and deliberately *not* the CODATA ``R``
        that ``optim/problem_builder.py`` puts on ``RT·LC``.
    compartment_ph:
        Optional ``{compartment_id: pH}`` dict. Required for the proton-bath
        term; when omitted that contribution is skipped and every reaction
        crossing a pH step keeps the bath offset of its transported hydrogens
        as if it were reaction energy.
    compartment_potential_mv:
        Optional ``{compartment_id: ψ in mV}`` dict of **absolute**
        per-compartment electrostatic potentials on a common (arbitrary)
        reference — not pairwise differences. ``ThermoModel`` derives these
        from the ``membranePot`` blocks of ``data/compartment_data/*.json``;
        for *E. coli* they come out as ψ_c = −150, ψ_p = ψ_e = 0. Required for
        the membrane-potential term; when omitted that contribution is skipped,
        so callers building TFBA on multi-compartment models with non-zero
        potentials should supply it.
    correlated_details:
        Optional dict, filled in place with the **correlated** uncertainty
        treatment computed alongside the scalar one. Leaving it ``None`` (the
        default) is the historic path and costs nothing: no Component-
        Contribution basis is loaded and no extra arithmetic runs.

        When supplied it receives:

        ``x_r``
            ``{basis_index: coefficient}`` — the reaction's accumulated
            Component-Contribution vector ``Σ_i n_i x_i``, protons excluded.
        ``residual``
            ``{species_key: net coefficient}`` over metabolites Component
            Contribution has no vector for. eQuilibrator's own residual block
            (``predict.py::combine_uncertainties``): one shared column per
            such compound, weighted ``rmse_inf``. This is what lets an unknown
            moiety cancel across a reaction instead of poisoning it.
        ``transform``
            ``{species_key|step: weight in kJ/mol}`` for the Legendre-transform
            residual (``thermo/transform_uncertainty.py``).
        ``coverage``
            ``complete`` / ``incomplete`` / ``absent``. Only ``complete``
            reactions have a meaningful correlated σ. With the residual block
            in place, a missing Component-Contribution vector no longer makes a
            reaction ``incomplete``; only a missing *mean* does.
        ``sigma_quadrature``
            the scalar independent-error σ.
        ``sigma_correlated_raw``
            ``|| [L_c x_r ; rmse_inf·L_inf x_r ; rmse_inf·residual ; transform] ||``,
            before the floor.
        ``sigma_correlated``
            the same after the σ floor. **This is the number to use.**
        ``sigma_floor_kj`` / ``rmse_inf_kj``
            the parameters that produced it.
    rmse_inf_kj:
        kJ/mol weight on the out-of-span ``L_inf`` and residual directions.
        Must match the value the thermo JSON was built with (recorded there
        under ``conditions.rmse_inf_kj``).
    sigma_floor_kj:
        Floor on the correlated σ; ``None`` resolves to
        ``cc_basis.default_sigma_floor_kj()``, which is 0. A non-zero floor is
        an *independent* per-reaction residual and lets closed loops leak; the
        transform block is the shared, species-keyed replacement for it. See
        ``thermo/cc_basis.py``.
    use_correlated_sigma:
        Return the correlated σ (and the residual-skipping mean) instead of the
        scalar quadrature pair. Off by default so every existing caller keeps
        the historic numbers; ``ThermoModel`` turns it on when the loaded
        thermo data carries a verified Component-Contribution basis.

    Returns
    -------
    ``(Δ_r G'°, uncertainty)`` in kJ/mol.

    Under ``use_correlated_sigma`` the mean skips metabolites that entered the
    residual block, which is eQuilibrator's own convention
    (``get_reaction_prediction`` accumulates ``tot_mu`` only over compounds it
    can predict). That mean is meaningful exactly when the residual cancels;
    when it does not, the residual column carries ``rmse_inf`` = 10⁵ kJ/mol
    into σ and the reaction is dropped downstream, which is the same outcome
    the scalar path reaches by a different route.
    """
    ENERGY_SQ_UNIT = "kilojoule ** 2 / mole ** 2"
    default_unc_reaction = Q_(4.0, ENERGY_UNIT) if PINT_AVAILABLE else 4.0
    dg_prime_o_r_sum = Q_(0.0, ENERGY_UNIT) if PINT_AVAILABLE else 0.0
    dg_prime_o_r_unc_sq_sum = Q_(0.0, ENERGY_SQ_UNIT) if PINT_AVAILABLE else 0.0
    has_undefined_met_thermo = False
    quadrature_is_bigm = False

    # --- correlated accumulation, in its own pass -----------------------------
    # Deliberately separate from the scalar loop below. That loop breaks out
    # early on the first metabolite with no usable Δ_f G'°, and a truncated x_r
    # is not a reaction vector; running the two together made the correlated
    # answer depend on metabolite iteration order.
    want_correlated = correlated_details is not None or use_correlated_sigma
    x_r: dict[int, float] = {}
    residual: dict[str, float] = {}
    transform: dict[str, float] = {}
    residual_met_ids: set[str] = set()
    cc_coverage = COVERAGE_COMPLETE if want_correlated else COVERAGE_ABSENT

    if want_correlated:
        for met, stoich_coeff in reaction.metabolites.items():
            # The proton is excluded by convention, not by absence:
            # ΔfG'°(H⁺) ≡ 0 is a definition, so it is not a linear image of the
            # CC parameters at all and carries neither a vector nor a residual
            # column. eQuilibrator accumulates its own reactions over
            # ``items(protons=False)`` for the same reason. Skipping it here IS
            # the M4 fix in the correlated basis.
            if _is_proton(met):
                continue
            sparse = met.thermo.get("cc_compound_vector")
            if isinstance(sparse, dict) and "i" in sparse and "v" in sparse:
                accumulate_sparse(x_r, sparse, float(stoich_coeff))
            else:
                # eQuilibrator's residual block: one shared column per compound
                # CC cannot represent, holding this reaction's net coefficient.
                # It cancels when the compound appears on both sides (or in two
                # compartments), and otherwise carries rmse_inf into σ.
                key = species_key(met)
                residual[key] = residual.get(key, 0.0) + float(stoich_coeff)
                residual_met_ids.add(met.id)
            for step, weight in (met.thermo.get("transform_step_unc") or {}).items():
                col = f"{species_key(met)}|{step}"
                transform[col] = transform.get(col, 0.0) + float(stoich_coeff) * float(
                    weight
                )

    for met, stoich_coeff in reaction.metabolites.items():
        dg_prime_f_i_val = met.thermo.get("dG_prime_o_f")
        dg_prime_f_unc_i_val = met.thermo.get("dG_prime_o_f_unc")
        is_undefined = met.thermo.get("is_major_species_undefined", True)

        # Protons have Δ_f G'°_f = 0 by definition in transformed Gibbs
        # energies, and therefore ZERO uncertainty: ΔfG'°(H⁺) ≡ 0 is a
        # convention, not a measurement, so it carries no error bar. The
        # pH dependence enters through the Legendre transform (the
        # per-compartment Δ_f G'_o_f of every other species) and through
        # the LC_H⁺ pinning at the MILP layer — not through σ(H⁺).
        #
        # Both locals are overwritten here, BEFORE the two guards below
        # read them. That matters: eQuilibrator ships the proton with
        # dG_prime_o_f = dG_prime_o_f_unc = BIGM_DG (3000.0), the
        # "unknown" sentinel. Without this overwrite the value guard
        # would mark every proton-containing reaction undefined and the
        # uncertainty guard would drive its σ to BIGM_DG. After the
        # overwrite neither sentinel is reachable for a proton.
        is_proton = _is_proton(met)
        if is_proton:
            dg_prime_f_i_val = 0.0
            dg_prime_f_unc_i_val = 0.0
            is_undefined = False

        if use_correlated_sigma and met.id in residual_met_ids:
            # Its Δ_f G'° is unknown, so it contributes 0 to the mean — exactly
            # what ``Preprocessor.get_reaction_prediction`` does when it moves a
            # compound into the residual. The residual column already recorded
            # above is what says the mean is only trustworthy if that unknown
            # cancels; if it does not, σ carries rmse_inf and the reaction is
            # dropped downstream.
            continue

        if (
            is_undefined
            or dg_prime_f_i_val is None
            or abs(dg_prime_f_i_val - BIGM_DG) < EPSILON
        ):
            has_undefined_met_thermo = True
            cc_coverage = COVERAGE_INCOMPLETE
            logger.debug(
                f"Reaction {reaction.id} has met {met.id} with undefined thermo (dG'f={dg_prime_f_i_val})."
            )
            break

        dg_prime_f_i_quant = (
            Q_(dg_prime_f_i_val, ENERGY_UNIT) if PINT_AVAILABLE else dg_prime_f_i_val
        )
        dg_prime_o_r_sum = dg_prime_o_r_sum + (stoich_coeff * dg_prime_f_i_quant)

        # The ``and not is_proton`` clause that used to guard this branch
        # skipped it for exactly the case whose uncertainty had just been
        # set to zero above, so ``current_unc_quant`` kept the 4 kJ/mol
        # default and every proton added (stoich × 4)² to the variance.
        # On e_coli_core that inflated σ on 35 of 75 internal reactions
        # (median 1.86×, max 9.13× — ATPS4r 20.121 → 2.204 kJ/mol).
        current_unc_quant = default_unc_reaction
        if dg_prime_f_unc_i_val is not None:
            if abs(dg_prime_f_unc_i_val - BIGM_DG) < EPSILON:
                dg_prime_o_r_unc_sq_sum = (
                    Q_(BIGM_DG**2, ENERGY_SQ_UNIT) if PINT_AVAILABLE else BIGM_DG**2
                )
                # Only the *quadrature* σ is lost here. This metabolite has a
                # Component-Contribution vector (a metabolite without one never
                # reaches this line), so the correlated σ is still fully
                # determined and ``cc_coverage`` stays as it was.
                quadrature_is_bigm = True
                if not use_correlated_sigma:
                    break
                continue
            current_unc_quant = (
                Q_(dg_prime_f_unc_i_val, ENERGY_UNIT)
                if PINT_AVAILABLE
                else dg_prime_f_unc_i_val
            )

        term_to_add = (stoich_coeff * current_unc_quant) ** 2
        dg_prime_o_r_unc_sq_sum = dg_prime_o_r_unc_sq_sum + term_to_add

    if has_undefined_met_thermo:
        if correlated_details is not None:
            _fill_correlated_details(
                correlated_details,
                x_r=x_r,
                residual=residual,
                transform=transform,
                coverage=COVERAGE_INCOMPLETE,
                sigma_quadrature=BIGM_DG,
                rmse_inf_kj=rmse_inf_kj,
                sigma_floor_kj=sigma_floor_kj,
            )
        return BIGM_DG, BIGM_DG

    # Transport correction, part 1 of 2: the electrical work F·Σ_i ν_i z_i ψ_i,
    # computed by ``_membrane_potential_work_kj`` above. Part 2, the proton-bath
    # term, follows it.
    #
    # This term used to be inverted, and the correlated basis is what exposed
    # it: under the scalar path COBALT2tpp had σ = BIGM (cobalt has no
    # Component-Contribution vector) and was dropped before any constraint was
    # emitted, so the wrong number never reached the MILP. On iML1515 with the
    # curated ``models/e_coli/e_coli_core/compartments.json`` (which
    # ``_load_compartment_data`` reduces to ψ_c = −150 mV, ψ_p = ψ_e = 0):
    #
    #   COBALT2tpp  cobalt2_p → cobalt2_c, a bare Co²⁺ uniport whose chemistry
    #               cancels exactly (correlated σ = 0.000000). A cation entering
    #               a compartment held 150 mV negative is favourable, and the
    #               engine now returns Δ_r G'° = 2 × 96.485 × (−0.150) =
    #               **−28.9456** kJ/mol where it used to return +28.9456.
    #   ATPS4rpp    ``adp_c + pi_c + 4 h_p ⇌ atp_c + h2o_c + 3 h_c`` moves four
    #               elementary charges p → c (the cytosol side goes from −5 to
    #               −1), so its electrical work is 4 × 96.485 × (−0.150) =
    #               −57.891 kJ/mol, not the +57.891 it used to carry. Only three
    #               *free* protons appear in the cytosol; the fourth crosses the
    #               membrane and is then consumed by the phosphorylation
    #               chemistry, so it still does its full electrical work.
    #
    # Before the work is computed, the reaction has to have a Δ_r G'° at all.
    # ψ has an arbitrary zero, so a reaction the model does not conserve charge
    # in has a *family* of Δ_r G'° indexed by that convention rather than one
    # number — the exact counterpart of the H-balance refusal below, and refused
    # the same way. See ``_charge_balance_refusal``.
    if compartment_potential_mv:
        charge_imbalance = _charge_balance_refusal(reaction, compartment_potential_mv)
        if charge_imbalance is not None:
            logger.warning(
                "Reaction %s does not conserve charge under the model's own "
                "annotation (Σ ν z = %+.4g), so it has no defined Δ_r G'°: the "
                "electrical work F·Σ ν z ψ moves with the arbitrary zero of ψ "
                "(here by %+.4g kJ/mol per volt of reference shift). Refusing "
                "its Δ_r G'°; curate the reaction's charges to restore it.",
                reaction.id,
                charge_imbalance,
                FARADAY_KJ_PER_VOLT_MOL * charge_imbalance,
            )
            if correlated_details is not None:
                _fill_correlated_details(
                    correlated_details,
                    x_r=x_r,
                    residual=residual,
                    transform=transform,
                    coverage=COVERAGE_INCOMPLETE,
                    sigma_quadrature=BIGM_DG,
                    rmse_inf_kj=rmse_inf_kj,
                    sigma_floor_kj=sigma_floor_kj,
                )
            return BIGM_DG, BIGM_DG
        transport_dg_kj = _membrane_potential_work_kj(
            reaction, compartment_potential_mv
        )
        if abs(transport_dg_kj) > 0:
            if PINT_AVAILABLE:
                dg_prime_o_r_sum = dg_prime_o_r_sum + Q_(transport_dg_kj, ENERGY_UNIT)
            else:
                dg_prime_o_r_sum = dg_prime_o_r_sum + transport_dg_kj

    # Transport correction, part 2 of 2: the proton-bath term
    # ``− R T ln(10) Σ_i ν_i h_i pH_c(i)``. Applied over the same metabolite set
    # that built the mean above — under ``use_correlated_sigma`` a residual
    # metabolite contributes no Δ_f G'° to the sum, so it has no bath offset in
    # the sum either, and correcting it would introduce the error rather than
    # remove it.
    #
    # ``nan`` is ``_legendre_ph_frame_kj`` saying the term is undefined for this
    # reaction: an unknown compartment pH, a metabolite with no trustworthy
    # hydrogen count, or a reaction that is not H-balanced under its own
    # formulas. There is no more-conservative fallback to reach for — the
    # absolute form needs no reference and no identity pairing, so a pairing
    # rule would not be more careful, it would be a second, different function
    # of the same reaction, and three functions for three classes of reaction
    # cannot be one potential. Refuse instead, the way an undefined Δ_f G'° is
    # refused.
    if compartment_ph:
        ph_frame_kj = _legendre_ph_frame_kj(
            reaction,
            compartment_ph,
            temperature_k,
            frozenset(residual_met_ids) if use_correlated_sigma else frozenset(),
        )
        if math.isnan(ph_frame_kj):
            if correlated_details is not None:
                _fill_correlated_details(
                    correlated_details,
                    x_r=x_r,
                    residual=residual,
                    transform=transform,
                    coverage=COVERAGE_INCOMPLETE,
                    sigma_quadrature=BIGM_DG,
                    rmse_inf_kj=rmse_inf_kj,
                    sigma_floor_kj=sigma_floor_kj,
                )
            return BIGM_DG, BIGM_DG
        if abs(ph_frame_kj) > 0:
            if PINT_AVAILABLE:
                dg_prime_o_r_sum = dg_prime_o_r_sum + Q_(ph_frame_kj, ENERGY_UNIT)
            else:
                dg_prime_o_r_sum = dg_prime_o_r_sum + ph_frame_kj

    final_unc_val = Q_(BIGM_DG, ENERGY_UNIT) if PINT_AVAILABLE else BIGM_DG

    if PINT_AVAILABLE and isinstance(dg_prime_o_r_unc_sq_sum, ureg.Quantity):
        bigm_sq_quant = Q_(BIGM_DG**2, ENERGY_SQ_UNIT)
        if abs(dg_prime_o_r_unc_sq_sum.m - bigm_sq_quant.m) > EPSILON:
            try:
                val_to_sqrt_mag = dg_prime_o_r_unc_sq_sum.m
                val_to_sqrt_mag = max(val_to_sqrt_mag, 0)
                final_unc_val = Q_(math.sqrt(val_to_sqrt_mag), ENERGY_UNIT)
            except Exception as e:
                logger.exception(
                    f"Error calculating uncertainty sqrt for {reaction.id} with pint: {e}"
                )
                final_unc_val = Q_(BIGM_DG, ENERGY_UNIT)
    elif not PINT_AVAILABLE and abs(dg_prime_o_r_unc_sq_sum - BIGM_DG**2) > EPSILON:
        with contextlib.suppress(ValueError):
            final_unc_val = math.sqrt(max(0, dg_prime_o_r_unc_sq_sum))

    dg_out = dg_prime_o_r_sum.m if PINT_AVAILABLE else dg_prime_o_r_sum
    unc_out = final_unc_val.m if PINT_AVAILABLE else final_unc_val
    if quadrature_is_bigm:
        unc_out = BIGM_DG

    details = correlated_details if correlated_details is not None else {}
    if want_correlated:
        _fill_correlated_details(
            details,
            x_r=x_r,
            residual=residual,
            transform=transform,
            coverage=cc_coverage,
            sigma_quadrature=float(unc_out),
            rmse_inf_kj=rmse_inf_kj,
            sigma_floor_kj=sigma_floor_kj,
        )

    if use_correlated_sigma and details.get("sigma_correlated") is not None:
        return dg_out, float(details["sigma_correlated"])
    return dg_out, unc_out


def _fill_correlated_details(
    details: dict[str, Any],
    *,
    x_r: dict[int, float],
    coverage: str,
    sigma_quadrature: float,
    rmse_inf_kj: float,
    sigma_floor_kj: float | None,
    residual: dict[str, float] | None = None,
    transform: dict[str, float] | None = None,
) -> None:
    """Populate the ``correlated_details`` out-dict; never raises into the caller.

    A correlated σ is reported only when ``coverage == "complete"``: a partially
    accumulated ``x_r`` is not a reaction vector, and normalising one would
    invent a number.
    """
    from .cc_basis import correlated_sigma, default_sigma_floor_kj

    # Coefficients that cancelled to zero are dropped: they are not columns,
    # and keeping them would widen the shared basis with all-zero directions.
    residual = {k: v for k, v in (residual or {}).items() if abs(v) > EPSILON}
    transform = {k: v for k, v in (transform or {}).items() if abs(v) > EPSILON}

    details["x_r"] = dict(x_r)
    details["residual"] = residual
    details["transform"] = transform
    details["coverage"] = coverage
    details["sigma_quadrature"] = sigma_quadrature
    details["rmse_inf_kj"] = rmse_inf_kj
    details["sigma_correlated_raw"] = None
    details["sigma_correlated"] = None
    details["sigma_floor_kj"] = sigma_floor_kj
    details["error"] = None

    if coverage != COVERAGE_COMPLETE:
        return
    try:
        floor = (
            default_sigma_floor_kj() if sigma_floor_kj is None else float(sigma_floor_kj)
        )
        raw, floored = correlated_sigma(
            x_r,
            rmse_inf_kj=rmse_inf_kj,
            sigma_floor_kj=floor,
            residual=residual,
            transform=transform,
        )
    except Exception as exc:  # noqa: BLE001 — CC basis may be unavailable
        details["error"] = f"{exc.__class__.__name__}: {exc}"
        logger.debug("correlated σ unavailable: %s", details["error"])
        return
    details["sigma_floor_kj"] = floor
    details["sigma_correlated_raw"] = raw
    details["sigma_correlated"] = floored
