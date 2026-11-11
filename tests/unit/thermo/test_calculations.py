# tests/unit/thermo/test_calculations.py
"""
Thermodynamic calculation tests.

Historically this file compared stoika against a binary pickle of legacy
pyTFA outputs. The pickle (`tests/data/pytfa_original_results.pkl`) targeted
the now-removed "replication" path. Phase 2 of the 2026-05-12 audit replaces
it with a textbook-anchored validation harness — see
``scripts/legacy_comparison/run_mebook_validation.py`` and
``docs/legacy_comparison/mebook_validation_methodology.md``.

The tests below shell out to the harness as a subprocess (cleaner module
boundary than ``importlib.util`` — the harness's dataclass imports otherwise
break when loaded under an anonymous module name).
"""
import json
import subprocess
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Callable

import pytest

if TYPE_CHECKING:
    from stoika.core.metabolite import StoikaMetabolite
    from stoika.core.reaction import StoikaReaction

REPO_ROOT = Path(__file__).resolve().parents[3]
HARNESS_PATH = (
    REPO_ROOT / "scripts" / "legacy_comparison" / "run_mebook_validation.py"
)








# --- membrane-potential work ---------------------------------------------------
#
# These run on the CURATED orientation -- psi_c = -150 mV, psi_p = psi_e = 0, what
# ``models/e_coli/e_coli_core/compartments.json`` reduces to and what every production run
# is handed. The MEbook harness above used to be the only check on this term and
# it fed in the negated potentials, so an inverted sign inside
# ``calculate_dg_prime_o_reaction`` cancelled against an inverted input and the
# harness passed while production ran backwards on every charge-transporting
# reaction. Anything that pins this term must therefore pin the orientation too.

PSI_ECOLI_MV = {"c": -150.0, "p": 0.0, "e": 0.0}


def _met(
    met_id: str, *, charge: int, compartment: str, formula: str = "X"
) -> "StoikaMetabolite":  # noqa: F821
    from stoika.core.metabolite import StoikaMetabolite

    m = StoikaMetabolite(id_=met_id, formula=formula, charge=charge,
                            compartment=compartment)
    return m


def _rxn(rxn_id: str, stoich: dict) -> "StoikaReaction":  # noqa: F821
    from stoika.core.reaction import StoikaReaction

    r = StoikaReaction(id_=rxn_id)
    r.add_metabolites(stoich)
    return r


@pytest.mark.parametrize(
    "name, stoich, expected_kj",
    [
        # Co2+ uniport into the cytosol. Two positive charges falling through
        # -150 mV is favourable: 2 * 96.485 * (-0.150).
        (
            "COBALT2tpp",
            lambda: {
                _met("cobalt2_p", charge=2, compartment="p", formula="Co"): -1.0,
                _met("cobalt2_c", charge=2, compartment="c", formula="Co"): +1.0,
            },
            -28.9456,
        ),
        # ATP synthase. Four elementary charges cross p -> c even though only
        # three free protons appear in the cytosol -- the fourth is consumed by
        # ADP + Pi + H+ -> ATP + H2O after crossing.
        (
            "ATPS4rpp",
            lambda: {
                _met("adp_c", charge=-3, compartment="c"): -1.0,
                _met("pi_c", charge=-2, compartment="c"): -1.0,
                _met("h_p", charge=1, compartment="p", formula="H"): -4.0,
                _met("atp_c", charge=-4, compartment="c"): +1.0,
                _met("h2o_c", charge=0, compartment="c", formula="H2O"): +1.0,
                _met("h_c", charge=1, compartment="c", formula="H"): +3.0,
            },
            -57.8912,
        ),
        # NADH dehydrogenase, the mirror image: four protons are taken from the
        # cytosol but only three reach the periplasm, so three charges cross.
        # An identity match on max(4, 3) would say four and overstate by 14.47.
        (
            "NADH16pp",
            lambda: {
                _met("h_c", charge=1, compartment="c", formula="H"): -4.0,
                _met("nadh_c", charge=-2, compartment="c"): -1.0,
                _met("q8_c", charge=0, compartment="c"): -1.0,
                _met("h_p", charge=1, compartment="p", formula="H"): +3.0,
                _met("nad_c", charge=-1, compartment="c"): +1.0,
                _met("q8h2_c", charge=0, compartment="c"): +1.0,
            },
            +43.4184,
        ),
        # Electroneutral Na+/H+ antiport: the two charges cancel exactly.
        (
            "NAt3pp",
            lambda: {
                _met("na1_p", charge=1, compartment="p", formula="Na"): -1.0,
                _met("h_c", charge=1, compartment="c", formula="H"): -1.0,
                _met("na1_c", charge=1, compartment="c", formula="Na"): +1.0,
                _met("h_p", charge=1, compartment="p", formula="H"): +1.0,
            },
            0.0,
        ),
        # PTS group translocation. Nothing matches by identity across the
        # membrane -- glucosamine arrives phosphorylated -- yet one positive
        # charge really does cross into the cytosol.
        (
            "GAMptspp",
            lambda: {
                _met("gam_p", charge=1, compartment="p"): -1.0,
                _met("pep_c", charge=-3, compartment="c"): -1.0,
                _met("gam6p_c", charge=-1, compartment="c"): +1.0,
                _met("pyr_c", charge=-1, compartment="c"): +1.0,
            },
            -14.4728,
        ),
    ],
)
def test_membrane_potential_work_on_curated_potentials(
    name: str, stoich: Callable[[], dict], expected_kj: float
) -> None:
    from stoika.thermo.calculations import _membrane_potential_work_kj

    got = _membrane_potential_work_kj(_rxn(name, stoich()), PSI_ECOLI_MV)
    assert got == pytest.approx(expected_kj, abs=1e-3)


def test_membrane_potential_work_is_reference_invariant() -> None:
    """Shifting every compartment by the same offset must change nothing.

    yeast9's curated potentials sit near -2700 mV rather than near zero, so a
    term that depended on the offset would be wrong there by hundreds of kJ/mol.
    """
    from stoika.thermo.calculations import _membrane_potential_work_kj

    stoich = {
        _met("h_p", charge=1, compartment="p", formula="H"): -4.0,
        _met("adp_c", charge=-3, compartment="c"): -1.0,
        _met("pi_c", charge=-2, compartment="c"): -1.0,
        _met("atp_c", charge=-4, compartment="c"): +1.0,
        _met("h2o_c", charge=0, compartment="c", formula="H2O"): +1.0,
        _met("h_c", charge=1, compartment="c", formula="H"): +3.0,
    }
    rxn = _rxn("ATPS4rpp", stoich)
    shifted = {k: v - 2700.0 for k, v in PSI_ECOLI_MV.items()}
    assert _membrane_potential_work_kj(rxn, shifted) == pytest.approx(
        _membrane_potential_work_kj(rxn, PSI_ECOLI_MV), abs=1e-6
    )


def test_membrane_potential_work_vanishes_on_an_internal_loop() -> None:
    """The term is a linear functional of the stoichiometry, so loops cancel.

    ``F * sum_i nu_i z_i psi_i`` is ``F * (z .* psi)^T`` applied to the reaction's
    column of S, so any combination of reactions that sums to the zero column --
    an internal loop -- gets exactly zero total membrane work. That is what lets
    the loop law close on the central values; the old identity-matched estimate
    was not linear in S and left -57.89 kJ/mol on one e_coli_core loop.
    """
    from stoika.thermo.calculations import _membrane_potential_work_kj

    h_c = _met("h_c", charge=1, compartment="c", formula="H")
    h_p = _met("h_p", charge=1, compartment="p", formula="H")
    na_c = _met("na1_c", charge=1, compartment="c", formula="Na")
    na_p = _met("na1_p", charge=1, compartment="p", formula="Na")

    # H+ in, Na+ out, then Na+ in, H+ out: a two-reaction cycle.
    fwd = _rxn("SYM", {h_p: -1.0, na_c: -1.0, h_c: +1.0, na_p: +1.0})
    rev = _rxn("ANTI", {na_p: -1.0, h_c: -1.0, na_c: +1.0, h_p: +1.0})
    total = (
        _membrane_potential_work_kj(fwd, PSI_ECOLI_MV)
        + _membrane_potential_work_kj(rev, PSI_ECOLI_MV)
    )
    assert total == pytest.approx(0.0, abs=1e-9)
