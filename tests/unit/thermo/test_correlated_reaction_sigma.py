"""``calculate_dg_prime_o_reaction``'s correlated-uncertainty accumulation.

Covers the reaction-level half of the multiTFA-style treatment: that ``x_r``
accumulates with stoichiometry, that protons are excluded from it exactly as
they are excluded from the scalar σ, and — the reason the whole thing exists —
that a reaction and its reverse cancel to zero instead of keeping two
independent error bars.
"""

from __future__ import annotations

from typing import Any

import pytest

from stoika.thermo import calculations as calc, cc_basis as CB
from stoika.utils.numerics import BIGM_DG


class _Met:
    def __init__(
        self,
        met_id: str,
        *,
        dgf: float = -100.0,
        unc: float = 2.0,
        vector: dict[str, list[float]] | None = None,
        formula: str = "C6H12O6",
    ) -> None:
        self.id = met_id
        self.formula = formula
        self.annotation: dict[str, Any] = {}
        self.compartment = "c"
        self.thermo: dict[str, Any] = {
            "dG_prime_o_f": dgf,
            "dG_prime_o_f_unc": unc,
            "is_major_species_undefined": False,
            "cc_compound_vector": vector,
            "cc_vector_status": "ok" if vector else "undecomposable",
        }


class _Rxn:
    def __init__(self, rxn_id: str, metabolites: dict[_Met, float]) -> None:
        self.id = rxn_id
        self.metabolites = metabolites


def _v(*pairs: tuple[int, float]) -> dict[str, list[float]]:
    return {"i": [p[0] for p in pairs], "v": [p[1] for p in pairs]}


def _needs_basis() -> bool:
    try:
        CB.load_cc_basis()
    except Exception:  # noqa: BLE001
        return False
    return True


needs_real_basis = pytest.mark.skipif(
    not _needs_basis(),
    reason="eQuilibrator cc_params.npz not present in ~/.cache/equilibrator",
)


def test_default_call_is_unchanged_and_asks_for_no_basis() -> None:
    """Omitting ``correlated_details`` must leave the historic path untouched."""
    a = _Met("a_c", dgf=-100.0, unc=3.0, vector=_v((0, 1.0)))
    b = _Met("b_c", dgf=-40.0, unc=4.0, vector=_v((1, 1.0)))

    dg, unc = calc.calculate_dg_prime_o_reaction(_Rxn("R", {a: -1.0, b: 1.0}), 298.15)

    assert dg == pytest.approx(60.0)
    assert unc == pytest.approx(5.0)  # sqrt(3^2 + 4^2), the quadrature rule


def test_x_r_accumulates_with_stoichiometry() -> None:
    a = _Met("a_c", vector=_v((0, 1.0), (5, 2.0)))
    b = _Met("b_c", vector=_v((5, 1.0)))
    details: dict[str, Any] = {}

    calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, b: 3.0}), 298.15, correlated_details=details
    )

    assert details["coverage"] == CB.COVERAGE_COMPLETE
    assert details["x_r"] == {0: -1.0, 5: 1.0}  # -1*2 + 3*1


@pytest.mark.parametrize("proton_id", ["h_c", "h_p", "h_e"])
def test_protons_contribute_nothing_to_x_r(proton_id: str) -> None:
    """The M4 fix, in the correlated basis.

    eQuilibrator accumulates its own reactions over ``items(protons=False)``.
    A proton carrying a vector here would put uncertainty back on every
    proton-moving reaction, which is exactly what commit d395853c removed.
    """
    a = _Met("a_c", vector=_v((0, 1.0)))
    # Give the proton a vector so the test would fail loudly if it were used.
    h = _Met(proton_id, vector=_v((9, 1.0)), formula="H")
    details: dict[str, Any] = {}

    calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, h: 2.0}), 298.15, correlated_details=details
    )

    assert details["x_r"] == {0: -1.0}
    assert 9 not in details["x_r"]


def test_a_reaction_and_its_reverse_cancel_to_the_zero_vector() -> None:
    """The SUCDi + FRD7 case in miniature: quadrature cannot do this."""
    a = _Met("a_c", unc=3.0, vector=_v((0, 1.0)))
    b = _Met("b_c", unc=4.0, vector=_v((1, 1.0)))
    fwd, rev = {}, {}

    _, unc_f = calc.calculate_dg_prime_o_reaction(
        _Rxn("F", {a: -1.0, b: 1.0}), 298.15, correlated_details=fwd
    )
    _, unc_r = calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: 1.0, b: -1.0}), 298.15, correlated_details=rev
    )

    loop = dict(fwd["x_r"])
    for i, v in rev["x_r"].items():
        loop[i] = loop.get(i, 0.0) + v

    assert all(abs(v) < 1e-12 for v in loop.values())
    # Both legs keep a full independent error bar under quadrature.
    assert unc_f == pytest.approx(5.0)
    assert unc_r == pytest.approx(5.0)


def test_a_metabolite_without_a_vector_goes_into_the_residual_block() -> None:
    """No Component-Contribution vector is not a coverage gap — it is a residual.

    eQuilibrator's own ``get_reaction_prediction`` moves such a compound into a
    residual reaction and gives it a shared column weighted ``rmse_inf``. That
    is what lets the unknown cancel; before the residual block existed, this
    reaction came back ``incomplete`` and never reached the correlated path.
    """
    a = _Met("a_c", vector=_v((0, 1.0)))
    b = _Met("b_c", vector=None)
    details: dict[str, Any] = {}

    calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, b: 1.0}), 298.15, correlated_details=details
    )

    assert details["coverage"] == CB.COVERAGE_COMPLETE
    assert details["residual"] == {"b": 1.0}
    assert details["x_r"] == {0: -1.0}


def test_an_unknown_compound_on_both_sides_cancels_out_of_the_residual() -> None:
    """The point of the residual block: an unknown that cancels costs nothing.

    ``b`` has no Component-Contribution vector and appears on both sides. Keyed
    by species — the metabolite id with its compartment stripped — the two
    coefficients cancel, so no residual column survives and no ``rmse_inf``
    reaches σ. That is the convention: undecomposable *and* unresolved
    metabolites are both keyed by decompartmented id.
    """
    a = _Met("a_c", vector=_v((0, 1.0)))
    b_in = _Met("b_c", vector=None)
    b_out = _Met("b_p", vector=None)
    b_out.compartment = "p"
    details: dict[str, Any] = {}

    calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, b_in: -1.0, b_out: 1.0}), 298.15,
        correlated_details=details,
    )

    assert details["coverage"] == CB.COVERAGE_COMPLETE
    assert details["residual"] == {}


def test_undefined_thermo_still_reports_the_coverage_gap() -> None:
    a = _Met("a_c", vector=_v((0, 1.0)))
    b = _Met("b_c", dgf=BIGM_DG, vector=_v((1, 1.0)))
    details: dict[str, Any] = {}

    dg, unc = calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, b: 1.0}), 298.15, correlated_details=details
    )

    assert (dg, unc) == (BIGM_DG, BIGM_DG)
    assert details["coverage"] == CB.COVERAGE_INCOMPLETE


@needs_real_basis
def test_identical_vectors_on_opposite_sides_give_exactly_zero_sigma() -> None:
    """Cancellation is exact, and the default floor no longer hides it.

    Quadrature still reports sqrt(3² + 4²) for the same reaction, which is the
    whole disagreement.
    """
    a = _Met("a_c", unc=3.0, vector=_v((0, 1.0)))
    b = _Met("b_c", unc=4.0, vector=_v((0, 1.0)))
    details: dict[str, Any] = {}

    _, unc = calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, b: 1.0}), 298.15, correlated_details=details
    )

    assert unc == pytest.approx(5.0)
    assert details["sigma_quadrature"] == pytest.approx(5.0)
    assert details["sigma_correlated_raw"] == pytest.approx(0.0, abs=1e-12)
    assert details["sigma_correlated"] == pytest.approx(0.0, abs=1e-12)
    assert details["sigma_floor_kj"] == pytest.approx(0.0)


@needs_real_basis
def test_the_phase_one_floor_can_be_switched_back_on() -> None:
    """``RMSE_rc`` is still reachable, as an explicit choice rather than a default."""
    a = _Met("a_c", unc=3.0, vector=_v((0, 1.0)))
    b = _Met("b_c", unc=4.0, vector=_v((0, 1.0)))
    details: dict[str, Any] = {}

    calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, b: 1.0}), 298.15,
        correlated_details=details,
        sigma_floor_kj=CB.rmse_rc_floor_kj(),
    )

    assert details["sigma_correlated"] == pytest.approx(CB.RMSE_RC_REFERENCE_KJ)


@needs_real_basis
def test_the_floor_can_be_switched_off() -> None:
    a = _Met("a_c", vector=_v((0, 1.0)))
    b = _Met("b_c", vector=_v((0, 1.0)))
    details: dict[str, Any] = {}

    calc.calculate_dg_prime_o_reaction(
        _Rxn("R", {a: -1.0, b: 1.0}), 298.15,
        correlated_details=details, sigma_floor_kj=0.0,
    )

    assert details["sigma_correlated"] == pytest.approx(0.0, abs=1e-12)
