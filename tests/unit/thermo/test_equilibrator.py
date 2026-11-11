"""Unit tests for ``stoika.thermo.equilibrator``.

These tests mock ``ComponentContribution``, ``create_compound_cache_from_zenodo``,
and ``map_cobra_metabolites`` so they neither hit the network nor touch the
~200 MB on-disk eQuilibrator cache. The smoke test against a real cache lives
in ``tests/integration/test_equilibrator_smoke.py``.
"""

from __future__ import annotations

import json
from typing import Any
from unittest.mock import MagicMock, patch

import cobra
import pytest

from stoika.thermo.equilibrator import build_thermo_data_from_equilibrator
from stoika.utils.numerics import BIGM_DG


def _make_model(charges: dict[str, int | None]) -> cobra.Model:
    """Build a minimal cobra model with the requested metabolite IDs and charges."""
    m = cobra.Model("test")
    for met_id, charge in charges.items():
        met = cobra.Metabolite(met_id, name=f"name of {met_id}", formula="C6H12O6")
        met.charge = charge
        m.add_metabolites([met])
    return m


def _make_identifier(namespace_accession: str) -> MagicMock:
    """Stand-in for an eQuilibrator ``CompoundIdentifier`` ORM row."""
    namespace, _, accession = namespace_accession.partition(":")
    ident = MagicMock()
    ident.registry.namespace = namespace
    ident.accession = accession
    return ident


def _make_microspecies(
    charge: int, n_h: int, n_mg: int, ddg_over_rt: float | None, *, is_major: bool = False
) -> MagicMock:
    """Stand-in for an ``equilibrator_cache.models.CompoundMicrospecies`` row."""
    ms = MagicMock(
        spec=["charge", "number_protons", "number_magnesiums", "ddg_over_rt", "is_major"]
    )
    ms.charge = charge
    ms.number_protons = n_h
    ms.number_magnesiums = n_mg
    ms.ddg_over_rt = ddg_over_rt
    ms.is_major = is_major
    return ms


def _make_compound(
    cid: str,
    *,
    n_h: int = 12,
    pkas: list[float] | None = None,
    mass: float = 180.0,
    formula: str = "C6H12O6",
    identifiers: list[str] | None = None,
    microspecies: list[MagicMock] | None = None,
) -> MagicMock:
    """Build a stand-in for an ``equilibrator_cache.models.Compound``.

    ``microspecies=None`` models a compound ChemAxon never analysed, which is
    what ``Compound.can_be_transformed()`` returning False means.
    """
    c = MagicMock(
        spec=[
            "id",
            "atom_bag",
            "dissociation_constants",
            "formula",
            "mass",
            "identifiers",
            "microspecies",
            "can_be_transformed",
        ]
    )
    c.id = cid
    c.atom_bag = {"H": n_h, "C": 6, "O": 6}
    c.dissociation_constants = list(pkas) if pkas else []
    c.formula = formula
    c.mass = mass
    c.identifiers = [_make_identifier(s) for s in (identifiers or [])]
    c.microspecies = list(microspecies or [])
    c.can_be_transformed.side_effect = lambda: bool(c.microspecies)
    return c


def _make_formation(mu_kj: float, sigma_fin_kj: float = 1.0) -> tuple:
    """Stand-in for the ``(mu, sigma_fin, sigma_inf)`` triple from ``standard_dg_formation``.

    Uses a 1-element vector for each sigma so quadrature collapses cleanly:
    ``sqrt(sigma_fin_kj**2 + (0 * rmse_inf)**2) == sigma_fin_kj``.
    """
    import numpy as np

    return (
        mu_kj,
        np.array([sigma_fin_kj], dtype=float),
        np.array([0.0], dtype=float),
    )


@pytest.fixture
def patched_equilibrator() -> Any:
    """Patch every external eQuilibrator call site inside the builder.

    Yields a tuple of ``(cc_instance, compound_map_box, measurements_box)`` so
    the test can configure what the mocked map returns and what the mocked
    ``standard_dg_prime`` produces per call.
    """
    with (
        patch("equilibrator_cache.create_compound_cache_from_zenodo") as ccache_factory,
        patch("equilibrator_api.ComponentContribution") as cc_cls,
        patch("equilibrator_cache.compatibility.map_cobra_metabolites") as map_fn,
        patch("equilibrator_api.Q_") as q_cls,
    ):
        ccache_factory.return_value = MagicMock(name="ccache")
        cc_instance = MagicMock(name="cc")
        cc_cls.return_value = cc_instance
        q_cls.side_effect = lambda *a, **kw: MagicMock(name="Q", args=a, kw=kw)

        compound_map_box: dict[str, MagicMock] = {}
        measurements_box: dict[str, Any] = {}

        map_fn.side_effect = lambda cache, mets: dict(compound_map_box)

        def fake_formation(compound: Any) -> Any:
            outcome = measurements_box[compound.id]
            if isinstance(outcome, Exception):
                raise outcome
            return outcome

        cc_instance.standard_dg_formation.side_effect = fake_formation
        yield cc_instance, compound_map_box, measurements_box


def test_top_level_shape(patched_equilibrator: Any) -> None:
    cc, compound_map, measurements = patched_equilibrator
    model = _make_model({"glc__D_c": 0})
    compound_map["glc__D_c"] = _make_compound("eq_glc", n_h=12, pkas=[3.1, 12.4])
    measurements["eq_glc"] = _make_formation(-915.9, 1.2)

    result = build_thermo_data_from_equilibrator(model)

    assert set(result) == {
        "name",
        "units",
        "cues",
        "conditions",
        "cc_basis",
        "microspecies_source",
        "metabolites",
    }
    assert result["name"] == "eQuilibrator"
    assert result["units"] == "kj/mol"
    assert result["cues"] == {}
    assert isinstance(result["metabolites"], dict)
    assert "glc__D_c" in result["metabolites"]
    assert set(result["conditions"]) >= {
        "p_h",
        "ionic_strength_m",
        "p_mg",
        "temperature_k",
        "rmse_inf_kj",
    }
    # The patched ComponentContribution cannot hand back a real compound
    # vector, so no vector was stored and the provenance block must be absent
    # rather than claim a basis nothing was written against.
    assert result["cc_basis"] is None
    # Same rule for the microspecies block: this compound was built without a
    # table, so there is nothing for a provenance block to describe.
    assert result["microspecies_source"] is None


def test_success_entry_fields(patched_equilibrator: Any) -> None:
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"glc__D_c": -1})
    compound_map["glc__D_c"] = _make_compound(
        "eq_glc",
        n_h=11,
        pkas=[3.1, 12.4],
        identifiers=["kegg:C00031", "chebi:17234"],
        mass=180.16,
    )
    measurements["eq_glc"] = _make_formation(-915.9, 1.2)

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["glc__D_c"]

    assert entry["id"] == "glc__D_c"
    assert entry["error"] == "Nil"
    assert entry["deltaGf_std"] == pytest.approx(-915.9)
    assert entry["deltaGf_err"] == pytest.approx(1.2)
    assert entry["pKa"] == [3.1, 12.4]
    assert entry["nH_std"] == 11
    assert entry["charge_std"] == -1
    assert entry["struct_cues"] is None
    assert entry["mass_std"] == pytest.approx(180.16)
    assert entry["other_names"] == ["kegg:C00031", "chebi:17234"]
    # struct_cues stays free for the legacy SEED group decomposition; the
    # Component-Contribution vector lives in its own field.
    assert "cc_compound_vector" in entry
    assert "cc_vector_status" in entry


def test_unresolved_compound_records_not_attempted(patched_equilibrator: Any) -> None:
    """A metabolite that resolves to no Compound never had a vector asked for.

    This must stay distinguishable from "the compound resolved but Component
    Contribution cannot decompose it" — the two are different data gaps.
    """
    _, compound_map, _measurements = patched_equilibrator
    model = _make_model({"weirdo_c": 0})

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["weirdo_c"]

    assert entry["cc_vector_status"] == "not_attempted"
    assert entry["cc_compound_vector"] is None


def test_undecomposable_compound_is_recorded_as_such(patched_equilibrator: Any) -> None:
    """``get_compound_vector`` returning None means CC has no representation."""
    cc, compound_map, measurements = patched_equilibrator
    model = _make_model({"odd_c": 0})
    compound_map["odd_c"] = _make_compound("eq_odd", n_h=4)
    measurements["eq_odd"] = _make_formation(-100.0, 1.0)
    cc.predictor.preprocess.get_compound_vector.side_effect = lambda c: None

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["odd_c"]

    assert entry["cc_vector_status"] == "undecomposable"
    assert entry["cc_compound_vector"] is None


def test_compound_vector_is_stored_sparsely(patched_equilibrator: Any) -> None:
    """``x`` is stored, not ``L_c·x``, and in sparse index/value form."""
    import numpy as np

    cc, compound_map, measurements = patched_equilibrator
    model = _make_model({"glc__D_c": 0})
    compound_map["glc__D_c"] = _make_compound("eq_glc", n_h=12)
    measurements["eq_glc"] = _make_formation(-915.9, 1.2)
    dense = np.zeros(794)
    dense[7] = 1.0
    dense[500] = 2.0
    cc.predictor.preprocess.get_compound_vector.side_effect = lambda c: dense

    result = build_thermo_data_from_equilibrator(model)
    entry = result["metabolites"]["glc__D_c"]

    assert entry["cc_vector_status"] == "ok"
    assert entry["cc_compound_vector"] == {"i": [7, 500], "v": [1.0, 2.0]}
    # A vector was stored, so the provenance block that identifies its basis
    # must be present.
    assert result["cc_basis"] is not None
    assert result["cc_basis"]["dim"] == 794


def test_charge_comes_from_cobra_not_compound(patched_equilibrator: Any) -> None:
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"atp_c": -4})
    cmpnd = _make_compound("eq_atp", n_h=12)
    cmpnd.charge = 0  # eQuilibrator-side attribute should be ignored
    compound_map["atp_c"] = cmpnd
    measurements["eq_atp"] = _make_formation(-2769.5, 3.5)

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["atp_c"]

    assert entry["charge_std"] == -4


def test_unresolved_compound_placeholder(patched_equilibrator: Any) -> None:
    _, compound_map, _measurements = patched_equilibrator
    model = _make_model({"weirdo_c": 0})
    # compound_map intentionally empty for this metabolite

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["weirdo_c"]

    assert entry["error"] == "unresolved_compound"
    assert entry["deltaGf_std"] == BIGM_DG
    assert entry["deltaGf_err"] == BIGM_DG
    assert entry["pKa"] == []
    assert entry["charge_std"] == 0
    assert entry["nH_std"] is None


def test_prediction_failure_placeholder(patched_equilibrator: Any) -> None:
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"odd_c": 0})
    compound_map["odd_c"] = _make_compound("eq_odd", n_h=4, pkas=[7.1])
    measurements["eq_odd"] = RuntimeError("no decomposition")

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["odd_c"]

    assert entry["error"] == "prediction_failed"
    assert entry["deltaGf_std"] == BIGM_DG
    assert entry["deltaGf_err"] == BIGM_DG
    assert entry["pKa"] == [7.1]
    assert entry["nH_std"] == 4
    assert entry["charge_std"] == 0


def test_missing_charge_placeholder(patched_equilibrator: Any) -> None:
    _, compound_map, _measurements = patched_equilibrator
    model = _make_model({"no_charge_c": None})
    compound_map["no_charge_c"] = _make_compound("eq_x", n_h=3)
    # No measurement registered — should be short-circuited before lookup.

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["no_charge_c"]

    assert entry["error"] == "missing_charge"
    assert entry["deltaGf_std"] == BIGM_DG
    assert entry["charge_std"] is None
    assert entry["nH_std"] == 3


def test_mixed_outcomes_summary_logged(
    patched_equilibrator: Any, caplog: pytest.LogCaptureFixture
) -> None:
    _, compound_map, measurements = patched_equilibrator
    model = _make_model(
        {"good_c": 0, "bad_c": 0, "missing_c": 0, "nocharge_c": None}
    )
    compound_map["good_c"] = _make_compound("eq_good")
    compound_map["bad_c"] = _make_compound("eq_bad")
    compound_map["nocharge_c"] = _make_compound("eq_nc")
    measurements["eq_good"] = _make_formation(-100.0, 1.0)
    measurements["eq_bad"] = RuntimeError("fail")

    with caplog.at_level("INFO", logger="stoika.thermo.equilibrator"):
        result = build_thermo_data_from_equilibrator(model)

    mets = result["metabolites"]
    assert mets["good_c"]["error"] == "Nil"
    assert mets["bad_c"]["error"] == "prediction_failed"
    assert mets["missing_c"]["error"] == "unresolved_compound"
    assert mets["nocharge_c"]["error"] == "missing_charge"

    summary = [r.message for r in caplog.records if "successful" in r.message]
    assert summary, "expected an INFO summary line"
    assert "1/4" in summary[0]


def test_output_is_json_serializable(patched_equilibrator: Any) -> None:
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"glc__D_c": 0})
    compound_map["glc__D_c"] = _make_compound("eq_glc")
    measurements["eq_glc"] = _make_formation(-915.9, 1.2)

    result = build_thermo_data_from_equilibrator(model)
    # If this round-trips, downstream consumers (CLI JSON dump, notebook
    # serialization) won't hit a TypeError on a stray non-serializable type.
    encoded = json.dumps(result, default=str)
    assert json.loads(encoded)["metabolites"]["glc__D_c"]["error"] == "Nil"


# --- microspecies table ------------------------------------------------------


def test_microspecies_table_is_stored(patched_equilibrator: Any) -> None:
    """A ChemAxon-analysed compound stores one row per microspecies."""
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"nad_c": -1})
    compound_map["nad_c"] = _make_compound(
        "eq_nad",
        n_h=26,
        pkas=[11.76, 6.4, 5.13, 4.54, 3.25, 1.86],
        microspecies=[
            _make_microspecies(-2, 25, 0, 27.078),
            _make_microspecies(-1, 26, 0, 0.0, is_major=True),
            _make_microspecies(0, 25, 1, -161.883),
        ],
    )
    measurements["eq_nad"] = _make_formation(-2261.4, 6.7)

    result = build_thermo_data_from_equilibrator(model)
    entry = result["metabolites"]["nad_c"]

    assert entry["microspecies_status"] == "ok"
    assert entry["microspecies"] == [
        {
            "charge": -2,
            "num_protons": 25,
            "num_magnesiums": 0,
            "ddg_over_rt": 27.078,
            "is_major": False,
        },
        {
            "charge": -1,
            "num_protons": 26,
            "num_magnesiums": 0,
            "ddg_over_rt": 0.0,
            "is_major": True,
        },
        {
            "charge": 0,
            "num_protons": 25,
            "num_magnesiums": 1,
            "ddg_over_rt": -161.883,
            "is_major": False,
        },
    ]
    # The pKa list is kept beside it, so the legacy ladder stays reproducible
    # on the same data even though the transform no longer reads it.
    assert entry["pKa"] == [11.76, 6.4, 5.13, 4.54, 3.25, 1.86]

    provenance = result["microspecies_source"]
    assert provenance is not None
    assert provenance["schema_version"] == 1
    assert provenance["status_counts"] == {"ok": 1}
    # The build-time pMg is recorded but does not govern the transform.
    assert provenance["p_mg_at_build"] == pytest.approx(3.0)
    assert provenance["default_p_mg"] == pytest.approx(10.0)


def test_compound_without_microspecies_is_absent_not_unavailable(
    patched_equilibrator: Any,
) -> None:
    """"eQuilibrator has no table for this compound" is a fact about the data.

    It must stay distinguishable from "we could not ask", because only the
    first explains why the metabolite falls back to the pKa ladder.
    """
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"odd_c": 0})
    compound_map["odd_c"] = _make_compound("eq_odd", n_h=4, microspecies=None)
    measurements["eq_odd"] = _make_formation(-100.0, 1.0)

    result = build_thermo_data_from_equilibrator(model)
    entry = result["metabolites"]["odd_c"]

    assert entry["microspecies_status"] == "absent"
    assert entry["microspecies"] is None
    assert result["microspecies_source"] is None


def test_unresolved_compound_records_microspecies_not_attempted(
    patched_equilibrator: Any,
) -> None:
    _, _compound_map, _measurements = patched_equilibrator
    model = _make_model({"weirdo_c": 0})

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["weirdo_c"]

    assert entry["microspecies_status"] == "not_attempted"
    assert entry["microspecies"] is None


def test_microspecies_row_without_energy_refuses_the_whole_table(
    patched_equilibrator: Any,
) -> None:
    """A row with no ``ddg_over_rt`` cannot enter the log-sum-exp.

    Dropping just that row would silently change the ensemble, so the table is
    refused as a whole and the metabolite falls back to the ladder.
    """
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"part_c": 0})
    compound_map["part_c"] = _make_compound(
        "eq_part",
        n_h=6,
        microspecies=[
            _make_microspecies(0, 6, 0, 0.0, is_major=True),
            _make_microspecies(-1, 5, 0, None),
        ],
    )
    measurements["eq_part"] = _make_formation(-50.0, 1.0)

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["part_c"]

    assert entry["microspecies_status"] == "unavailable"
    assert entry["microspecies"] is None


def test_placeholder_entry_keeps_the_microspecies_table(
    patched_equilibrator: Any,
) -> None:
    """A failed ΔGf° prediction does not invalidate the protonation data."""
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"bad_c": 0})
    compound_map["bad_c"] = _make_compound(
        "eq_bad",
        n_h=6,
        microspecies=[_make_microspecies(0, 6, 0, 0.0, is_major=True)],
    )
    measurements["eq_bad"] = RuntimeError("prediction blew up")

    entry = build_thermo_data_from_equilibrator(model)["metabolites"]["bad_c"]

    assert entry["error"] == "prediction_failed"
    assert entry["deltaGf_std"] == BIGM_DG
    assert entry["microspecies_status"] == "ok"
    assert entry["microspecies"] is not None


def test_microspecies_output_is_json_serializable(patched_equilibrator: Any) -> None:
    _, compound_map, measurements = patched_equilibrator
    model = _make_model({"nad_c": -1})
    compound_map["nad_c"] = _make_compound(
        "eq_nad",
        n_h=26,
        microspecies=[_make_microspecies(-1, 26, 0, 0.0, is_major=True)],
    )
    measurements["eq_nad"] = _make_formation(-2261.4, 6.7)

    result = build_thermo_data_from_equilibrator(model)

    round_tripped = json.loads(json.dumps(result))
    assert round_tripped["metabolites"]["nad_c"]["microspecies"] == [
        {
            "charge": -1,
            "num_protons": 26,
            "num_magnesiums": 0,
            "ddg_over_rt": 0.0,
            "is_major": True,
        }
    ]
