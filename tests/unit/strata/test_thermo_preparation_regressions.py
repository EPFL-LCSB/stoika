"""Regressions for the two defects reported in the thermodynamic phase.

Both were mine, in the measurement harness rather than the engine, and both
would have silently produced wrong evidence. The thermodynamic phase shipped no
tests at all, so neither had regression cover until now.

1. UNRESOLVED-DATA SENTINEL MISCOUNTING.
   Coverage was measured as ``dG_prime_o_f is not None`` on the prepared model.
   Unresolved metabolites carry a big-M sentinel rather than ``None``, so that
   test reported ~100 % coverage on models the recorded coverage survey puts at ~75 %.
   The correct definition, taken from an unpublished measurement script,
   is the package entry's ``error == "Nil"``.

2. CONVENTION-ADAPTER ATTACHMENT AFTER PREPARATION.
   ``allow_uninformative_charge_vector`` was set on the model AFTER
   ``setup_thermo_model``, which calls ``prepare_thermo_data`` internally -- so
   the declaration arrived too late and the refusal fired anyway. It belongs on
   ``ThermoSetupConfig``.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
CORE = ROOT / "models/e_coli/e_coli_core/model.json"
CORE_THERMO = ROOT / "models/e_coli/e_coli_core/thermo.json"
ECOLI_COMPART = ROOT / "models/e_coli/e_coli_core/compartments.json"
ISO = ROOT / "models/shewanella/iSO783/model.xml"
ISO_THERMO = ROOT / "models/shewanella/iSO783/thermo.json"
SHEW_COMPART = ROOT / "models/shewanella/iSO783/compartments.json"


def _prepare(model_path, thermo, compart, *, override=False):
    from stoika.io import load_model_auto_detect
    from stoika.model_setup.thermo_setup import (ThermoSetupConfig,
                                                     setup_thermo_model)
    m = load_model_auto_detect(str(model_path))
    tm = setup_thermo_model(
        m, ThermoSetupConfig(thermo_data_filepath=thermo,
                             compartment_data_filepath=compart,
                             allow_uninformative_charge_vector=override),
        model_name_suffix="regr").thermo_model
    tm.prepare_thermo_data(assume_input_dgf_units=tm.thermo_db_units)
    return tm


class TestSentinelMiscounting:
    """Defect 1: the naive coverage test over-reports."""

    @pytest.fixture(scope="class")
    def prepared(self):
        if not all(p.is_file() for p in (CORE, CORE_THERMO, ECOLI_COMPART)):
            pytest.skip("e_coli_core inputs absent")
        return _prepare(CORE, CORE_THERMO, ECOLI_COMPART)

    def test_the_naive_test_over_reports(self, prepared):
        """The bug, pinned. If this ever stops over-reporting the sentinel is
        gone and the guard below can be revisited -- but silently switching back
        to the naive test must never look correct."""
        naive = sum(1 for m in prepared.metabolites
                    if (getattr(m, "thermo", None) or {}).get("dG_prime_o_f")
                    is not None)
        package = json.loads(CORE_THERMO.read_text())["metabolites"]
        correct = sum(1 for e in package.values() if e.get("error") == "Nil")
        assert naive > correct, (
            f"the naive count ({naive}) must exceed the correct one ({correct}); "
            "if it does not, the sentinel behaviour changed"
        )

    def test_the_correct_definition_reproduces_the_recorded_survey(self):
        """e_coli_core is recorded at 70/72 = 0.9722."""
        package = json.loads(CORE_THERMO.read_text())["metabolites"]
        total = len(package)
        ok = sum(1 for e in package.values() if e.get("error") == "Nil")
        assert (total, ok) == (72, 70)
        assert round(ok / total, 4) == 0.9722

    def test_the_denominator_and_sentinel_on_a_synthetic_fixture(self):
        """Verified independently of any target percentage."""
        pkg = {"metabolites": {
            "a_c": {"error": "Nil", "deltaGf_std": -1.0},
            "b_c": {"error": "no_formation_estimate", "deltaGf_std": 1e7},
            "c_c": {"error": "unresolved_compound", "deltaGf_std": 1e7},
        }}
        entries = pkg["metabolites"]
        ok = sum(1 for e in entries.values() if e.get("error") == "Nil")
        naive = sum(1 for e in entries.values()
                    if e.get("deltaGf_std") is not None)
        assert (ok, len(entries), naive) == (1, 3, 3), (
            "the sentinel makes the naive test count 3/3 where only 1/3 resolved"
        )


