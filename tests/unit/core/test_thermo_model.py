# tests/unit/core/test_thermo_model.py
import json
from pathlib import Path
import pickle
from typing import Any, cast

import pandas as pd
import pytest

from stoika.core import (
    BaseMetabolicModel,
    StoikaMetabolite,
    StoikaReaction,
    ThermoModel,
)
from stoika.thermo.data import MetaboliteThermoData, ReactionThermoData
from stoika.thermo.units import (
    DEFAULT_MAX_LOG_CONCENTRATION_LN_M,
    DEFAULT_MIN_LOG_CONCENTRATION_LN_M,
    DEFAULT_TEMPERATURE_K,
)
from stoika.utils.exceptions import ThermodynamicDataError
from stoika.utils.numerics import BIGM_DG

# Define path to the data file for reference results
TEST_DATA_DIR = Path(__file__).resolve().parent.parent.parent / "data"
PYTFA_REF_RESULTS_PATH = TEST_DATA_DIR / "pytfa_original_results.pkl"

# Tolerances for floating point comparisons
KCAL_TOL = 1e-3
KJ_TOL = 1e-2  # kJ values can be larger, might need adjusted relative tolerance too

# Constants for test values
TEST_TEMP_K_EXISTING = 310.15  # Renamed to avoid conflict with DEFAULT_TEMPERATURE_K
TEST_MIN_LOG_CONC_EXISTING = -10.0
TEST_MAX_LOG_CONC_EXISTING = -1.0
MODEL_ID_EXISTING = "test_thermo_model"

# Constants for pH and ionic strength values used in tests
PH_CYTOSOL = 7.4
IONIC_STRENGTH_CYTOSOL = 0.25
POTENTIAL_MV_CYTOSOL = -5.0
PH_DEFAULT = 7.0
PH_CUSTOM_C = 7.1
PH_CUSTOM_NEWCOMP = 8.0
IONIC_STRENGTH_DEFAULT = 0.15
PH_EXTRACELLULAR = 7.0
PH_MITOCHONDRIA = 7.8
IONIC_STRENGTH_MITO = 0.20
POTENTIAL_MV_MITO = -150.0
PH_TEST_THERMO = 7.2
PH_COPIED_MODEL = 7.7
PH_CONDITIONS = 7.5
REACTION_BOUND = 1000.0


# --- Fixtures for tests ---
@pytest.fixture
def empty_thermo_model() -> ThermoModel:
    """
    Create an empty ThermoModel for testing.

    Returns:
        ThermoModel: An empty initialized ThermoModel

    """
    return ThermoModel(id_or_model=MODEL_ID_EXISTING)


@pytest.fixture
def basic_base_model() -> BaseMetabolicModel:
    """
    Create a basic metabolic model for testing.

    Returns:
        BaseMetabolicModel: A simple metabolic model with a few metabolites \
            and reactions

    """
    model = BaseMetabolicModel(id_or_model="base_for_thermo")
    m_a = StoikaMetabolite(id_="m_a_c", compartment="c", formula="C6H12O6")
    m_b = StoikaMetabolite(id_="m_b_c", compartment="c", formula="C3H6O3")
    m_x_e = StoikaMetabolite(id_="m_x_e", compartment="e", formula="X")
    model.add_metabolites([m_a, m_b, m_x_e])
    r1 = StoikaReaction(id_="R1", lower_bound=0, upper_bound=100)
    r1.add_metabolites({m_a: -1, m_b: 2})
    model.add_reactions([r1])
    model.compartments = {"c": "cytosol", "e": "extracellular"}
    return model


@pytest.fixture
def sample_thermo_data_dict() -> dict[str, Any]:
    """
    Create a sample thermodynamic data dictionary for testing.

    Returns:
        Dict[str, Any]: Sample thermodynamic data

    """
    return {
        "name": "sample_db",
        "units": "kj/mol",  # Note: This was kJ/mol in the original
        "metabolites": {
            "m_a_seed": {
                "id": "m_a_seed",
                "deltaGf_std": -100.0,
                "pKa": [3.0, 7.0],
                "charge_std": -1,
                "nH_std": 6,
                "formula": "C6H12O6",
            },
            "m_b_seed": {
                "id": "m_b_seed",
                "deltaGf_std": -50.0,
                "pKa": [4.0],
                "charge_std": -1,
                "nH_std": 3,
                "formula": "C3H6O3",
            },
            "m_x_seed": {
                "id": "m_x_seed",
                "deltaGf_std": -20.0,
                "pKa": [],
                "charge_std": 0,
                "nH_std": 1,
                "formula": "X",
            },
        },
    }


@pytest.fixture
def sample_compartment_data_dict() -> dict[str, Any]:
    """
    Create a sample compartment data dictionary for testing.

    Returns:
        Dict[str, Any]: Sample compartment data

    """
    return {
        "c": {
            "name": "cytosol",
            "pH": PH_TEST_THERMO,
            "ionicStr": 0.18,
            "potential": -10.0,
        },
        "e": {
            "name": "extracellular",
            "pH": PH_EXTRACELLULAR,
            "ionicStr": IONIC_STRENGTH_DEFAULT,
            "potential": 0.0,
        },
        "m": {
            "name": "mitochondria",
            "pH": PH_MITOCHONDRIA,
            "ionicStr": IONIC_STRENGTH_MITO,
            "potential": POTENTIAL_MV_MITO,
        },
    }


@pytest.fixture
def sample_lexicon_df() -> pd.DataFrame:
    """
    Create a sample lexicon DataFrame for testing.

    Returns:
        pd.DataFrame: Sample lexicon mapping model IDs to SEED IDs

    """
    data = {
        "metabolite_id": ["m_a_c", "m_b_c", "m_x_e"],
        "seed.compound": ["m_a_seed", "m_b_seed", "m_x_seed"],
    }
    return pd.DataFrame(data).set_index("metabolite_id")


# --- Tests for ThermoModel initialization and basic functionality ---
def test_thermo_model_creation_empty(empty_thermo_model: ThermoModel) -> None:
    """Test creation of an empty ThermoModel."""
    model = empty_thermo_model
    assert model.id == MODEL_ID_EXISTING
    assert model.temperature_k == DEFAULT_TEMPERATURE_K
    assert model.min_log_concentration == DEFAULT_MIN_LOG_CONCENTRATION_LN_M
    assert model.max_log_concentration == DEFAULT_MAX_LOG_CONCENTRATION_LN_M
    # After _initialize_compartment_thermo_conditions, if model.compartments
    # is empty, these will be empty
    assert model.compartment_ph == {}
    assert model.compartment_ionic_strength == {}
    assert model.compartment_potential_mv == {}
    assert model._thermo_problem_dirty is True
    assert model._thermo_data_loaded is False


def test_thermo_model_creation_with_params() -> None:
    """Test creation of ThermoModel with custom parameters."""
    comp_ph = {"c": PH_CYTOSOL}
    comp_is = {"c": IONIC_STRENGTH_CYTOSOL}
    comp_pot = {"c": POTENTIAL_MV_CYTOSOL}
    model = ThermoModel(
        id_or_model="custom_thermo",
        name="Custom Thermo",
        temperature_k=TEST_TEMP_K_EXISTING,
        min_log_concentration=TEST_MIN_LOG_CONC_EXISTING,
        max_log_concentration=TEST_MAX_LOG_CONC_EXISTING,
        compartment_ph=comp_ph,
        compartment_ionic_strength=comp_is,
        compartment_potential_mv=comp_pot,
    )
    assert model.id == "custom_thermo"
    assert model.temperature_k == TEST_TEMP_K_EXISTING
    # _initialize_compartment_thermo_conditions will ensure 'c' is in model.compartments
    # and these user-provided dicts will be used for 'c'.
    assert model.compartment_ph["c"] == PH_CYTOSOL
    assert model.compartment_ionic_strength["c"] == IONIC_STRENGTH_CYTOSOL
    assert model.compartment_potential_mv["c"] == POTENTIAL_MV_CYTOSOL
    assert "c" in model.compartments


def test_thermo_model_from_base_model(basic_base_model: BaseMetabolicModel) -> None:
    """Test creation of ThermoModel from a BaseMetabolicModel."""
    thermo_model = ThermoModel(id_or_model=basic_base_model, name="ThermoFromBase")
    assert thermo_model.id == basic_base_model.id
    assert len(thermo_model.metabolites) == len(basic_base_model.metabolites)
    assert "c" in thermo_model.compartments
    assert "e" in thermo_model.compartments
    assert thermo_model.compartment_ph["c"] == PH_DEFAULT
    assert thermo_model.compartment_ionic_strength["e"] == IONIC_STRENGTH_DEFAULT


def test_initialize_compartment_thermo_conditions(
    basic_base_model: BaseMetabolicModel,
) -> None:
    """Test initialization of compartment thermodynamic conditions."""
    custom_ph = {
        "c": PH_CUSTOM_C,
        "new_comp": PH_CUSTOM_NEWCOMP,
    }  # Add a new compartment via thermo conditions
    thermo_model = ThermoModel(basic_base_model, compartment_ph=custom_ph)
    assert thermo_model.compartment_ph["c"] == PH_CUSTOM_C
    assert thermo_model.compartment_ph["e"] == PH_DEFAULT  # Default for existing 'e'
    assert "new_comp" in thermo_model.compartments  # Should be added
    assert thermo_model.compartment_ph["new_comp"] == PH_CUSTOM_NEWCOMP
    assert thermo_model.compartment_ionic_strength["new_comp"] == IONIC_STRENGTH_DEFAULT


def test_load_thermo_data_from_dict(
    empty_thermo_model: ThermoModel, sample_thermo_data_dict: dict[str, Any]
) -> None:
    """Test loading thermodynamic data from a dictionary."""
    empty_thermo_model.load_thermo_data_from_dict(sample_thermo_data_dict)
    assert empty_thermo_model._thermo_data_loaded is True
    assert "m_a_seed" in empty_thermo_model._metabolite_thermo
    assert (
        empty_thermo_model.thermo_db_units == "kj/mol"
    )  # from sample_thermo_data_dict


def test_load_thermo_data_invalid_format(empty_thermo_model: ThermoModel) -> None:
    """Test handling of invalid thermodynamic data format."""
    with pytest.raises(ThermodynamicDataError):
        empty_thermo_model.load_thermo_data_from_dict({"metabolites": []})
    with pytest.raises(ThermodynamicDataError):
        empty_thermo_model.load_thermo_data_from_dict({"units": "eV"})


def test_load_lexicon_and_compartment_data(
    tmp_path: Path,
    basic_base_model: BaseMetabolicModel,
    sample_lexicon_df: pd.DataFrame,
    sample_compartment_data_dict: dict[str, Any],
) -> None:
    """Test loading lexicon and compartment data from files."""
    thermo_model = ThermoModel(basic_base_model)
    lexicon_file = tmp_path / "lexicon.csv"
    sample_lexicon_df.to_csv(lexicon_file)
    comp_data_file = tmp_path / "compartments.json"
    with open(comp_data_file, "w") as f:
        json.dump(sample_compartment_data_dict, f)
    thermo_model.load_lexicon_and_compartment_data(
        str(lexicon_file), str(comp_data_file)
    )
    assert thermo_model.compartment_ph["c"] == PH_TEST_THERMO
    # ``load_lexicon_and_compartment_data`` may store the lexicon-derived
    # seed annotation either as a scalar string or as a single-element list
    # (depending on the lexicon CSV layout). Accept both forms.
    seed_ann = thermo_model.metabolites.get_by_id("m_a_c").annotation.get(
        "seed.compound"
    )
    if isinstance(seed_ann, (list, tuple)):
        assert "m_a_seed" in seed_ann
    else:
        assert seed_ann == "m_a_seed"


def test_thermo_model_copy_preserves_db_units() -> None:
    """Test ThermoModel copying preserves thermo database units."""
    model1 = ThermoModel("m1")
    model1.thermo_db_units = "kcal/mol"
    copied_model1 = model1.copy()
    assert copied_model1.thermo_db_units == "kcal/mol"

    # Test with a base model
    base = BaseMetabolicModel("base_m")
    met = StoikaMetabolite("met_c", compartment="c")
    base.add_metabolites([met])

    model2 = ThermoModel(base)
    model2.thermo_db_units = "kj/mol"
    model2.compartment_ph["c"] = PH_COPIED_MODEL  # Custom thermo attr

    copied_model2 = model2.copy()
    assert copied_model2.thermo_db_units == "kj/mol"
    assert copied_model2.metabolites.get_by_id(
        "met_c"
    ) is not model2.metabolites.get_by_id("met_c")
    assert len(copied_model2.metabolites) == 1
    assert copied_model2.compartment_ph["c"] == PH_COPIED_MODEL


def test_thermo_model_add_remove_reactions(empty_thermo_model: ThermoModel) -> None:
    """Test adding and removing reactions from a ThermoModel."""
    rxn1 = StoikaReaction("RXN1")
    empty_thermo_model._reaction_thermo["RXN1"] = ReactionThermoData(
        id="RXN1"
    )  # Simulate
    empty_thermo_model.add_reactions([rxn1])
    assert empty_thermo_model._thermo_problem_dirty is True
    empty_thermo_model.remove_reactions(["RXN1"])
    assert "RXN1" not in empty_thermo_model._reaction_thermo


def test_thermo_model_add_remove_metabolites(empty_thermo_model: ThermoModel) -> None:
    """Test adding and removing metabolites from a ThermoModel."""
    met1 = StoikaMetabolite("MET1_c", compartment="c")
    met1.annotation["seed.compound"] = "MET1_seed"
    empty_thermo_model._metabolite_thermo["MET1_seed"] = MetaboliteThermoData(
        id="MET1_seed"
    )
    empty_thermo_model.add_metabolites([met1])
    assert "c" in empty_thermo_model.compartment_ph
    empty_thermo_model.remove_metabolites([met1])
    assert "MET1_seed" not in empty_thermo_model._metabolite_thermo


# --- Fixtures and tests for prepare_thermo_data ---






def test_prepare_thermo_data_missing_raw_met_data_entry() -> None:
    """Test prepare_thermo_data handling of missing raw metabolite data entries."""
    model = ThermoModel("test_missing_raw_entry")
    met_a = StoikaMetabolite("MA_c", compartment="c")
    met_a.annotation["seed.compound"] = "non_existent_seed"
    model.add_metabolites([met_a])
    model.load_thermo_data_from_dict(
        {"metabolites": {"actual_seed_id": {"deltaGf_std": -100}}, "units": "kcal/mol"}
    )

    model.prepare_thermo_data()
    assert model.metabolites.get_by_id("MA_c").thermo["dG_prime_o_f"] == pytest.approx(
        BIGM_DG
    )
    assert (
        model.metabolites.get_by_id("MA_c").thermo["is_major_species_undefined"] is True
    )


def test_prepare_thermo_data_met_no_compartment_info() -> None:
    """Test prepare_thermo_data with a metabolite having no compartment information."""
    model = ThermoModel("test_no_comp_info")
    met_a = StoikaMetabolite("MA_x")  # No compartment
    met_a.annotation["seed.compound"] = "seed_ma"
    model.add_metabolites([met_a])
    model.load_thermo_data_from_dict(
        {
            "metabolites": {
                "seed_ma": {
                    "deltaGf_std": -100,
                    "pKa": [],
                    "charge_std": 0,
                    "nH_std": 1,
                    "error": "Nil",
                }
            },
            "units": "kcal/mol",
        }
    )

    model.prepare_thermo_data()
    assert model.metabolites.get_by_id("MA_x").thermo["dG_prime_o_f"] == pytest.approx(
        BIGM_DG
    )
    assert (
        model.metabolites.get_by_id("MA_x").thermo["is_major_species_undefined"] is True
    )


def test_prepare_thermo_data_comp_no_explicit_conditions_uses_defaults() -> None:
    """Test prepare_thermo_data with compartment having no explicit conditions."""
    model = ThermoModel("test_comp_default_cond")
    met_a = StoikaMetabolite("MA_c", compartment="c")
    met_a.annotation["seed.compound"] = "seed_ma"
    model.add_metabolites([met_a])
    # Ensure compartment 'c' exists so defaults can be applied by
    # _initialize_compartment_thermo_conditions
    # model.compartments['c'] = 'cytosol' # Implicitly done by add_metabolites

    model.load_thermo_data_from_dict(
        {
            "metabolites": {
                "seed_ma": {
                    "id": "seed_ma",
                    "deltaGf_std": -100.0,  # kcal/mol
                    "pKa": [],
                    "charge_std": 0,
                    "nH_std": 1,
                    "error": "Nil",  # CRITICAL: error="Nil"
                }
            },
            "units": "kcal/mol",
        }
    )
    model.prepare_thermo_data(assume_input_dgf_units="kcal/mol")

    # Default conditions are pH=7.0, I=0.15
    # Calculation should proceed and not result in BIGM_DG
    assert (
        model.metabolites.get_by_id("MA_c").thermo.get("is_major_species_undefined")
        is False
    )
    assert model.metabolites.get_by_id("MA_c").thermo.get(
        "dG_prime_o_f"
    ) != pytest.approx(BIGM_DG)
