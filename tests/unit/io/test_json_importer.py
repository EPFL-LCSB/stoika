# tests/unit/io/test_json_importer.py
from pathlib import Path

import pytest

from stoika.core import (
    BaseMetabolicModel,
    StoikaGene,
    StoikaMetabolite,
    StoikaReaction,
)
from stoika.io.json_importer import (
    load_model_from_json,
)

# IMPORT THE ACTUAL FUNCTION
from stoika.utils.exceptions import ModelError

# Constants for e_coli_core model (from JSON structure)
JSON_TEST_MODEL_ID = "e_coli_core"
JSON_TEST_MODEL_NAME = (
    "e_coli_core"  # JSON has id:"e_coli_core", no explicit name, so it defaults to id
)
JSON_NUM_METABOLITES = 72
JSON_NUM_REACTIONS = 95
JSON_NUM_GENES = 137
COMPARTMENT_COUNT = 2  # Added constant for compartment count

# Specific values from e_coli_core.json
JSON_PFK_LOWER_BOUND = 0.0
JSON_PFK_UPPER_BOUND = 1000.0
JSON_EX_GLC_D_E_LOWER_BOUND = (
    -10.0
)  # This reaction takes its bounds from the reaction entry
JSON_EX_GLC_D_E_UPPER_BOUND = 1000.0
JSON_M_ATP_C_CHARGE = -4
JSON_M_GLC_D_E_CHARGE = 0
JSON_OBJECTIVE_REACTION_ID = (
    "BIOMASS_Ecoli_core_w_GAM"  # The JSON reaction ID for biomass
)


@pytest.fixture(scope="module")
def json_file_path() -> str:
    path = Path(__file__).parent.parent.parent / "data" / "e_coli_core.json"
    if not path.exists():
        pytest.fail(f"Test JSON file not found at {path}")
    return str(path)


@pytest.fixture
def pytfa_model_from_json(json_file_path: str) -> BaseMetabolicModel:
    return load_model_from_json(filepath=json_file_path)


def test_json_model_level_attributes(pytfa_model_from_json: BaseMetabolicModel) -> None:
    """Tests basic model attributes after JSON import."""
    model = pytfa_model_from_json
    assert model.id == JSON_TEST_MODEL_ID
    assert (
        model.name == JSON_TEST_MODEL_NAME
    )  # If name is not in JSON, it defaults to id
    assert len(model.compartments) == COMPARTMENT_COUNT  # Using the constant here
    assert "c" in model.compartments
    assert model.compartments["c"] == "cytosol"
    assert "e" in model.compartments
    assert model.compartments["e"] == "extracellular space"


def test_json_model_counts(pytfa_model_from_json: BaseMetabolicModel) -> None:
    """Tests the number of metabolites, reactions, and genes from JSON."""
    model = pytfa_model_from_json
    assert len(model.metabolites) == JSON_NUM_METABOLITES
    assert len(model.reactions) == JSON_NUM_REACTIONS
    assert len(model.genes) == JSON_NUM_GENES


def test_json_metabolite_properties(pytfa_model_from_json: BaseMetabolicModel) -> None:
    """Tests properties of a specific metabolite from JSON."""
    model = pytfa_model_from_json
    # Using M_glc__D_e from the provided JSON structure
    met_glc_e = model.metabolites.get_by_id("glc__D_e")  # ID from JSON
    assert isinstance(met_glc_e, StoikaMetabolite)
    assert met_glc_e.name == "D-Glucose"
    assert met_glc_e.formula == "C6H12O6"
    assert met_glc_e.charge == JSON_M_GLC_D_E_CHARGE
    assert met_glc_e.compartment == "e"

    met_atp_c = model.metabolites.get_by_id("atp_c")  # ID from JSON
    assert isinstance(met_atp_c, StoikaMetabolite)
    assert met_atp_c.name == "ATP C10H12N5O13P3"  # Name directly from JSON
    assert met_atp_c.formula == "C10H12N5O13P3"
    assert met_atp_c.charge == JSON_M_ATP_C_CHARGE
    assert met_atp_c.compartment == "c"


def test_json_reaction_properties_pfk(
    pytfa_model_from_json: BaseMetabolicModel,
) -> None:
    """Tests properties of reaction PFK from JSON."""
    model = pytfa_model_from_json
    rxn_pfk = model.reactions.get_by_id("PFK")  # ID from JSON
    assert isinstance(rxn_pfk, StoikaReaction)
    assert rxn_pfk.name == "Phosphofructokinase"
    assert rxn_pfk.lower_bound == JSON_PFK_LOWER_BOUND
    assert rxn_pfk.upper_bound == JSON_PFK_UPPER_BOUND
    assert rxn_pfk.gene_reaction_rule == "b3916 or b1723"  # As per JSON
    assert not rxn_pfk.reversibility

    # Check stoichiometry
    met_atp_c = model.metabolites.get_by_id("atp_c")
    met_f6p_c = model.metabolites.get_by_id("f6p_c")
    met_adp_c = model.metabolites.get_by_id("adp_c")
    met_fdp_c = model.metabolites.get_by_id("fdp_c")
    met_h_c = model.metabolites.get_by_id("h_c")

    assert rxn_pfk.metabolites[met_atp_c] == -1.0
    assert rxn_pfk.metabolites[met_f6p_c] == -1.0
    assert rxn_pfk.metabolites[met_adp_c] == 1.0
    assert rxn_pfk.metabolites[met_fdp_c] == 1.0
    assert rxn_pfk.metabolites[met_h_c] == 1.0

    # Check gene linkage
    gene_b3916 = model.genes.get_by_id("b3916")
    gene_b1723 = model.genes.get_by_id("b1723")
    assert gene_b3916 in rxn_pfk.genes
    assert gene_b1723 in rxn_pfk.genes
    assert rxn_pfk in gene_b3916.reactions
    assert rxn_pfk in gene_b1723.reactions


def test_json_exchange_reaction_properties_ex_glc(
    pytfa_model_from_json: BaseMetabolicModel,
) -> None:
    """Tests properties of an exchange reaction from JSON."""
    model: BaseMetabolicModel = pytfa_model_from_json
    rxn_ex_glc = model.reactions.get_by_id("EX_glc__D_e")
    assert isinstance(rxn_ex_glc, StoikaReaction)
    assert rxn_ex_glc.name == "D-Glucose exchange"
    assert rxn_ex_glc.lower_bound == JSON_EX_GLC_D_E_LOWER_BOUND
    assert rxn_ex_glc.upper_bound == JSON_EX_GLC_D_E_UPPER_BOUND
    assert rxn_ex_glc.gene_reaction_rule == ""
    assert rxn_ex_glc.reversibility  # lb is negative
    assert rxn_ex_glc.is_exchange

    met_glc_e = model.metabolites.get_by_id("glc__D_e")
    assert rxn_ex_glc.metabolites[met_glc_e] == -1.0


def test_json_gene_properties(pytfa_model_from_json: BaseMetabolicModel) -> None:
    """Tests properties of a specific gene from JSON."""
    model = pytfa_model_from_json
    gene_b1241 = model.genes.get_by_id("b1241")  # ID from JSON
    assert isinstance(gene_b1241, StoikaGene)
    assert gene_b1241.name == "adhE"


def test_json_objective_function(pytfa_model_from_json: BaseMetabolicModel) -> None:
    """Tests the objective function import from JSON."""
    model = pytfa_model_from_json
    # The JSON defines "objective_direction": "max", so this should be "max"
    assert model.objective_direction == "max"

    # The JSON "objective" field is: { "BIOMASS_Ecoli_core_w_GAM": 1.0 }
    # Note: The reaction ID in JSON is BIOMASS_Ecoli_core_w_GAM, not R_BIOMASS...
    obj_rxn = model.reactions.get_by_id(JSON_OBJECTIVE_REACTION_ID)
    assert model._objective_expression_terms == {JSON_OBJECTIVE_REACTION_ID: 1.0}  # pylint: disable=protected-access
    assert model.objective == {obj_rxn: 1.0}


def test_load_model_from_json_file_not_found() -> None:
    """Tests error handling for non-existent JSON file."""
    with pytest.raises(
        ModelError, match="Could not load JSON model: File not found at"
    ):
        load_model_from_json("non_existent_file.json")


def test_load_model_from_invalid_json(tmp_path: Path) -> None:
    """Tests error handling for invalid JSON content."""
    invalid_json_file = tmp_path / "invalid.json"
    invalid_json_file.write_text("this is not json {")
    with pytest.raises(ModelError, match="Invalid JSON format in"):
        load_model_from_json(str(invalid_json_file))


def test_load_model_from_json_root_not_dict(tmp_path: Path) -> None:
    """Tests error handling when JSON root is not a dictionary."""
    not_dict_json_file = tmp_path / "not_dict.json"
    not_dict_json_file.write_text("[]")  # A list, not a dict
    with pytest.raises(
        ModelError, match="Root of JSON model file must be a dictionary."
    ):
        load_model_from_json(str(not_dict_json_file))
