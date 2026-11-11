# tests/unit/io/test_sbml_importer.py
from pathlib import Path

import cobra
import pytest

from stoika.core import (
    BaseMetabolicModel,
    StoikaGene,
    StoikaMetabolite,
    StoikaReaction,
)
from stoika.io.sbml_importer import (
    from_cobra_model,
    load_cobra_model_from_sbml,
)
from stoika.utils.exceptions import ModelError

# Constants for e_coli_core model
TEST_MODEL_ID = "e_coli_core"
TEST_MODEL_NAME = "e_coli_core"
NUM_METABOLITES = 72
NUM_REACTIONS = 95
NUM_GENES = 137
COMPARTMENT_COUNT = 2  # Added constant for compartment count

PFK_LOWER_BOUND = 0.0
PFK_UPPER_BOUND = 1000.0
EX_GLC_D_E_LOWER_BOUND = -10.0
EX_GLC_D_E_UPPER_BOUND = 1000.0
M_ATP_C_CHARGE = -4.0
M_GLC_D_E_CHARGE = 0


# The actual ID of the reaction object after cobrapy parsing, likely without R_
# The fbc:fluxObjective tag in SBML refers to "R_BIOMASS_Ecoli_core_w_GAM",
# but the cobra.Reaction object itself might have a stripped ID.
# Our _parse_objective function should correctly map from the fbc:reaction attribute
# to the actual StoikaReaction ID.
# The StoikaReaction ID will be cobra_reaction.id.
OBJECTIVE_REACTION_ID_IN_MODEL = (
    "BIOMASS_Ecoli_core_w_GAM"  # This is the ID of the cobra.Reaction object
)
# ...
# IDs as they are defined IN THE SBML FILE ITSELF for our Stoika objects
# Our importer aims to use the ID directly from the cobrapy object,
# so if cobrapy strips prefixes, our Stoika objects will also have stripped IDs.
# ...
RXN_ID_BIOMASS_PYTFA = (
    "BIOMASS_Ecoli_core_w_GAM"  # This should be the ID of the StoikaReaction
)

# IDs as they are expected to be in StoikaModel after import from SBML via cobrapy
# Cobrapy often strips these prefixes for its internal object IDs.
MET_ID_GLC_E_COBRA = "glc__D_e"  # Assumed cobrapy strips M_
MET_ID_ATP_C_COBRA = "atp_c"  # Assumed cobrapy strips M_
RXN_ID_PFK_COBRA = "PFK"  # Assumed cobrapy strips R_
RXN_ID_EX_GLC_E_COBRA = "EX_glc__D_e"  # Assumed cobrapy strips R_
GENE_ID_B1241_COBRA = "b1241"  # Assumed cobrapy strips G_

# IDs as they are defined IN THE SBML FILE ITSELF for our Stoika objects
# Our importer aims to use the ID directly from the cobrapy object,
# so if cobrapy strips prefixes, our Stoika objects will also have stripped IDs.
MET_ID_GLC_E_PYTFA = "glc__D_e"
MET_ID_ATP_C_PYTFA = "atp_c"
MET_ID_F6P_C_PYTFA = "f6p_c"
MET_ID_ADP_C_PYTFA = "adp_c"
MET_ID_FDP_C_PYTFA = "fdp_c"
MET_ID_H_C_PYTFA = "h_c"
RXN_ID_PFK_PYTFA = "PFK"
RXN_ID_EX_GLC_E_PYTFA = "EX_glc__D_e"
GENE_ID_B1241_PYTFA = (
    "b1241"  # Gene IDs in SBML are b1241, G_b1241 is the fbc:geneProduct ID
)
GENE_ID_B3916_PYTFA = "b3916"
GENE_ID_B1723_PYTFA = "b1723"


@pytest.fixture(scope="module")
def sbml_file_path() -> str:
    path = Path(__file__).parent.parent.parent / "data" / "e_coli_core.xml"
    if not path.exists():
        pytest.fail(f"Test SBML file not found at {path}")
    return str(path)


@pytest.fixture(scope="module")
def cobra_model_instance(sbml_file_path: str) -> cobra.Model:
    return cobra.io.read_sbml_model(sbml_file_path)


@pytest.fixture
def pytfa_model_from_cobra(
    cobra_model_instance: cobra.Model,
) -> BaseMetabolicModel:
    return from_cobra_model(cobra_model_instance)


@pytest.fixture
def pytfa_model_from_sbml_load(sbml_file_path: str) -> BaseMetabolicModel:
    # Explicitly give it an ID to match what cobrapy might infer
    return load_cobra_model_from_sbml(
        filepath=sbml_file_path, model_id_for_pytfa=TEST_MODEL_ID
    )


@pytest.mark.parametrize(
    "model_fixture_name", ["pytfa_model_from_cobra", "pytfa_model_from_sbml_load"]
)
def test_model_level_attributes(
    model_fixture_name: str, request: pytest.FixtureRequest
) -> None:
    """Tests basic model attributes after import."""
    model: BaseMetabolicModel = request.getfixturevalue(model_fixture_name)
    assert model.id == TEST_MODEL_ID
    assert model.name == (
        TEST_MODEL_NAME or TEST_MODEL_ID
    )  # Cobrapy might set name to ID if not present
    assert len(model.compartments) == COMPARTMENT_COUNT  # Using the constant here
    assert "c" in model.compartments
    assert model.compartments["c"] == "cytosol"
    assert "e" in model.compartments
    assert model.compartments["e"] == "extracellular space"


@pytest.mark.parametrize(
    "model_fixture_name", ["pytfa_model_from_cobra", "pytfa_model_from_sbml_load"]
)
def test_model_counts(model_fixture_name: str, request: pytest.FixtureRequest) -> None:
    """Tests the number of metabolites, reactions, and genes."""
    model: BaseMetabolicModel = request.getfixturevalue(model_fixture_name)
    assert len(model.metabolites) == NUM_METABOLITES
    assert len(model.reactions) == NUM_REACTIONS
    assert len(model.genes) == NUM_GENES


@pytest.mark.parametrize(
    "model_fixture_name", ["pytfa_model_from_cobra", "pytfa_model_from_sbml_load"]
)
def test_metabolite_properties(
    model_fixture_name: str, request: pytest.FixtureRequest
) -> None:
    """Tests properties of specific metabolites."""
    model: BaseMetabolicModel = request.getfixturevalue(model_fixture_name)
    met_glc_e = model.metabolites.get_by_id(MET_ID_GLC_E_PYTFA)
    assert isinstance(met_glc_e, StoikaMetabolite)
    assert met_glc_e.name == "D-Glucose"
    assert met_glc_e.formula == "C6H12O6"
    assert met_glc_e.charge == M_GLC_D_E_CHARGE
    assert met_glc_e.compartment == "e"

    met_atp_c = model.metabolites.get_by_id(MET_ID_ATP_C_PYTFA)
    assert isinstance(met_atp_c, StoikaMetabolite)
    assert met_atp_c.name == "ATP C10H12N5O13P3"
    assert met_atp_c.formula == "C10H12N5O13P3"
    assert met_atp_c.charge == M_ATP_C_CHARGE
    assert met_atp_c.compartment == "c"


@pytest.mark.parametrize(
    "model_fixture_name", ["pytfa_model_from_cobra", "pytfa_model_from_sbml_load"]
)
def test_reaction_properties_pfk(
    model_fixture_name: str, request: pytest.FixtureRequest
) -> None:
    """Tests properties of reaction PFK."""
    model: BaseMetabolicModel = request.getfixturevalue(model_fixture_name)
    rxn_pfk = model.reactions.get_by_id(RXN_ID_PFK_PYTFA)
    assert isinstance(rxn_pfk, StoikaReaction)
    assert rxn_pfk.name == "Phosphofructokinase"
    assert rxn_pfk.lower_bound == PFK_LOWER_BOUND
    assert rxn_pfk.upper_bound == PFK_UPPER_BOUND
    # Gene IDs in the GPR string from cobrapy usually don't have the "G_" prefix
    assert GENE_ID_B3916_PYTFA in (rxn_pfk.gene_reaction_rule or "")
    assert GENE_ID_B1723_PYTFA in (rxn_pfk.gene_reaction_rule or "")
    assert not rxn_pfk.reversibility

    # Check stoichiometry
    met_atp_c = model.metabolites.get_by_id(MET_ID_ATP_C_PYTFA)
    met_f6p_c = model.metabolites.get_by_id(MET_ID_F6P_C_PYTFA)
    met_adp_c = model.metabolites.get_by_id(MET_ID_ADP_C_PYTFA)
    met_fdp_c = model.metabolites.get_by_id(MET_ID_FDP_C_PYTFA)
    met_h_c = model.metabolites.get_by_id(MET_ID_H_C_PYTFA)

    assert rxn_pfk.metabolites[met_atp_c] == -1.0
    assert rxn_pfk.metabolites[met_f6p_c] == -1.0
    assert rxn_pfk.metabolites[met_adp_c] == 1.0
    assert rxn_pfk.metabolites[met_fdp_c] == 1.0
    assert rxn_pfk.metabolites[met_h_c] == 1.0

    # Check gene linkage
    gene_b3916 = model.genes.get_by_id(
        GENE_ID_B3916_PYTFA
    )  # Use gene ID without G_ prefix
    gene_b1723 = model.genes.get_by_id(
        GENE_ID_B1723_PYTFA
    )  # Use gene ID without G_ prefix
    assert gene_b3916 in rxn_pfk.genes
    assert gene_b1723 in rxn_pfk.genes
    assert rxn_pfk in gene_b3916.reactions
    assert rxn_pfk in gene_b1723.reactions


@pytest.mark.parametrize(
    "model_fixture_name", ["pytfa_model_from_cobra", "pytfa_model_from_sbml_load"]
)
def test_exchange_reaction_properties_ex_glc(
    model_fixture_name: str, request: pytest.FixtureRequest
) -> None:
    """Tests properties of an exchange reaction."""
    model: BaseMetabolicModel = request.getfixturevalue(model_fixture_name)
    rxn_ex_glc = model.reactions.get_by_id(RXN_ID_EX_GLC_E_PYTFA)
    assert isinstance(rxn_ex_glc, StoikaReaction)
    assert rxn_ex_glc.name == "D-Glucose exchange"
    assert rxn_ex_glc.lower_bound == EX_GLC_D_E_LOWER_BOUND
    assert rxn_ex_glc.upper_bound == EX_GLC_D_E_UPPER_BOUND
    assert rxn_ex_glc.gene_reaction_rule == ""
    assert rxn_ex_glc.reversibility
    assert rxn_ex_glc.is_exchange

    met_glc_e = model.metabolites.get_by_id(MET_ID_GLC_E_PYTFA)
    assert rxn_ex_glc.metabolites[met_glc_e] == -1.0


@pytest.mark.parametrize(
    "model_fixture_name", ["pytfa_model_from_cobra", "pytfa_model_from_sbml_load"]
)
def test_gene_properties(
    model_fixture_name: str, request: pytest.FixtureRequest
) -> None:
    """Tests properties of a specific gene."""
    model: BaseMetabolicModel = request.getfixturevalue(model_fixture_name)
    gene_b1241 = model.genes.get_by_id(GENE_ID_B1241_PYTFA)  # Use gene ID without G_
    assert isinstance(gene_b1241, StoikaGene)
    assert gene_b1241.name == "adhE"


@pytest.mark.parametrize(
    "model_fixture_name", ["pytfa_model_from_cobra", "pytfa_model_from_sbml_load"]
)
def test_objective_function(
    model_fixture_name: str, request: pytest.FixtureRequest
) -> None:
    """Tests the objective function import."""
    model: BaseMetabolicModel = request.getfixturevalue(model_fixture_name)
    assert model.objective_direction == "max"
    # The objective reaction ID in the StoikaModel will \
    # be the ID of the cobra.Reaction object
    obj_rxn = model.reactions.get_by_id(RXN_ID_BIOMASS_PYTFA)
    assert model._objective_expression_terms == {RXN_ID_BIOMASS_PYTFA: 1.0}  # pylint: disable=protected-access
    assert model.objective == {obj_rxn: 1.0}


def test_load_cobra_model_from_sbml_file_not_found() -> None:
    """Tests error handling for non-existent SBML file."""
    with pytest.raises(ModelError, match="Could not load SBML model from"):
        load_cobra_model_from_sbml("non_existent_file.xml")


def test_from_cobra_model_invalid_input() -> None:
    """Tests error handling for invalid input to from_cobra_model."""
    with pytest.raises(TypeError, match="Input must be a cobra.Model object"):
        from_cobra_model("not_a_cobra_model")  # type: ignore[arg-type]


def test_from_cobra_model_with_custom_id(
    cobra_model_instance: cobra.Model,
) -> None:
    """Tests providing a custom model ID."""
    custom_id = "my_custom_model_id"
    # The e_coli_core.xml does not specify a \
    # model name, so cobra_model_instance.name is None
    original_cobra_name = (
        cobra_model_instance.name
    )  # Should be None for e_coli_core.xml

    model = from_cobra_model(cobra_model_instance, model_id=custom_id)
    assert model.id == custom_id
    if original_cobra_name is not None:
        assert model.name == original_cobra_name
    else:
        # If original cobra model name was None, BaseMetabolicModel init sets name to id
        assert model.name == custom_id


def test_from_cobra_model_no_cobra_id(
    cobra_model_instance: cobra.Model,
) -> None:
    """Tests behavior when cobra model has no ID."""
    original_id = cobra_model_instance.id
    original_name = cobra_model_instance.name
    # cobra.Model.id setter expects a string, so we set it to empty
    cobra_model_instance.id = ""
    cobra_model_instance.name = None  # Also test if name is None
    try:
        model = from_cobra_model(cobra_model_instance)
        assert model.id == "imported_model"  # Default ID when cobra_model.id is empty
        assert model.name == "imported_model"  # Should default to the new ID
    finally:
        cobra_model_instance.id = original_id
        cobra_model_instance.name = original_name


def test_empty_cobra_model_import() -> None:
    """Tests importing an empty cobra model."""
    empty_cobra = cobra.Model("empty_cobra_model")
    empty_cobra.name = "Empty Cobra Model"
    pytfa_model = from_cobra_model(empty_cobra)
    assert pytfa_model.id == "empty_cobra_model"
    assert pytfa_model.name == "Empty Cobra Model"
    assert len(pytfa_model.metabolites) == 0
    assert len(pytfa_model.reactions) == 0
    assert len(pytfa_model.genes) == 0
    assert pytfa_model.objective == {}
