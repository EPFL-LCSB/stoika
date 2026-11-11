# tests/unit/core/test_base_metabolic_model.py
import re

import pytest

from stoika.core.base_metabolic_model import BaseMetabolicModel, ObjectList
from stoika.core.gene import StoikaGene
from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import StoikaReaction
from stoika.utils.exceptions import ModelError

# Constants
MODEL_OBJ_COUNT = 2
MODEL_OBJ_COUNT_THREE = 3
COMPARISON_THRESHOLD_TWO = 2
COMPARISON_THRESHOLD_THREE = 3
COMPARISON_THRESHOLD_FIVE = 5


@pytest.fixture
def empty_model() -> BaseMetabolicModel:
    return BaseMetabolicModel(id_or_model="test_model")


@pytest.fixture
def m1() -> StoikaMetabolite:
    return StoikaMetabolite(id_="m1_c", compartment="c")


@pytest.fixture
def m2() -> StoikaMetabolite:
    return StoikaMetabolite(id_="m2_c", compartment="c")


@pytest.fixture
def m3() -> StoikaMetabolite:
    return StoikaMetabolite(id_="m3_e", compartment="e")


@pytest.fixture
def r1(m1: StoikaMetabolite, m2: StoikaMetabolite) -> StoikaReaction:
    rxn = StoikaReaction(id_="R1", lower_bound=0, upper_bound=100)
    rxn.add_metabolites({m1: -1, m2: 1})
    return rxn


@pytest.fixture
def r2(m2: StoikaMetabolite, m3: StoikaMetabolite) -> StoikaReaction:
    rxn = StoikaReaction(id_="R2", lower_bound=-100, upper_bound=100)
    rxn.add_metabolites({m2: -1, m3: 1})
    return rxn


@pytest.fixture
def g1() -> StoikaGene:
    return StoikaGene(id_="gene1")


@pytest.fixture
def g2() -> StoikaGene:
    return StoikaGene(id_="gene2")


def test_model_creation_empty() -> None:
    model = BaseMetabolicModel(id_or_model="new_model")
    assert model.id == "new_model"
    assert model.name == "new_model"
    assert len(model.metabolites) == 0
    assert len(model.reactions) == 0
    assert len(model.genes) == 0
    assert model.compartments == {}
    assert model.objective == {}
    assert model.objective_direction == "max"


def test_model_id_setter(empty_model: BaseMetabolicModel) -> None:
    empty_model._id = "new_id_set"
    assert empty_model._id == "new_id_set"
    with pytest.raises(ValueError, match="cannot be empty"):
        empty_model._id = ""


def test_add_metabolites(
    empty_model: BaseMetabolicModel, m1: StoikaMetabolite, m2: StoikaMetabolite
) -> None:
    empty_model.add_metabolites([m1, m2])
    assert len(empty_model.metabolites) == MODEL_OBJ_COUNT
    assert m1 in empty_model.metabolites
    assert m2 in empty_model.metabolites
    assert empty_model.metabolites.get_by_id("m1_c") is m1
    assert "c" in empty_model.compartments

    # Test adding duplicate
    empty_model.add_metabolites([m1])  # Should be ignored
    assert len(empty_model.metabolites) == MODEL_OBJ_COUNT

    with pytest.raises(TypeError):
        empty_model.add_metabolites(["not_a_metabolite_object"])  # type: ignore[list-item]


def test_remove_metabolites(
    empty_model: BaseMetabolicModel,
    r1: StoikaReaction,
    m1: StoikaMetabolite,
    m2: StoikaMetabolite,
) -> None:
    empty_model.add_metabolites([m1, m2])
    # Add reaction that uses these metabolites (r1 uses m1, m2)
    # Need to add metabolites to r1 within the model's context for full test
    # For now, r1 is standalone, so removing met from model won't
    # affect r1's internal list
    # This aspect will be better tested with from_cobra_model
    # or when model manages reaction stoich directly

    empty_model.remove_metabolites([m1])
    assert m1 not in empty_model.metabolites
    assert len(empty_model.metabolites) == 1

    empty_model.remove_metabolites(["m2_c"])  # Remove by ID
    assert m2 not in empty_model.metabolites
    assert len(empty_model.metabolites) == 0

    # Test removing non-existent
    empty_model.remove_metabolites(["non_existent_id"])
    empty_model.remove_metabolites([StoikaMetabolite(id_="temp_m")])  # Not in model


def test_add_reactions(
    empty_model: BaseMetabolicModel,
    r1: StoikaReaction,
    m1: StoikaMetabolite,
    m2: StoikaMetabolite,
    g1: StoikaGene,
) -> None:
    # Metabolites must exist in model before reaction using them is added
    with pytest.raises(
        ModelError, match="Metabolite m1_c in reaction R1 is not part of the model"
    ):
        empty_model.add_reactions([r1])

    empty_model.add_metabolites([m1, m2])
    empty_model.add_genes([g1])  # Add gene if GPR uses it
    r1.gene_reaction_rule = "gene1"  # Assign GPR to reaction
    empty_model.add_reactions([r1])

    assert len(empty_model.reactions) == 1
    assert r1 in empty_model.reactions
    assert r1.model is empty_model
    assert empty_model.reactions.get_by_id("R1") is r1
    assert g1 in r1.genes  # Check if GPR parsing linked it (basic parsing)

    # Test adding duplicate reaction
    empty_model.add_reactions([r1])
    assert len(empty_model.reactions) == 1

    with pytest.raises(TypeError):
        empty_model.add_reactions(["not_a_reaction_object"])  # type: ignore[list-item]


def test_remove_reactions(
    empty_model: BaseMetabolicModel,
    r1: StoikaReaction,
    r2: StoikaReaction,
    m1: StoikaMetabolite,
    m2: StoikaMetabolite,
    m3: StoikaMetabolite,
    g1: StoikaGene,
) -> None:
    empty_model.add_metabolites([m1, m2, m3])
    empty_model.add_genes([g1])
    r1.gene_reaction_rule = "gene1"
    r2.gene_reaction_rule = "gene1"
    empty_model.add_reactions([r1, r2])
    empty_model.objective = r1

    assert len(empty_model.reactions) == MODEL_OBJ_COUNT
    assert g1 in r1.genes
    assert g1 in r2.genes
    assert r1 in g1.reactions
    assert r2 in g1.reactions
    assert r1.id in empty_model._objective_expression_terms

    empty_model.remove_reactions([r1])
    assert r1 not in empty_model.reactions
    assert r1.model is None
    assert r1 not in g1.reactions  # Check unlinking
    assert r2 in g1.reactions  # r2 should still be linked
    assert len(empty_model.reactions) == 1
    assert (
        r1.id not in empty_model._objective_expression_terms
    )  # Check removed from objective

    empty_model.remove_reactions(["R2"])
    assert len(empty_model.reactions) == 0
    assert r2.model is None
    assert r2 not in g1.reactions
    assert len(g1.reactions) == 0


def test_add_genes(
    empty_model: BaseMetabolicModel, g1: StoikaGene, g2: StoikaGene
) -> None:
    empty_model.add_genes([g1, g2])
    assert len(empty_model.genes) == MODEL_OBJ_COUNT
    assert g1 in empty_model.genes
    assert empty_model.genes.get_by_id("gene1") is g1

    empty_model.add_genes([g1])  # Duplicate
    assert len(empty_model.genes) == MODEL_OBJ_COUNT


def test_model_objective_setting(
    empty_model: BaseMetabolicModel,
    r1: StoikaReaction,
    r2: StoikaReaction,
    m1: StoikaMetabolite,
    m2: StoikaMetabolite,
    m3: StoikaMetabolite,
) -> None:
    empty_model.add_metabolites([m1, m2, m3])
    empty_model.add_reactions([r1, r2])

    # Set by reaction object
    empty_model.objective = r1
    assert empty_model._objective_expression_terms == {"R1": 1.0}
    assert empty_model.objective_direction == "max"  # Default

    # Set by reaction ID
    empty_model.objective = "R2"
    assert empty_model._objective_expression_terms == {"R2": 1.0}

    # Set by dict
    empty_model.objective = {r1: 0.5, "R2": -1.0}
    assert empty_model._objective_expression_terms == {"R1": 0.5, "R2": -1.0}

    # Set direction
    empty_model.objective_direction = "min"
    assert empty_model.objective_direction == "min"

    with pytest.raises(ValueError, match="Objective direction must be 'max' or 'min'"):
        empty_model.objective_direction = "sideways"
    with pytest.raises(ValueError, match="Reaction ID 'R_non_existent' not found"):
        empty_model.objective = "R_non_existent"
    with pytest.raises(
        ValueError, match="Reaction 'R_non_existent' in objective dict not found"
    ):
        empty_model.objective = {"R_non_existent": 1.0}


def test_model_gpr_parsing_and_gene_linkage(
    empty_model: BaseMetabolicModel,
    m1: StoikaMetabolite,
    m2: StoikaMetabolite,
    g1: StoikaGene,
    g2: StoikaGene,
) -> None:
    empty_model.add_metabolites([m1, m2])
    empty_model.add_genes([g1, g2])

    rxn_gpr = StoikaReaction(
        id_="R_GPR", gene_reaction_rule="(gene1 and gene2) or gene1"
    )
    rxn_gpr.add_metabolites({m1: -1, m2: 1})
    empty_model.add_reactions([rxn_gpr])  # This calls _parse_gpr_for_reaction

    assert g1 in rxn_gpr.genes
    assert g2 in rxn_gpr.genes
    assert rxn_gpr in g1.reactions
    assert rxn_gpr in g2.reactions

    # Update GPR
    rxn_gpr.update_gene_reaction_rule(
        "gene1"
    )  # Model method should be called if rxn had model
    empty_model._parse_gpr_for_reaction(rxn_gpr)  # Manually call for this test setup
    assert g1 in rxn_gpr.genes
    assert g2 not in rxn_gpr.genes
    assert rxn_gpr in g1.reactions
    assert rxn_gpr not in g2.reactions  # g2 should be unlinked

    # Reaction without GPR
    rxn_no_gpr = StoikaReaction(id_="R_NO_GPR")
    empty_model.add_reactions([rxn_no_gpr])
    assert len(rxn_no_gpr.genes) == 0


def test_stoichiometric_matrix(
    empty_model: BaseMetabolicModel,
    m1: StoikaMetabolite,
    m2: StoikaMetabolite,
    m3: StoikaMetabolite,
    r1: StoikaReaction,
    r2: StoikaReaction,
) -> None:
    empty_model.add_metabolites([m1, m2, m3])
    # r1: m1 -> m2
    # r2: m2 -> m3
    empty_model.add_reactions([r1, r2])

    s_df = empty_model.get_stoichiometric_matrix(array_type="DataFrame")
    assert s_df.shape == (MODEL_OBJ_COUNT_THREE, MODEL_OBJ_COUNT)
    assert s_df.loc["m1_c", "R1"] == -1
    assert s_df.loc["m2_c", "R1"] == 1
    assert s_df.loc["m3_e", "R1"] == 0
    assert s_df.loc["m1_c", "R2"] == 0
    assert s_df.loc["m2_c", "R2"] == -1
    assert s_df.loc["m3_e", "R2"] == 1

    s_arr = empty_model.get_stoichiometric_matrix(array_type="array")
    assert s_arr.shape == (MODEL_OBJ_COUNT_THREE, MODEL_OBJ_COUNT)


def test_model_copy_deepness(  # noqa: PLR0915
    m1: StoikaMetabolite,
    m2: StoikaMetabolite,
    m3: StoikaMetabolite,
    r1: StoikaReaction,
    r2: StoikaReaction,
    g1: StoikaGene,
) -> None:
    model = BaseMetabolicModel(id_or_model="original")
    model.add_metabolites([m1, m2, m3])
    model.add_genes([g1])
    r1.gene_reaction_rule = "gene1"  # Link r1 to g1
    model.add_reactions([r1, r2])
    model.objective = {r1: 1.0, r2: 0.5}
    model.objective_direction = "min"
    model.compartments = {"c": "cytosol", "e": "extracellular"}
    model.notes["model_note"] = "a note"

    model_copy = model.copy()

    assert model_copy is not model
    assert model_copy.id == "original_copy"
    assert model_copy.name == "original_copy"

    # Check lists are new instances
    assert model_copy.metabolites is not model.metabolites
    assert model_copy.reactions is not model.reactions
    assert model_copy.genes is not model.genes
    assert model_copy.compartments is not model.compartments
    assert model_copy.notes is not model.notes
    assert (
        model_copy._objective_expression_terms is not model._objective_expression_terms
    )

    # Check content counts
    assert len(model_copy.metabolites) == len(model.metabolites)
    assert len(model_copy.reactions) == len(model.reactions)
    assert len(model_copy.genes) == len(model.genes)

    # Check specific objects are new instances (copies)
    m1_copy = model_copy.metabolites.get_by_id("m1_c")
    m1_orig = model.metabolites.get_by_id("m1_c")
    assert m1_copy is not m1_orig
    assert m1_copy.id == m1_orig.id

    r1_copy = model_copy.reactions.get_by_id("R1")
    r1_orig = model.reactions.get_by_id("R1")
    assert r1_copy is not r1_orig
    assert r1_copy.id == r1_orig.id
    assert r1_copy.model is model_copy  # Check model link

    g1_copy = model_copy.genes.get_by_id("gene1")
    g1_orig = model.genes.get_by_id("gene1")
    assert g1_copy is not g1_orig

    m1_orig_from_model = model.metabolites.get_by_id(
        "m1_c"
    )  # Get original m1 from original model
    r1_copy_from_model = model_copy.reactions.get_by_id(
        "R1"
    )  # Get copied r1 from copied model
    m1_in_model_copy = model_copy.metabolites.get_by_id(
        "m1_c"
    )  # Get copied m1 from copied model
    g1_orig_from_model = model.genes.get_by_id("gene1")
    g1_in_model_copy = model_copy.genes.get_by_id("gene1")

    # Check that r1_copy's metabolites are instances from model_copy
    # and not instances from the original model.
    m1_key_in_r1_copy_stoich = None
    for met_key in r1_copy_from_model.metabolites:
        if met_key.id == "m1_c":
            m1_key_in_r1_copy_stoich = met_key
            break

    assert m1_key_in_r1_copy_stoich is not None, (
        "Metabolite m1_c not found as a key in r1_copy.metabolites"
    )
    assert m1_key_in_r1_copy_stoich is m1_in_model_copy, (
        "Metabolite in r1_copy's stoich is not the instance from model_copy"
    )
    assert m1_key_in_r1_copy_stoich is not m1_orig_from_model, (
        "Metabolite in r1_copy's stoich IS an instance from \
        the original model (should be a copy)"
    )

    # Explicitly check if the *original m1 instance* is
    # a key in the copied reaction's metabolites
    # This tests that the reaction doesn't hold
    # references to metabolites from the wrong
    # (original) model
    is_orig_m1_instance_a_key_in_r1_copy = any(
        key_met is m1_orig_from_model for key_met in r1_copy_from_model.metabolites
    )
    assert not is_orig_m1_instance_a_key_in_r1_copy, (
        "The original m1 instance was found as a key in r1_copy.metabolites"
    )

    # Check GPR linking uses new gene instances in copy
    # r1_copy should be linked to g1_in_model_copy
    assert g1_in_model_copy in r1_copy_from_model.genes
    assert r1_copy_from_model in g1_in_model_copy.reactions

    # Ensure original gene is not linked to copied reaction
    assert not any(gene is g1_orig_from_model for gene in r1_copy_from_model.genes), (
        "The original gene instance is still referenced in the copied reaction's genes"
    )
    r1_orig_from_model = model.reactions.get_by_id("R1")  # Get original r1
    assert not any(rxn is r1_orig_from_model for rxn in g1_in_model_copy.reactions), (
        "The original reaction instance is still referenced in \
        the copied gene's reactions"
    )

    # Check objective (this part was likely already correct)
    assert model_copy._objective_expression_terms == model._objective_expression_terms
    assert model_copy.objective_direction == "min"

    # Modify copy and check original is not affected
    # (this part was likely already correct)
    m_new = StoikaMetabolite(id_="m_new", compartment="c")
    model_copy.add_metabolites([m_new])
    assert len(model.metabolites) == MODEL_OBJ_COUNT_THREE

    r1_copy_from_model.lower_bound = -10  # Use the r1_copy from model_copy
    assert r1_orig_from_model.lower_bound == 0  # Use r1_orig from original model

    model_copy.objective = {"R2": 1.0}
    assert model._objective_expression_terms == {"R1": 1.0, "R2": 0.5}

    model_copy.compartments["n"] = "nucleus"
    assert "n" not in model.compartments

    assert model_copy._solver_problem_dirty is True


def test_object_list() -> None:
    m1 = StoikaMetabolite(id_="m1")
    m2 = StoikaMetabolite(id_="m2")
    m1_alt = StoikaMetabolite(id_="m1", name="Met1")  # Same ID

    obj_list: ObjectList[StoikaMetabolite] = ObjectList()
    obj_list.add(m1)
    obj_list.add(m2)

    assert len(obj_list) == MODEL_OBJ_COUNT
    assert m1 in obj_list
    assert "m1" in obj_list._dict

    with pytest.raises(
        ValueError, match="Object with id 'm1' but different instance already exists."
    ):
        obj_list.add(m1_alt)  # Different instance, same ID

    obj_list.add(m1)  # Adding same instance again should do nothing if already present
    assert len(obj_list) == MODEL_OBJ_COUNT

    assert obj_list.get_by_id("m1") is m1
    with pytest.raises(KeyError):
        obj_list.get_by_id("m3")

    obj_list.remove(m1)
    assert m1 not in obj_list
    assert "m1" not in obj_list._dict
    assert len(obj_list) == 1

    obj_list.add(m1)  # Add it back
    obj_list.remove("m2")  # Remove by ID
    assert m2 not in obj_list
    assert "m2" not in obj_list._dict
    assert len(obj_list) == 1

    with pytest.raises(KeyError):
        obj_list.remove("non_existent_id")

    # Test query
    obj_list.add(m2)
    obj_list.add(StoikaMetabolite(id_="m1_extra"))
    queried = obj_list.query(re.compile(r"m1.*"))
    assert len(queried) == MODEL_OBJ_COUNT
    assert m1 in queried
    assert obj_list.get_by_id("m1_extra") in queried
