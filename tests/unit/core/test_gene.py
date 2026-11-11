# tests/unit/core/test_gene.py
import pytest

from stoika.core.gene import StoikaGene
from stoika.core.reaction import StoikaReaction  # For type hint and dummy object

# Constants
HASH_TEST_COUNT = 2


@pytest.fixture
def default_gene() -> StoikaGene:
    return StoikaGene(id_="g1")


@pytest.fixture
def gene_with_data() -> StoikaGene:
    return StoikaGene(
        id_="b0001",
        name="thrL",
        annotation={"kegg.gene": "eco:b0001"},
        notes={"function": "leader peptide"},
        custom="gene_val",
    )


def test_gene_creation_minimal(default_gene: StoikaGene) -> None:
    assert default_gene.id == "g1"
    assert default_gene.name == ""
    assert default_gene.annotation == {}
    assert default_gene.notes == {}
    assert default_gene._unprocessed_attributes == {}
    assert len(default_gene.reactions) == 0


def test_gene_creation_full(gene_with_data: StoikaGene) -> None:
    assert gene_with_data.id == "b0001"
    assert gene_with_data.name == "thrL"
    assert gene_with_data.annotation["kegg.gene"] == "eco:b0001"
    assert gene_with_data.notes["function"] == "leader peptide"
    assert gene_with_data._unprocessed_attributes["custom"] == "gene_val"


def test_gene_id_constraints() -> None:
    with pytest.raises(ValueError, match="Gene ID must be a non-empty string"):
        StoikaGene(id_="")


def test_gene_equality_and_hash(
    default_gene: StoikaGene, gene_with_data: StoikaGene
) -> None:
    gene1_alt = StoikaGene(id_="g1", name="Gene One")
    assert default_gene == gene1_alt
    assert hash(default_gene) == hash(gene1_alt)
    assert default_gene != gene_with_data

    gene_set = {default_gene, gene1_alt, gene_with_data}
    assert len(gene_set) == HASH_TEST_COUNT


def test_gene_copy_deepness(gene_with_data: StoikaGene) -> None:
    gene_with_data.annotation["test_list"] = [1, 2]
    gene_copy = gene_with_data.copy()

    assert gene_copy is not gene_with_data
    assert gene_copy.id == gene_with_data.id
    assert gene_copy.annotation is not gene_with_data.annotation  # Due to deepcopy

    gene_copy.name = "thrL_copy"
    gene_copy.annotation["new_key"] = "new_val"
    gene_copy.annotation["test_list"].append(3)

    assert gene_with_data.name == "thrL"
    assert "new_key" not in gene_with_data.annotation
    assert gene_with_data.annotation["test_list"] == [
        1,
        2,
    ]  # Check deepcopy worked for list

    # Note: _reactions set is not part of gene.copy() logic directly,
    # as it's a relationship managed by the model.
    assert len(gene_copy.reactions) == 0


# Test _add_reaction and _remove_reaction (these are 'protected' but testable)
def test_gene_reaction_linkage(default_gene: StoikaGene) -> None:
    # Create actual StoikaReaction instances instead of dummy objects
    rxn1 = StoikaReaction(id_="R1")
    rxn2 = StoikaReaction(id_="R2")

    assert len(default_gene.reactions) == 0
    default_gene._add_reaction(rxn1)
    assert len(default_gene.reactions) == 1
    assert rxn1 in default_gene.reactions

    default_gene._add_reaction(rxn1)  # Adding same should not increase count
    assert len(default_gene.reactions) == 1

    default_gene._add_reaction(rxn2)
    assert len(default_gene.reactions) == HASH_TEST_COUNT
    assert rxn2 in default_gene.reactions

    default_gene._remove_reaction(rxn1)
    assert len(default_gene.reactions) == 1
    assert rxn1 not in default_gene.reactions
    assert rxn2 in default_gene.reactions

    default_gene._remove_reaction(StoikaReaction(id_="R_non_existent"))
    assert len(default_gene.reactions) == 1

    with pytest.raises(TypeError):
        default_gene._add_reaction("not_a_reaction_object")  # type: ignore[arg-type]
