# tests/unit/core/test_reaction.py
import pytest

from stoika.core.gene import StoikaGene
from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import REACTION_INF_BOUND, StoikaReaction

# Constants
MAX_BOUND_VALUE = 100.0
BASIC_STOICH_COUNT = 2
METABOLITE_ADD_COUNT = 3
NEGATIVE_STOICH = -1.5
REVERSED_BOUND = -20
ALT_STOICH = 3.0

FWD_ONLY_BOUND = 10.0
STOICH_B_COEFF = 2.0
HIGHER_LOWER_BOUND = 20.0
NEGATIVE_UPPER_BOUND = -10.0


@pytest.fixture
def m_a() -> StoikaMetabolite:
    return StoikaMetabolite(id_="a_c", compartment="c")


@pytest.fixture
def m_b() -> StoikaMetabolite:
    return StoikaMetabolite(id_="b_c", compartment="c")


@pytest.fixture
def m_c() -> StoikaMetabolite:
    return StoikaMetabolite(id_="c_c", compartment="c")


@pytest.fixture
def g1() -> StoikaGene:
    return StoikaGene(id_="g1")


@pytest.fixture
def g2() -> StoikaGene:
    return StoikaGene(id_="g2")


@pytest.fixture
def simple_rxn(m_a: StoikaMetabolite, m_b: StoikaMetabolite) -> StoikaReaction:
    rxn = StoikaReaction(id_="R1", name="A to B")
    rxn.add_metabolites({m_a: -1.0, m_b: 1.0})
    return rxn


def test_reaction_creation_minimal() -> None:
    rxn = StoikaReaction(id_="RXN001")
    assert rxn.id == "RXN001"
    assert rxn.name == ""
    assert rxn.subsystem is None
    assert rxn.lower_bound == -REACTION_INF_BOUND
    assert rxn.upper_bound == REACTION_INF_BOUND
    assert rxn.gene_reaction_rule is None
    assert len(rxn.metabolites) == 0
    assert len(rxn.genes) == 0
    assert rxn.model is None
    assert rxn.reversibility is True  # Default bounds
    assert rxn.is_exchange is False  # No metabolites yet


def test_reaction_creation_full(
    m_a: StoikaMetabolite, m_b: StoikaMetabolite
) -> None:
    rxn = StoikaReaction(
        id_="R_test",
        name="Test Reaction",
        subsystem="Central Carbon",
        lower_bound=0.0,
        upper_bound=MAX_BOUND_VALUE,
        gene_reaction_rule="g1 and g2",
        annotation={"sbo": "SBO:0000176"},
        notes={"comment": "test"},
    )
    rxn.add_metabolites({m_a: -1, m_b: STOICH_B_COEFF})
    assert rxn.id == "R_test"
    assert rxn.name == "Test Reaction"
    assert rxn.subsystem == "Central Carbon"
    assert rxn.lower_bound == 0.0
    assert rxn.upper_bound == MAX_BOUND_VALUE
    assert rxn.gene_reaction_rule == "g1 and g2"
    assert rxn.metabolites[m_a] == -1
    assert rxn.metabolites[m_b] == STOICH_B_COEFF
    assert rxn.reversibility is False  # lb=0


def test_reaction_add_metabolites(
    simple_rxn: StoikaReaction,
    m_a: StoikaMetabolite,
    m_b: StoikaMetabolite,
    m_c: StoikaMetabolite,
) -> None:
    assert len(simple_rxn.metabolites) == BASIC_STOICH_COUNT
    assert simple_rxn.metabolites[m_a] == -1.0
    assert simple_rxn.metabolites[m_b] == 1.0

    # Add new metabolite
    simple_rxn.add_metabolites({m_c: 1.0})
    assert len(simple_rxn.metabolites) == METABOLITE_ADD_COUNT
    assert simple_rxn.metabolites[m_c] == 1.0

    # Modify existing metabolite
    simple_rxn.add_metabolites({m_a: -0.5})  # combine=True by default
    assert simple_rxn.metabolites[m_a] == NEGATIVE_STOICH

    # Overwrite existing metabolite
    simple_rxn.add_metabolites({m_b: ALT_STOICH}, combine=False)
    assert simple_rxn.metabolites[m_b] == ALT_STOICH

    # Add to zero out a metabolite
    simple_rxn.add_metabolites({m_c: -1.0})
    assert m_c not in simple_rxn.metabolites
    assert len(simple_rxn.metabolites) == BASIC_STOICH_COUNT

    with pytest.raises(TypeError):
        simple_rxn.add_metabolites({"not_a_met_obj": 1.0})  # type: ignore[dict-item]
    with pytest.raises(TypeError):
        simple_rxn.add_metabolites({m_a: "not_a_coeff"})  # type: ignore[dict-item]


def test_reaction_remove_metabolites(
    simple_rxn: StoikaReaction, m_a: StoikaMetabolite, m_b: StoikaMetabolite
) -> None:
    simple_rxn.remove_metabolites([m_a])
    assert m_a not in simple_rxn.metabolites
    assert m_b in simple_rxn.metabolites
    assert len(simple_rxn.metabolites) == 1

    simple_rxn.remove_metabolites(
        [m_b, StoikaMetabolite(id_="non_existent")]
    )  # Test removing non-existent
    assert len(simple_rxn.metabolites) == 0


def test_reaction_bounds_setter(simple_rxn: StoikaReaction) -> None:
    simple_rxn.lower_bound = 0
    assert simple_rxn.lower_bound == 0
    assert simple_rxn.reversibility is False

    simple_rxn.upper_bound = FWD_ONLY_BOUND
    assert simple_rxn.upper_bound == FWD_ONLY_BOUND

    # Test lb > ub
    simple_rxn.lower_bound = HIGHER_LOWER_BOUND
    assert simple_rxn.lower_bound == HIGHER_LOWER_BOUND
    assert simple_rxn.upper_bound == HIGHER_LOWER_BOUND  # Should be adjusted

    simple_rxn.upper_bound = NEGATIVE_UPPER_BOUND
    assert simple_rxn.upper_bound == NEGATIVE_UPPER_BOUND
    assert simple_rxn.lower_bound == NEGATIVE_UPPER_BOUND  # Should be adjusted

    with pytest.raises(TypeError):
        simple_rxn.lower_bound = "text"  # type: ignore[assignment]
    with pytest.raises(TypeError):
        simple_rxn.upper_bound = "text"  # type: ignore[assignment]


def test_reaction_string(
    m_a: StoikaMetabolite, m_b: StoikaMetabolite, m_c: StoikaMetabolite
) -> None:
    rxn = StoikaReaction(id_="R_str")
    assert rxn.reaction_string == "Empty reaction"
    rxn.add_metabolites({m_a: -1, m_b: -2, m_c: 3})  # a_c + 2 b_c <=> 3 c_c
    rxn.lower_bound = -10
    rxn.upper_bound = 10
    assert rxn.reaction_string == "a_c + 2 b_c <=> 3 c_c"

    rxn.lower_bound = 0
    assert rxn.reaction_string == "a_c + 2 b_c --> 3 c_c"

    rxn.upper_bound = 0
    rxn.lower_bound = -10  # Make it reverse only
    assert rxn.reaction_string == "3 c_c --> a_c + 2 b_c"  # String shows net reverse

    rxn_fwd_only_no_coeff = StoikaReaction(id_="R_fwd")
    rxn_fwd_only_no_coeff.add_metabolites({m_a: -1, m_b: 1})
    rxn_fwd_only_no_coeff.lower_bound = 0
    assert rxn_fwd_only_no_coeff.reaction_string == "a_c --> b_c"

    rxn_blocked = StoikaReaction(id_="R_block")
    rxn_blocked.add_metabolites({m_a: -1, m_b: 1})
    rxn_blocked.lower_bound = 0
    rxn_blocked.upper_bound = 0
    assert rxn_blocked.reaction_string == "a_c --- b_c"


def test_reaction_is_exchange(
    simple_rxn: StoikaReaction, m_a: StoikaMetabolite
) -> None:
    assert simple_rxn.is_exchange is False
    exchange_rxn = StoikaReaction(id_="EX_a")
    exchange_rxn.add_metabolites({m_a: -1})
    assert exchange_rxn.is_exchange is True


def test_reaction_copy_deepness(
    m_a: StoikaMetabolite, m_b: StoikaMetabolite, g1: StoikaGene
) -> None:
    rxn_orig = StoikaReaction(id_="R_orig", name="Original", gene_reaction_rule="g1")
    rxn_orig.add_metabolites({m_a: -1, m_b: 1})
    rxn_orig.thermo = {
        "dG": REVERSED_BOUND,
        "bounds_var": [m_a],
    }  # m_a is a StoikaMetabolite
    rxn_orig.annotation["original_list"] = [1, 2, 3]
    rxn_orig._flux = FWD_ONLY_BOUND
    # Genes are linked by model, but can test _add_gene
    # directly for copy behavior of set
    rxn_orig._add_gene(g1)

    rxn_copy = rxn_orig.copy()

    assert rxn_copy is not rxn_orig
    assert rxn_copy.id == rxn_orig.id
    assert rxn_copy.metabolites is not rxn_orig.metabolites  # Dict is shallow copied
    assert rxn_copy.metabolites[m_a] == -1  # Values are copied
    assert (
        m_a in rxn_copy.metabolites
    )  # Metabolite objects are references, which is fine

    assert rxn_copy.thermo is not rxn_orig.thermo  # Dict is copied
    assert rxn_copy.thermo["dG"] == REVERSED_BOUND
    assert (
        rxn_copy.thermo["bounds_var"] is not rxn_orig.thermo["bounds_var"]
    )  # List copied
    assert rxn_copy.annotation is not rxn_orig.annotation

    assert rxn_copy._flux == FWD_ONLY_BOUND
    assert (
        len(rxn_copy.genes) == 0
    )  # _genes set is not copied, reset for new reaction context

    # Modify copy
    rxn_copy.name = "Copied"
    rxn_copy.add_metabolites({m_b: 1})  # m_b becomes stoich 2
    rxn_copy.thermo["dG"] = -25
    rxn_copy.thermo["bounds_var"].append(m_b)
    rxn_copy.annotation["original_list"].append(4)

    # Check original
    assert rxn_orig.name == "Original"
    assert rxn_orig.metabolites[m_b] == 1
    assert rxn_orig.thermo["dG"] == REVERSED_BOUND
    assert (
        len(rxn_orig.thermo["bounds_var"]) == 1
    )  # Should be unchanged if deepcopy was done
    assert m_b not in rxn_orig.thermo["bounds_var"]
    assert rxn_orig.annotation["original_list"] == [1, 2, 3]

    # Check flux is independent
    rxn_copy.flux = 20.0
    assert rxn_orig.flux == FWD_ONLY_BOUND
