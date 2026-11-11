# tests/unit/core/test_metabolite.py
import pytest

from stoika.core.metabolite import StoikaMetabolite

# Define constants for magic values
CHARGE_VALUE = -4.0
ALT_CHARGE_VALUE = -2.0
HASH_TEST_COUNT = 2
ITEM_COUNT_THRESHOLD = 5


# Simple fixture for a default metabolite
@pytest.fixture
def default_met() -> StoikaMetabolite:
    return StoikaMetabolite(id_="glc__D_c")


# Fixture for a more complete metabolite
@pytest.fixture
def atp_c() -> StoikaMetabolite:
    return StoikaMetabolite(
        id_="atp_c",
        name="ATP",
        formula="C10H12N5O13P3",
        charge=CHARGE_VALUE,
        compartment="c",
        annotation={"kegg.compound": "C00002", "biocyc": "META:ATP"},
        notes={"comment": "energy currency"},
        custom_attr="custom_val",
    )


def test_metabolite_creation_minimal(default_met: StoikaMetabolite) -> None:
    assert default_met.id == "glc__D_c"
    assert default_met.name == ""  # Default name is empty string
    assert default_met.formula is None
    assert default_met.charge is None
    assert default_met.compartment is None
    assert default_met.annotation == {}
    assert default_met.notes == {}
    assert default_met.thermo == {}
    assert default_met._unprocessed_attributes == {}


def test_metabolite_creation_full(atp_c: StoikaMetabolite) -> None:
    assert atp_c.id == "atp_c"
    assert atp_c.name == "ATP"
    assert atp_c.formula == "C10H12N5O13P3"
    assert atp_c.charge == CHARGE_VALUE
    assert atp_c.compartment == "c"
    assert atp_c.annotation["kegg.compound"] == "C00002"
    assert atp_c.notes["comment"] == "energy currency"
    assert atp_c._unprocessed_attributes["custom_attr"] == "custom_val"


def test_metabolite_id_constraints() -> None:
    with pytest.raises(ValueError, match="Metabolite ID must be a non-empty string"):
        StoikaMetabolite(id_="")
    with pytest.raises(ValueError, match="Metabolite ID must be a non-empty string"):
        StoikaMetabolite(id_=None)  # type: ignore[arg-type]
    # ID should not be changeable after creation if we uncomment
    # the setter @id.setter raise AttributeError
    # met = StoikaMetabolite(id="test")
    # with pytest.raises(AttributeError):
    #     met.id = "new_id"


def test_metabolite_charge_setter(default_met: StoikaMetabolite) -> None:
    default_met.charge = ALT_CHARGE_VALUE
    assert default_met.charge == ALT_CHARGE_VALUE
    default_met.charge = None
    assert default_met.charge is None
    with pytest.raises(
        TypeError, match="Charge for metabolite .* must be a number or None"
    ):
        default_met.charge = "not_a_number"  # type: ignore[assignment]


def test_metabolite_equality_and_hash(
    default_met: StoikaMetabolite, atp_c: StoikaMetabolite
) -> None:
    met1_alt = StoikaMetabolite(
        id_="glc__D_c", name="Glucose"
    )  # Same ID as default_met
    assert default_met == met1_alt
    assert hash(default_met) == hash(met1_alt)
    assert default_met != atp_c
    assert default_met != "glc__D_c"  # Test against different type

    met_set = {default_met, met1_alt, atp_c}
    assert len(met_set) == HASH_TEST_COUNT


def test_metabolite_repr_and_str(
    default_met: StoikaMetabolite, atp_c: StoikaMetabolite
) -> None:
    assert repr(default_met).startswith("<StoikaMetabolite glc__D_c at")
    assert str(default_met) == "glc__D_c"
    assert repr(atp_c).startswith("<StoikaMetabolite atp_c at")
    assert str(atp_c) == "atp_c"


def test_metabolite_copy_deepness(atp_c: StoikaMetabolite) -> None:
    atp_c.thermo = {"test_val": [1, 2]}
    atp_c.annotation["test_list"] = [3, 4]
    atp_c._unprocessed_attributes["test_dict_unprocessed"] = {"a": ITEM_COUNT_THRESHOLD}

    met_copy = atp_c.copy()

    # Assert they are different objects
    assert met_copy is not atp_c
    assert met_copy.annotation is not atp_c.annotation
    assert met_copy.notes is not atp_c.notes
    assert met_copy.thermo is not atp_c.thermo
    assert met_copy._unprocessed_attributes is not atp_c._unprocessed_attributes

    # Modify copy's mutable attributes
    met_copy.name = "ATP Copied"
    met_copy.annotation["kegg.compound"] = "MODIFIED"
    met_copy.annotation["test_list"].append(ITEM_COUNT_THRESHOLD)
    met_copy.thermo["deltaG"] = -30.5
    met_copy.thermo["test_val"].append(6)
    met_copy._unprocessed_attributes["custom_attr"] = "new_custom_val"
    met_copy._unprocessed_attributes["test_dict_unprocessed"]["a"] = 6

    # Check original is unchanged
    assert atp_c.name == "ATP"
    assert atp_c.annotation["kegg.compound"] == "C00002"
    assert atp_c.annotation["test_list"] == [
        3,
        4,
    ]  # This will fail if copy was shallow for list
    assert atp_c.thermo.get("deltaG") is None
    assert atp_c.thermo["test_val"] == [1, 2]  # This will fail if copy was shallow
    assert atp_c._unprocessed_attributes["custom_attr"] == "custom_val"
    assert (
        atp_c._unprocessed_attributes["test_dict_unprocessed"]["a"]
        == ITEM_COUNT_THRESHOLD
    )
