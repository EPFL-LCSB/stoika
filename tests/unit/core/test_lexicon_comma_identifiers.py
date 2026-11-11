"""A quoted comma in a lexicon value is data, not a separator.

Thermodynamic databases keyed by compound *name* routinely carry commas:
``phosphatidate (1-16:1, 2-18:1)``, ``Trans,Cis-Octadeca-2,9-Dienoyl Coenzyme
A``. A CSV writes those quoted, so the reader hands back one field. Splitting
that field on its commas produced two identifiers matching nothing, the
metabolite got no Δ_f G'°, and every reaction touching it silently lost its
Gibbs constraint -- no warning, just fewer rows.

On the yETFL yeast package that cost 765 reactions of thermodynamic coverage,
204 of them carrying windows that forbid a direction the model otherwise allows.
"""

from __future__ import annotations

import csv
import subprocess
from pathlib import Path

import pytest

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)


def _parse(tmp_path, value: str) -> list[str]:
    """Run one lexicon value through the real public loader and read the ids back.

    ``e_coli_core`` is used only as a carrier: the lexicon names one of its
    metabolites and nothing else about the model matters here.
    """
    from stoika.core.thermo_model import ThermoModel
    from tests.helpers.thermoguard import load_core_model

    tm = ThermoModel(id_or_model=load_core_model(), name="lexcomma")
    target = tm.metabolites[0].id

    lex = tmp_path / "lexicon.csv"
    with open(lex, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["", "seed_id"])
        w.writerow([target, value])

    tm.load_lexicon_and_compartment_data(lexicon_filepath=str(lex))
    return tm.metabolites.get_by_id(target).annotation.get("seed.compound", [])


@pytest.mark.parametrize("value", [
    "phosphatidate (1-16:1, 2-18:1)",
    "Trans,Cis-Octadeca-2,9-Dienoyl Coenzyme A",
    "3,3''-diiodo-L-thyronine 4''-O-sulfate",
    "1,2-diacylglycerol 3-diphosphate (1-16:0, 2-16:1)",
])
def test_a_comma_bearing_name_stays_one_identifier(tmp_path, value):
    assert _parse(tmp_path, value) == [value]


def test_a_plain_identifier_is_unchanged(tmp_path):
    assert _parse(tmp_path, "cpd00201") == ["cpd00201"]


def test_an_explicit_bracketed_list_is_still_a_list(tmp_path):
    assert _parse(tmp_path, "['cpd00001', 'cpd00002']") == ["cpd00001", "cpd00002"]


@pytest.mark.parametrize("lexicon,minimum", [
    ("models/yeast/yeast8.3.4/thermo/lexicon.csv", 100),
    ("models/human/recon3d/lexicon.csv", 100),
])
def test_the_shipped_lexicons_really_do_carry_comma_bearing_names(lexicon, minimum):
    """If these ever stop carrying commas the test above stops guarding anything."""
    path = ROOT / lexicon
    if not path.exists():
        pytest.skip(f"{lexicon} is not on this machine")
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))[1:]
    with_comma = [r[1] for r in rows if len(r) > 1 and "," in r[1]]
    assert len(with_comma) >= minimum, (
        f"{lexicon} carries only {len(with_comma)} comma-bearing values")
