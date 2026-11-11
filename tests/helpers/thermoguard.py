"""Shared scaffolding for the thermodynamic-setup guard tests.

The guards these helpers serve were added on 2026-08-06 after five defects that
all shared one signature: the model loaded, the problem built and the solver
returned a number, while the thermodynamic layer was quietly not the one the
caller had configured. The tests therefore deliberately mis-configure something
and assert the engine now refuses it, so the fixtures here have to be able to
build *broken* models on purpose.

Lives in ``tests/helpers/`` rather than a ``conftest.py`` because the guards
span three source modules (``core/thermo_model.py``, ``core/reaction.py``,
``model_setup/thermo_setup.py``) whose tests live in two different directories.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import TYPE_CHECKING, Mapping

if TYPE_CHECKING:  # pragma: no cover - typing only
    from _pytest.logging import LogCaptureFixture

    from stoika.core.base_metabolic_model import BaseMetabolicModel

# tests/helpers/thermoguard.py -> tests/helpers -> tests -> repo root
TESTS_DIR: Path = Path(__file__).resolve().parents[1]
REPO_ROOT: Path = TESTS_DIR.parent

# --- tracked inputs: always present in a checkout ---------------------------
CORE_MODEL_JSON: Path = REPO_ROOT / "models/e_coli/e_coli_core/model.json"
CORE_LEXICON_CSV: Path = REPO_ROOT / "models/e_coli/e_coli_core/lexicon.csv"
ECOLI_COMPARTMENTS_JSON: Path = REPO_ROOT / "models/e_coli/e_coli_core/compartments.json"
# A syntactically valid lexicon whose one index entry names a metabolite that no
# model has. It parses, so the load *succeeds* and writes nothing -- the case
# the "matched 0 of N metabolites" guard exists to catch.
UNMATCHED_LEXICON_CSV: Path = TESTS_DIR / "data/lexicon_matching_no_metabolite.csv"
PSEUDOMONAS_COMPARTMENTS_JSON: Path = (
    REPO_ROOT / "models/pseudomonas/iJN1462/compartments.json"
)
# The as-published Pseudomonas GEM. Its compartments are named 'Cytosol',
# 'Periplasm' and 'Extra_organism', so pseudomonas.json's 'c'/'p'/'e' keys match
# none of them -- this file *is* the reproduction of defect 1.
IJN1462_SBML: Path = REPO_ROOT / "models/pseudomonas/iJN1462/model.xml"

# --- generated inputs: gitignored, absent in a fresh checkout ---------------
# Rebuild with ``python scripts/census/_curate_ijn1462.py --remap-compartments``
# (~5 min). Tests that need it must skip, not fail, when it is missing.
IJN1462_ANNOTATED_SBML: Path = REPO_ROOT / "models/pseudomonas/iJN1462/model_curated.xml"
# data/equilibrator_thermo/ is gitignored.
CORE_THERMO_DB_JSON: Path = REPO_ROOT / "models/e_coli/e_coli_core/thermo.json"


def load_core_model(
    rename_compartments: Mapping[str, str] | None = None,
) -> "BaseMetabolicModel":
    """Load ``e_coli_core``, optionally renaming its compartments.

    ``rename_compartments`` is how the defect-1 reproductions are built: giving
    the model compartment ids the curation file does not use is exactly the
    configuration that used to run at pH 7.0 / 0 mV without complaint.
    """
    from stoika.io import load_model

    model = load_model(str(CORE_MODEL_JSON))
    if not rename_compartments:
        return model

    for met in model.metabolites:
        if met.compartment in rename_compartments:
            met.compartment = rename_compartments[met.compartment]
    model.compartments = {
        rename_compartments.get(comp_id, comp_id): comp_name
        for comp_id, comp_name in model.compartments.items()
    }
    return model


def load_sbml_as_base_model(path: Path, model_id: str) -> "BaseMetabolicModel":
    """Read an SBML file through cobra and hand back a stoika base model."""
    import cobra

    from stoika.io.sbml_importer import from_cobra_model

    return from_cobra_model(cobra.io.read_sbml_model(str(path)), model_id=model_id)


def log_text(caplog: "LogCaptureFixture", level: int = logging.ERROR) -> str:
    """Every captured message at ``level`` or above, joined by newlines.

    Replaces the bespoke capture handler the pre-pytest version of these checks
    carried. Formatting matters: the guards log with ``%s`` placeholders, so the
    message has to be rendered before any substring assertion can mean anything.
    """
    return "\n".join(
        record.getMessage() for record in caplog.records if record.levelno >= level
    )
