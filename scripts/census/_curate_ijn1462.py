#!/usr/bin/env python
"""CENSUS S0.1 — repair + curate iJN1462 (Pseudomonas putida).

Why this model needs its own script
-----------------------------------
The plain two-step recipe (``stoika-annotate-model`` then
``stoika-build-thermodb-from-equilibrator``) FAILS on iJN1462:

    cobra.io.sbml.CobraSBMLError: Required attribute 'id' cannot be found or
    parsed in '<Compartment>'.

Cause: two species in the raw SBML -- ``acmtsoxin_e`` and ``acmtsoxin_p`` --
carry no ``compartment`` attribute at all. cobra's *reader* tolerates this and
invents a fourth, blank-ID compartment; cobra's *writer* then emits
``<compartment constant="true"/>`` with no ``id``, which is invalid SBML. So
cobra cannot re-read the file it just wrote, and the annotate step's round-trip
destroys the model.

This script does the annotation WITHOUT depending on that round-trip: it repairs
the two species in memory (their compartment is unambiguous from the ``_e`` /
``_p`` ID suffix), patches the BiGG annotations, builds the thermo data
in-process, and only then writes a repaired SBML -- which it verifies by
reading back.

Run it AFTER the main chain finishes; the eQuilibrator compound cache is shared
and concurrent builds thrash it.

    python scripts/census/_curate_ijn1462.py
    python scripts/census/_curate_ijn1462.py --remap-compartments   # see below

--remap-compartments
--------------------
SEPARATE, UNRESOLVED ISSUE, off by default because it changes the model rather
than repairing it. iJN1462's compartment IDs are ``Cytosol`` / ``Periplasm`` /
``Extra_organism``, but ``models/pseudomonas/iJN1462/compartments.json`` is keyed
``c`` / ``p`` / ``e``. ThermoModel._load_compartment_data matches strictly by
ID with no name fallback, so the curated conditions are attached to three
phantom compartments holding zero metabolites, while the real compartments
silently keep the engine defaults (pH 7.0, I = 0.15 M, membrane potential
0 mV -- versus the curated cytosolic pH 7.6 and -150 mV). Nothing errors.
Every transport reaction loses its electrochemical term.

This does NOT affect the thermo JSON this script writes (that file is keyed by
metabolite ID), only the downstream TFBA instance. Passing the flag renames the
compartments to c/p/e so the curated file applies. It is left off by default
because it is an instance-definition decision, not a curation one.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "models" / "pseudomonas" / "iJN1462.xml"
REPAIRED = ROOT / "models" / "pseudomonas" / "iJN1462_annotated.xml"
OUT = ROOT / "data" / "equilibrator_thermo" / "iJN1462.json"
TIMING = ROOT / "logs" / "census" / "curate_iJN1462.timing.json"

# species whose `compartment` attribute is absent in the raw SBML; the correct
# compartment is unambiguous from the metabolite ID suffix
BLANK_COMPARTMENT_FIX = {
    "acmtsoxin_e": "Extra_organism",
    "acmtsoxin_p": "Periplasm",
}

COMPARTMENT_REMAP = {
    "Cytosol": "c",
    "Periplasm": "p",
    "Extra_organism": "e",
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--remap-compartments",
        action="store_true",
        help="rename Cytosol/Periplasm/Extra_organism to c/p/e so that "
        "models/pseudomonas/iJN1462/compartments.json actually applies",
    )
    args = ap.parse_args()

    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s"
    )
    log = logging.getLogger("curate_ijn1462")
    t0 = time.time()

    import cobra

    from stoika.cli.convert_thermodb import save_to_json
    from stoika.thermo.equilibrator import build_thermo_data_from_equilibrator
    from stoika.utils.model_annotation import populate_bigg_annotations_from_ids

    log.info("loading raw model %s", RAW)
    model = cobra.io.read_sbml_model(str(RAW))
    log.info(
        "loaded %r: %d metabolites, %d reactions, compartments %s",
        model.id,
        len(model.metabolites),
        len(model.reactions),
        dict(model.compartments),
    )

    # --- 1. repair the blank-compartment species ---------------------------
    n_fixed = 0
    for met_id, comp in BLANK_COMPARTMENT_FIX.items():
        try:
            met = model.metabolites.get_by_id(met_id)
        except KeyError:
            log.warning("expected blank-compartment metabolite %s not found", met_id)
            continue
        if not met.compartment:
            met.compartment = comp
            n_fixed += 1
            log.info("repaired %s -> compartment %r", met_id, comp)
    still_blank = [m.id for m in model.metabolites if not m.compartment]
    if still_blank:
        log.error("metabolites STILL without a compartment: %s", still_blank)
        return 1
    log.info("repaired %d blank-compartment metabolites", n_fixed)

    # cobra keeps the invented blank compartment in model.compartments; drop it
    # or the writer emits an id-less <compartment> again
    if "" in model.compartments:
        del model.compartments[""]
        log.info("dropped the blank-ID compartment entry")

    # --- 2. optional compartment remap -------------------------------------
    if args.remap_compartments:
        for met in model.metabolites:
            if met.compartment in COMPARTMENT_REMAP:
                met.compartment = COMPARTMENT_REMAP[met.compartment]
        model.compartments = {
            COMPARTMENT_REMAP.get(k, k): v for k, v in dict(model.compartments).items()
        }
        log.info("remapped compartments -> %s", dict(model.compartments))

    # --- 3. annotate --------------------------------------------------------
    n_patched = populate_bigg_annotations_from_ids(model)
    log.info("patched %d/%d metabolite annotations", n_patched, len(model.metabolites))

    # --- 4. write the repaired SBML and PROVE it reads back -----------------
    REPAIRED.parent.mkdir(parents=True, exist_ok=True)
    cobra.io.write_sbml_model(model, str(REPAIRED))
    log.info("wrote %s", REPAIRED)
    try:
        check = cobra.io.read_sbml_model(str(REPAIRED))
    except Exception:
        log.exception("REPAIRED MODEL STILL UNREADABLE -- aborting")
        return 1
    log.info(
        "verified re-read: %d metabolites, %d reactions, compartments %s",
        len(check.metabolites),
        len(check.reactions),
        dict(check.compartments),
    )

    # --- 5. build the thermo data in-process --------------------------------
    log.info("building eQuilibrator thermo data (this is the slow part)")
    thermo_data = build_thermo_data_from_equilibrator(
        model,
        p_h=7.6,
        ionic_strength_m=0.25,
        p_mg=3.0,
        temperature_k=298.15,
        rmse_inf_kj=1.0e5,
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    save_to_json(thermo_data, OUT)

    n_ok = sum(1 for e in thermo_data["metabolites"].values() if e.get("error") == "Nil")
    n_tot = len(thermo_data["metabolites"])
    dt = int(time.time() - t0)
    log.info("wrote %s: %d/%d metabolites resolved in %ds", OUT, n_ok, n_tot, dt)

    TIMING.parent.mkdir(parents=True, exist_ok=True)
    TIMING.write_text(
        json.dumps(
            {
                "model": "iJN1462",
                "rc": 0,
                "wall_clock_sec": dt,
                "model_path": str(REPAIRED),
                "remapped_compartments": bool(args.remap_compartments),
            }
        )
        + "\n"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
