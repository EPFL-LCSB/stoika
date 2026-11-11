"""Table builders: each returns the rows of one paper table from recorded results.

A builder takes the data root (the folder holding ``results/census/``) and
returns a list of rows, header first, every cell a string. Only tables whose
cells are computed from one recorded summary have a builder here; the others
are hand-maintained in the manuscript (see the README of this folder).
"""

from __future__ import annotations

import json
from pathlib import Path

MAINTENANCE_SUMMARY = "results/census/maintenance_summary/summary.json"


def _interval(lo, hi) -> str:
    return str(lo) if lo == hi else f"{lo}–{hi if hi is not None else '?'}"


def maintenance_unions(data_root: Path) -> list[list[str]]:
    """Table A: maintenance unions in the predeclared P. putida family.

    Same selection and order as the manuscript table: every maintenance union
    at absolute ceilings 10, 11 and 16, as recorded, with its layer, activity
    floor and participation bounds (equal endpoints = qualified closure).
    """
    report = json.loads((Path(data_root) / MAINTENANCE_SUMMARY).read_text())
    if not (report["qualification_passed"] and report["all_ledgers_closed"]):
        raise SystemExit(f"{MAINTENANCE_SUMMARY}: the recorded study did not pass qualification")
    rows = [["Layer", "Activity floor", "Absolute ceiling", "Participation bounds"]]
    for u in report["unions"]:
        if u["task"] != "maintenance" or u["absolute_ceiling"] not in (10, 11, 16):
            continue
        floor = {1e-7: "10^-7", 1e-6: "10^-6"}[u["epsilon"]]
        rows.append([u["layer"].upper(), floor, str(u["absolute_ceiling"]),
                     _interval(u["inner_size"], u["outer_size"])])
    return rows
