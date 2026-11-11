"""Run the CENSUS tutorials and examples; each one checks its own results.

Scripts that need Gurobi are skipped cleanly when gurobipy is missing or no
licence lets it build a model; the certificate tutorial needs no solver.
"""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
NEEDS_GUROBI = [
    "tutorials/census/01_support_families.py",
    "tutorials/census/02_coverage_semantics.py",
    "examples/census/direct_union_e_coli_core.py",
]
NO_SOLVER = ["tutorials/census/03_certificate_check.py"]


def _gurobi_usable() -> bool:
    try:
        import gurobipy as gp

        with gp.Env(params={"OutputFlag": 0}) as env, gp.Model(env=env) as m:
            m.addVar()
            m.optimize()
        return True
    except Exception:  # noqa: BLE001 - no module, no licence, no token server
        return False


def _run(rel: str) -> None:
    done = subprocess.run([sys.executable, str(ROOT / rel)], cwd=ROOT, capture_output=True,
                          text=True, timeout=900, env={**os.environ, "OMP_NUM_THREADS": "1"})
    assert done.returncode == 0, f"{rel} failed:\n{done.stdout[-2000:]}\n{done.stderr[-4000:]}"


@pytest.mark.parametrize("rel", NO_SOLVER)
def test_solver_free_script_runs(rel):
    _run(rel)


@pytest.mark.parametrize("rel", NEEDS_GUROBI)
def test_gurobi_script_runs(rel):
    if not _gurobi_usable():
        pytest.skip("Gurobi is not installed or not licensed here")
    _run(rel)
