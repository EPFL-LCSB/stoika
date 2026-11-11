"""Run every STRATA tutorial source and example as a script; each must exit 0.

The tutorials (tutorials/strata/*.py, jupytext percent sources) and examples
(examples/strata/*.py) end with assertions on their own results, so a zero
exit status means their documented numbers still hold. Each runs in a fresh
interpreter from a temporary folder (so it cannot depend on the working
directory), with at most two Gurobi threads and one BLAS thread, and a
per-script timeout. The module is skipped when gurobipy or a working Gurobi
licence is unavailable.
"""
from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys

import pytest

gp = pytest.importorskip("gurobipy")

import stoika  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
TUTORIALS = sorted((ROOT / "tutorials" / "strata").glob("[0-9][0-9]_*.py"))
EXAMPLES = sorted((ROOT / "examples" / "strata").glob("*.py"))
THERMO_DATA = ROOT / "models" / "e_coli" / "e_coli_core" / "thermo.json"
TIMEOUT_SECONDS = 300

CASES = [pytest.param(p, (), id=f"tutorial/{p.name}") for p in TUTORIALS]
CASES += [pytest.param(p, (), id=f"example/{p.name}") for p in EXAMPLES]
CASES.append(pytest.param(ROOT / "examples/strata/fba_layers.py", ("--build-only",),
                          id="example/fba_layers.py--build-only"))

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module", autouse=True)
def _gurobi_licence() -> None:
    try:
        env = gp.Env(empty=True)
        env.setParam("OutputFlag", 0)
        env.start()
        gp.Model(env=env).dispose()
        env.dispose()
    except gp.GurobiError as error:
        pytest.skip(f"no working Gurobi licence: {error}")


def test_every_tutorial_and_example_is_collected() -> None:
    assert len(TUTORIALS) >= 5
    assert {p.name for p in EXAMPLES} >= {"medium_bounds.py", "fba_layers.py"}


@pytest.mark.parametrize(("script", "args"), CASES)
def test_script_runs_and_its_checks_pass(script: Path, args: tuple[str, ...],
                                         tmp_path: Path) -> None:
    if "thermo" in script.read_text() and not THERMO_DATA.is_file():
        pytest.skip(f"missing thermodynamic data {THERMO_DATA.relative_to(ROOT)}")
    # Gurobi reads gurobi.env from the working directory: cap any solver
    # model a script builds without an explicit thread count.
    (tmp_path / "gurobi.env").write_text("Threads 2\n")
    package_root = str(Path(stoika.__file__).resolve().parents[1])
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", MPLBACKEND="Agg",
               PYTHONPATH=os.pathsep.join(
                   filter(None, [package_root, os.environ.get("PYTHONPATH")])))
    result = subprocess.run(  # noqa: S603 - our own scripts
        [sys.executable, str(script), *args], cwd=tmp_path, env=env,
        capture_output=True, text=True, timeout=TIMEOUT_SECONDS, check=False)
    assert result.returncode == 0, (
        f"{script.relative_to(ROOT)} exited {result.returncode}\n"
        f"--- stdout (tail) ---\n{result.stdout[-2000:]}\n"
        f"--- stderr (tail) ---\n{result.stderr[-3000:]}")
