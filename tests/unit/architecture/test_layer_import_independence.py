"""The layer boundary, enforced at import time.

STRATA's first claim is that the biological specification, the abstract
mathematical programme and the solver-native execution are separately
identifiable objects. A necessary condition is that the layer-2 package can be
imported without transiting layer 3.

Until 2026-09-04 it could not. ``import stoika.optim`` failed outright:

    optim/__init__ -> optim/problem -> optim/variables -> utils/__init__
      -> utils/model_preparation -> analysis/__init__ -> analysis/medium_augmentation
      -> solvers/__init__ -> solvers/cplex_interface -> optim.problem (partial)
    ImportError: cannot import name 'AbstractOptimizationProblem'

It worked in practice only because every real entry point imported
``stoika`` first, in a luckier order. The backend adapters needed the
layer-2 types for annotations only, so they now import them under
``TYPE_CHECKING``.

These tests must run each import in a FRESH interpreter. Inside an already-warm
process every module is in ``sys.modules`` and the cycle cannot reproduce, so a
same-process import proves nothing.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
SRC = REPO_ROOT / "src"
#: The package as Python finds it (src/ in a checkout, site-packages otherwise).
PACKAGE = Path(importlib.util.find_spec("stoika").submodule_search_locations[0])

# Every module that must stand on its own, in dependency order.
LAYER_MODULES = [
    "stoika.optim",
    "stoika.optim.problem",
    "stoika.optim.variables",
    "stoika.optim.constraints",
    "stoika.optim.objective",
    "stoika.optim.problem_builder",
    "stoika.optim.canonical",
    "stoika.optim.inspection",
    "stoika.core.state_digest",
    "stoika.solvers",
    "stoika.solvers.interface",
    "stoika.solvers.gurobi_interface",
    "stoika.solvers.cplex_interface",
    "stoika.solvers.profiles",
    "stoika.io",
    "stoika.core",
    "stoika",
]


def _import_in_fresh_process(module: str) -> subprocess.CompletedProcess[str]:
    """Import `module` as the FIRST stoika import of a new interpreter."""
    return subprocess.run(
        [sys.executable, "-c", f"import {module}"],
        capture_output=True, text=True, timeout=300,
        env={"PYTHONPATH": str(SRC), "PATH": "/usr/bin:/bin", "HOME": str(Path.home())},
    )


@pytest.mark.parametrize("module", LAYER_MODULES)
def test_module_imports_as_the_first_stoika_import(module: str):
    """No module may depend on another having been imported first."""
    proc = _import_in_fresh_process(module)
    assert proc.returncode == 0, (
        f"`import {module}` fails as the first stoika import.\n"
        f"This is an import-order dependency, invisible in a warm process.\n"
        f"stderr:\n{proc.stderr[-2000:]}"
    )


def test_no_circular_import_error_text_anywhere():
    """A cycle can also surface as a partially-initialised-module error."""
    failures = []
    for module in LAYER_MODULES:
        proc = _import_in_fresh_process(module)
        if "circular import" in proc.stderr or "partially initialized" in proc.stderr:
            failures.append(module)
    assert not failures, f"circular import reported for: {failures}"


def test_the_backend_adapters_do_not_import_layer_two_at_runtime():
    """The layer-3 -> layer-2 edge must exist only for type checking.

    A runtime import here is what closed the cycle. Guard it as a budget so it
    cannot silently come back.
    """
    offenders: list[str] = []
    for name in ("interface.py", "gurobi_interface.py", "cplex_interface.py"):
        path = PACKAGE / "solvers" / name
        in_type_checking = False
        for lineno, raw in enumerate(path.read_text().splitlines(), 1):
            line = raw.rstrip()
            stripped = line.strip()
            if stripped.startswith("#"):
                continue  # prose about the boundary is not an import of it
            if line.startswith("if TYPE_CHECKING:"):
                in_type_checking = True
                continue
            # a non-indented, non-blank line ends the block
            if in_type_checking and line and not line.startswith((" ", "\t")):
                in_type_checking = False
            if not stripped.startswith(("from ", "import ")):
                continue
            if "stoika.optim" in stripped and not in_type_checking:
                offenders.append(f"{name}:{lineno}: {stripped}")
    assert not offenders, (
        "backend adapters import layer 2 at runtime, which closes the cycle:\n"
        + "\n".join(offenders)
    )


def test_optim_can_be_used_without_a_solver_module_being_imported_first():
    """Build a tiny abstract problem in a process that starts at layer 2."""
    script = (
        "import stoika.optim.problem as P\n"
        "from stoika.optim.variables import OptimizationVariable\n"
        "p = P.AbstractOptimizationProblem(name='layer2_only')\n"
        "p.add_variable(OptimizationVariable(name='v', lb=0.0, ub=1.0))\n"
        "assert len(p.variables) == 1\n"
        "print('OK')\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=300,
        env={"PYTHONPATH": str(SRC), "PATH": "/usr/bin:/bin", "HOME": str(Path.home())},
    )
    assert proc.returncode == 0, (
        f"layer 2 cannot be used standalone.\nstderr:\n{proc.stderr[-2000:]}"
    )
    assert "OK" in proc.stdout
