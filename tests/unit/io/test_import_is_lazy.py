"""The FBA path must not import cobra, optlang or sympy.

`stoika.io.__init__` imports `sbml_importer` eagerly, and that module used
to carry a module-level `import cobra`. Importing cobra pulls in optlang and
sympy and costs ~1.0 s, against ~0.02 s for gurobipy alone, so every
stoika process paid a second of import time for a dependency the JSON and
MAT paths never touch. Measured, that was the whole of this package's startup
deficit against COBRApy.

The cost is easy to reintroduce by accident -- one convenience import at the
top of a module is all it takes, and nothing else would fail -- so it is pinned
here rather than left to reviewer vigilance.

cobra is still a real dependency: `load_cobra_model_from_sbml` and
`from_cobra_model` need it and import it themselves, at call time.
"""

from __future__ import annotations

import subprocess
import sys
import textwrap

import pytest

HEAVY = ("cobra", "optlang", "sympy")

#: the imports a plain FBA run performs
FBA_PATH = """
from stoika.core.thermo_model import ThermoModel
from stoika.io import load_model_auto_detect
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers import GurobiInterface
from stoika.solvers.config import DEFAULT_MILP_CONFIG
"""


def _imported_after(code: str) -> set[str]:
    """Run `code` in a FRESH interpreter and report which heavy packages it
    pulled in. A subprocess is required: this test cannot see its own
    already-imported modules."""
    script = textwrap.dedent(f"""
        import sys, json
        {textwrap.indent(code, ' ' * 8).strip()}
        print(json.dumps(sorted({{
            k.split('.')[0] for k in sys.modules
            if k.split('.')[0] in {HEAVY!r}
        }})))
    """)
    out = subprocess.run([sys.executable, "-c", script], capture_output=True,
                         text=True, timeout=300)
    assert out.returncode == 0, out.stderr[-2000:]
    return set(__import__("json").loads(out.stdout.strip().splitlines()[-1]))


def test_the_io_package_does_not_import_cobra():
    assert _imported_after("import stoika.io") == set()


def test_the_whole_fba_path_does_not_import_cobra():
    assert _imported_after(FBA_PATH) == set()


def test_sbml_importer_alone_does_not_import_cobra():
    """It needs cobra to DO its job, but not to be imported."""
    assert _imported_after("import stoika.io.sbml_importer") == set()


def test_no_module_level_cobra_import_in_the_io_package():
    """A static check, so the reason is visible at the point of the mistake."""
    import ast
    from pathlib import Path

    io_dir = Path(__file__).resolve().parents[3] / "src/stoika/io"
    offenders = []
    for path in sorted(io_dir.glob("*.py")):
        tree = ast.parse(path.read_text())
        for node in tree.body:            # module level only, not nested
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                names = [getattr(a, "name", "") or "" for a in node.names]
                mod = getattr(node, "module", "") or ""
                if any(n.split(".")[0] in HEAVY for n in names) or \
                        mod.split(".")[0] in HEAVY:
                    offenders.append(f"{path.name}:{node.lineno}")
    assert offenders == [], (
        f"module-level import of {HEAVY} in {offenders}. Import it inside the "
        "function that needs it: a top-level import here costs every "
        "stoika process ~1 s of startup.")


def test_cobra_is_still_reachable_when_actually_needed():
    """Laziness must not become absence."""
    from stoika.io import from_cobra_model, load_cobra_model_from_sbml
    assert callable(load_cobra_model_from_sbml)
    with pytest.raises(TypeError):
        from_cobra_model({"not": "a cobra model"})
