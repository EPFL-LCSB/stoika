"""Every paper figure and table script imports and prints --help without any data."""
from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

FIGURES = Path(__file__).resolve().parents[3] / "scripts" / "strata" / "figures"
SCRIPTS = sorted(p for p in FIGURES.glob("*.py") if not p.name.startswith("_"))


def test_one_script_per_paper_figure():
    names = {p.stem.split("_")[0] for p in SCRIPTS}
    # v3 numbering: four main figures, Figs S1-S19
    assert {f"fig{i}" for i in range(1, 5)} <= names
    assert not {f"fig{i}" for i in range(5, 10)} & names
    assert {f"figS{i}" for i in range(1, 20)} <= names
    assert any(n.startswith("table") for n in names)


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.stem)
def test_script_imports_and_shows_help(script, monkeypatch):
    monkeypatch.syspath_prepend(str(FIGURES))
    spec = importlib.util.spec_from_file_location(f"paper_{script.stem}", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.__doc__ and module.CHAIN and module.PRODUCTS
    done = subprocess.run([sys.executable, str(script), "--help"], capture_output=True,
                          text=True, cwd=FIGURES, timeout=120)
    assert done.returncode == 0, done.stderr
    assert "--data-root" in done.stdout and "--out-dir" in done.stdout
