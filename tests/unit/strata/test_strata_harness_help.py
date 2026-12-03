"""The STRATA benchmark, cohort and archive entry points import and print --help
without any data, and the figure scripts depend only on scripts/strata/figures/_lib."""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[3]
STRATA = REPO / "scripts" / "strata"
ENTRY_POINTS = [
    "benchmark/arch_bench.py", "benchmark/arch_campaign.py", "benchmark/arch_gate.py",
    "benchmark/arch_provenance.py", "benchmark/run_edit_routes.py",
    "cohort/acquire_models_pilot.py", "cohort/acquire_models_original.py",
    "cohort/acquire_models_scale.py", "cohort/acquire_conditions.py", "cohort/run_cohort.py",
    "cohort/analyze_cohort.py", "cohort/review_cohort.py", "cohort/run_physiology.py",
    "cohort/run_respiratory.py", "cohort/review_respiratory.py",
    "benchmark/strata_run_ladder.py", "benchmark/strata_run_first_answer.py",
    "benchmark/strata_run_next_answer.py", "benchmark/strata_run_variability.py",
    "fetch_data_archive.py",
]
#: Code folders the lean script tree must not use.
RETIRED = re.compile(r"scripts/strata/(arch/|[a-z_]+_v\d+/)")


@pytest.fixture(scope="module")
def bare_tree(tmp_path_factory) -> Path:
    """A copy of the shipped scripts with configs/ and pyproject.toml, but no results/,
    data/ or models/."""
    root = tmp_path_factory.mktemp("bare")
    for name in ("figures", "benchmark", "cohort"):
        shutil.copytree(STRATA / name, root / "scripts/strata" / name,
                        ignore=shutil.ignore_patterns("__pycache__"))
    for name in ("fetch_data_archive.py", "data_archive_manifest.json"):
        shutil.copyfile(STRATA / name, root / "scripts/strata" / name)
    (root / "configs").symlink_to(REPO / "configs")
    (root / "pyproject.toml").symlink_to(REPO / "pyproject.toml")
    return root


@pytest.mark.parametrize("entry", ENTRY_POINTS)
def test_entry_point_shows_help_without_data(entry, bare_tree):
    env = {**os.environ, "PYTHONPATH": str(REPO / "src"), "OMP_NUM_THREADS": "1",
           "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    done = subprocess.run([sys.executable, str(bare_tree / "scripts/strata" / entry), "--help"],
                          capture_output=True, text=True, cwd=bare_tree, env=env, timeout=300)
    assert done.returncode == 0, done.stderr[-2000:]
    assert "usage:" in done.stdout


@pytest.mark.parametrize("ledger", ["benchmark/strata_ledger.py", "benchmark/perf_ledger.py",
                                    "benchmark/arch_ledger.py"])
def test_ledger_help_creates_no_ledger(ledger, bare_tree):
    env = {**os.environ, "PYTHONPATH": str(REPO / "src"), "OMP_NUM_THREADS": "1",
           "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    done = subprocess.run([sys.executable, str(bare_tree / "scripts/strata" / ledger), "--help"],
                          capture_output=True, text=True, cwd=bare_tree, env=env, timeout=300)
    assert done.returncode == 0, done.stderr[-2000:]
    assert "usage:" in done.stdout
    assert not sorted(bare_tree.rglob("*.sqlite*")), "--help created a ledger"


@pytest.mark.parametrize("script", ["benchmark/strata_measure_first_answer.py",
                                    "benchmark/strata_measure_tfa_strata.py"])
def test_measurement_scripts_default_to_the_drivers_ledger(script):
    text = (STRATA / script).read_text()
    assert re.search(r'add_argument\("--ledger", default="fig123"', text), script


def test_entry_points_are_documented():
    readmes = "".join((STRATA / d / "README.md").read_text()
                      for d in ("figures", "benchmark", "cohort"))
    for entry in ENTRY_POINTS[:-1]:
        assert Path(entry).name in readmes, entry


def test_lean_tree_uses_no_retired_folder():
    for folder in ("figures", "benchmark", "cohort"):
        for path in (STRATA / folder).rglob("*.py"):
            for number, line in enumerate(path.read_text().splitlines(), 1):
                assert not RETIRED.search(line), f"{path.relative_to(REPO)}:{number}: {line.strip()}"


def test_figure_chains_run_only_lib_modules():
    sys.path.insert(0, str(STRATA / "figures"))
    try:
        for script in sorted((STRATA / "figures").glob("*.py")):
            if script.name.startswith("_"):
                continue
            text = script.read_text()
            producers = re.findall(r"\('(scripts/[^']+\.py)'", text)
            assert producers, script.name
            assert all(p.startswith("scripts/strata/figures/_lib/") for p in producers), script.name
    finally:
        sys.path.remove(str(STRATA / "figures"))


def test_font_choice_is_explicit():
    text = (STRATA / "figures/_lib/style.py").read_text()
    assert "def pin_fonts" in text and "PUBLISHED" in text
    common = (STRATA / "figures/_common.py").read_text()
    assert "pin_for(" in common and "--mpl-config" not in common
