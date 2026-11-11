"""Repository-root lookup with and without a git checkout."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from stoika.repo_root import repository_root, source_revision


def _release_copy(tmp_path: Path) -> Path:
    root = tmp_path / "release"
    (root / "scripts" / "strata").mkdir(parents=True)
    (root / "pyproject.toml").write_text("[project]\nname = 'x'\n")
    script = root / "scripts" / "strata" / "run.py"
    script.write_text("")
    return script


def test_the_walk_finds_the_root_outside_a_git_checkout(tmp_path: Path) -> None:
    script = _release_copy(tmp_path)
    assert repository_root(script) == (tmp_path / "release").resolve()
    assert repository_root(script.parent) == (tmp_path / "release").resolve()
    assert source_revision(tmp_path / "release") is None


def test_a_git_root_without_pyproject_is_not_taken(tmp_path: Path) -> None:
    try:
        subprocess.run(["git", "init", "-q", str(tmp_path)], check=True,
                       capture_output=True)
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("git is not available")
    script = _release_copy(tmp_path)
    assert repository_root(script) == (tmp_path / "release").resolve()


def test_no_root_raises(tmp_path: Path) -> None:
    lone = tmp_path / "lone"
    lone.mkdir()
    if any((p / "pyproject.toml").is_file() for p in (lone, *lone.parents)):
        pytest.skip("a pyproject.toml exists above the temporary folder")
    with pytest.raises(FileNotFoundError):
        repository_root(lone)


def test_this_checkout_resolves_to_the_folder_holding_pyproject() -> None:
    root = repository_root(__file__)
    assert (root / "pyproject.toml").is_file()
    assert Path(__file__).resolve().is_relative_to(root)
