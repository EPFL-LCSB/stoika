"""Locate the repository root from a script or test, with or without git.

Scripts and tests read inputs relative to the repository root. In a git
checkout ``git rev-parse --show-toplevel`` gives it; an unpacked release
archive has no ``.git``, so the lookup falls back to walking up from the
calling file to the first folder that holds ``pyproject.toml``. This module
imports only the standard library, so importing it costs nothing and changes
no state of the calling process.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

#: A folder holding this file is the repository root.
ROOT_MARKER = "pyproject.toml"


def _git(folder: Path, *args: str) -> str | None:
    try:
        done = subprocess.run(["git", "-C", str(folder), *args],
                              capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        return None
    return done.stdout.strip() or None


def repository_root(start: str | Path | None = None) -> Path:
    """Root folder of the repository that contains ``start``.

    ``start`` is a file or folder inside the repository, normally the caller's
    ``__file__``; it defaults to the current directory. The git answer is used
    only when it holds ``pyproject.toml``, so a release copy placed inside some
    other git repository still resolves to its own root.
    """
    here = Path(start).resolve() if start is not None else Path.cwd().resolve()
    folder = here if here.is_dir() else here.parent
    top = _git(folder, "rev-parse", "--show-toplevel")
    if top is not None and (Path(top) / ROOT_MARKER).is_file():
        return Path(top)
    for candidate in (folder, *folder.parents):
        if (candidate / ROOT_MARKER).is_file():
            return candidate
    raise FileNotFoundError(
        f"no repository root (git checkout or folder holding {ROOT_MARKER}) "
        f"at or above {folder}")


def source_revision(root: str | Path) -> str | None:
    """Commit checked out at ``root``, or None outside a git checkout."""
    return _git(Path(root), "rev-parse", "HEAD")
