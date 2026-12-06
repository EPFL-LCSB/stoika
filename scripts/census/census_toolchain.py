"""Where the CENSUS scripts find the exact toolchain (docs/census/TOOLCHAIN.md).

One rule for every script and configuration file. A toolchain folder named
``exact-deps``, ``lpx-deps`` or ``scip-deps`` is ``$CENSUS_TOOLCHAIN/<name>``,
where ``CENSUS_TOOLCHAIN`` defaults to ``~/.local/share/census-toolchain``, the
install prefix that TOOLCHAIN.md uses. ``CENSUS_EXACT_DEPS``, ``CENSUS_LPX_DEPS``
and ``CENSUS_SCIP_DEPS`` each override one folder. An absolute path is used as
given.

* ``exact-deps``: Z3 4.15.8 and cvc5 1.4.1 (``pip install --target``);
* ``lpx-deps``: clingo 5.8.0 and clingo-lpx 1.3.0.post1 (the brave-reasoning
  comparison only);
* ``scip-deps``: PySCIPOpt 6.2.1 (floating-point SCIP cross-checks only).

The recorded runs used folders under ``/tmp`` of the authors' machine; their
records keep those recorded paths.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

DEFAULT_PREFIX = Path("~/.local/share/census-toolchain")
OVERRIDES = {"exact-deps": "CENSUS_EXACT_DEPS", "lpx-deps": "CENSUS_LPX_DEPS",
             "scip-deps": "CENSUS_SCIP_DEPS"}


def prefix() -> Path:
    """The toolchain install prefix: ``$CENSUS_TOOLCHAIN`` or ``~/.local/share/census-toolchain``."""
    return Path(os.environ.get("CENSUS_TOOLCHAIN") or DEFAULT_PREFIX).expanduser()


def folder(name: str | os.PathLike) -> Path:
    """The toolchain folder ``name`` (``exact-deps``, ``lpx-deps``, ``scip-deps``) or an absolute path."""
    if os.path.isabs(name):
        return Path(name)
    variable = OVERRIDES.get(str(name))
    if variable and os.environ.get(variable):
        return Path(os.environ[variable]).expanduser()
    return prefix() / str(name)


def exact_deps() -> Path:
    return folder("exact-deps")


def lpx_deps() -> Path:
    return folder("lpx-deps")


def scip_deps() -> Path:
    return folder("scip-deps")


def add_to_sys_path(*names: str | os.PathLike) -> list[str]:
    """Put the named folders first on ``sys.path``, the first name first; returns the paths."""
    paths = [str(folder(name)) for name in names]
    for path in reversed(paths):
        if path not in sys.path:
            sys.path.insert(0, path)
    return paths
