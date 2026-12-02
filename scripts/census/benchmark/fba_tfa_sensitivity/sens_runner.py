#!/usr/bin/env python
"""One run of a declared sensitivity family: the frozen ``fba_tfa/arm_runner.py``, unchanged, whose
family loader is replaced by :func:`load_families`.

For ``core_<variant>`` the loader first does exactly what the primary loader does for ``core`` (the
canonical rebuild and its identity check in a child process, then the frozen bundles), then builds the
variant TFA family with :func:`sens_family.build_variant`: the change-set check, the nesting check and
the check against the declared family fingerprints all raise on a violation (a ``runner_error``). The
derivation is part of the charged construction cost. The FBA family is the primary one, unchanged.

Started only by ``sens_driver.py``.
"""
from __future__ import annotations

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sens_family as sf  # noqa: E402  (puts the primary benchmark folder on sys.path)
import arm_runner  # noqa: E402

PRIMARY_LOAD_FAMILIES = arm_runner.load_families


def load_families(name: str, folder: Path):
    variant = sf.parse_family_name(name)
    fba, tfa, info = PRIMARY_LOAD_FAMILIES("core", folder)
    tfa_v, report = sf.build_variant(variant, fba, tfa, check_declared=True)
    return fba, tfa_v, {**info, "nesting": report["nesting"], "variant": report}


arm_runner.load_families = load_families

if __name__ == "__main__":
    raise SystemExit(arm_runner.main())
