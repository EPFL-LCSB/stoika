"""Attest that a solver profile actually reached the solver.

`SolverConfig` describes what a caller *wants*. `GurobiInterface.set_parameter`
logs a warning and continues when a parameter will not take, and a config field
left unset inherits `DEFAULT_MILP_CONFIG` silently. Either way a run can report
a frozen tolerance it never applied -- which is what happened to the Yeast9
C3 localization, where the declared `FeasibilityTol = 1e-6` was recorded in the
contract and the solver ran at 1e-9.

The fix is not more care. It is reading the values back off the live solver
between build and optimize, and refusing to solve when they disagree.
"""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any

__all__ = [
    "DISCRETE_PARAMETERS",
    "ProfileAttestationError",
    "attest_solver_profile",
    "compare_profiles",
    "profile_hash",
    "read_effective_profile",
]

#: Parameters compared for exact equality rather than numeric closeness.
DISCRETE_PARAMETERS = frozenset({
    "Presolve",
    "IntegralityFocus",
    "ScaleFlag",
    "NumericFocus",
    "OutputFlag",
    "Threads",
    "Method",
    "Seed",
    "Aggregate",
})


class ProfileAttestationError(RuntimeError):
    """A requested solver parameter is not the one the live solver holds."""


def profile_hash(profile: dict[str, Any]) -> str:
    """A stable digest of a parameter mapping.

    Floats are rounded to 15 significant digits first so that a value that
    survives a set/read round trip hashes the same on both sides.
    """
    canonical = {
        name: (float(f"{value:.15g}") if isinstance(value, float) else value)
        for name, value in sorted(profile.items())
    }
    payload = json.dumps(canonical, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def read_effective_profile(solver: Any, names: list[str]) -> dict[str, Any]:
    """Read `names` back off a live, problem-loaded solver.

    A name the solver cannot report is recorded as ``None`` rather than
    omitted -- an absent value must stay visible, not be reconstructed.
    """
    effective: dict[str, Any] = {}
    for name in names:
        try:
            effective[name] = solver.get_parameter(name)
        except Exception:  # noqa: BLE001 -- an unreadable parameter is a finding
            effective[name] = None
    return effective


def compare_profiles(
    requested: dict[str, Any],
    effective: dict[str, Any],
    *,
    relative_tolerance: float = 1e-12,
) -> list[dict[str, Any]]:
    """One row per requested parameter, with the comparison rule applied.

    Discrete parameters must match exactly. Floating parameters match within
    the declared relative tolerance -- which defaults to a value tight enough
    that a genuine difference cannot hide inside it.
    """
    rows: list[dict[str, Any]] = []
    for name in sorted(requested):
        want = requested[name]
        got = effective.get(name)
        if got is None:
            agrees, rule = False, "unreadable"
        elif name in DISCRETE_PARAMETERS or not isinstance(want, float):
            agrees, rule = (got == want), "exact"
        else:
            agrees = math.isclose(float(got), float(want),
                                  rel_tol=relative_tolerance, abs_tol=0.0)
            rule = f"relative<={relative_tolerance:g}"
        rows.append({
            "parameter": name,
            "requested": want,
            "effective": got,
            "agrees": agrees,
            "comparison_rule": rule,
        })
    return rows


def attest_solver_profile(
    solver: Any,
    requested: dict[str, Any],
    *,
    required: tuple[str, ...] = (),
    relative_tolerance: float = 1e-12,
    raise_on_mismatch: bool = True,
) -> dict[str, Any]:
    """Read the profile back off `solver` and refuse to proceed on a mismatch.

    Call between building the problem (which applies the config) and
    optimizing. `required` names the parameters whose disagreement is fatal;
    the rest are recorded either way.
    """
    effective = read_effective_profile(solver, sorted(requested))
    diff = compare_profiles(requested, effective,
                            relative_tolerance=relative_tolerance)
    by_name = {row["parameter"]: row for row in diff}
    failed = [name for name in (required or tuple(requested))
              if not by_name.get(name, {"agrees": False})["agrees"]]

    try:
        version = ".".join(str(p) for p in solver.get_version())
    except Exception:  # noqa: BLE001
        version = "unknown"

    attestation = {
        "requested_profile_hash": profile_hash(requested),
        "effective_profile_hash": profile_hash(
            {k: v for k, v in effective.items() if v is not None}),
        "requested_vs_effective_diff": diff,
        "profile_application_assertion_passed": not failed,
        "failed_parameters": failed,
        "required_parameters": list(required),
        "relative_tolerance": relative_tolerance,
        "solver_version": version,
        "solver_name": getattr(solver, "get_solver_name", lambda: "unknown")(),
    }
    if failed and raise_on_mismatch:
        detail = "; ".join(
            f"{name}: requested {by_name[name]['requested']!r}, "
            f"effective {by_name[name]['effective']!r}" for name in failed)
        raise ProfileAttestationError(
            f"the live solver does not hold the requested profile -- {detail}")
    return attestation
