"""Helpers for comparing stoika outputs against MATLAB reference outputs.

MATLAB comparison is **informative-only** per DJ 2026-05-17 — the
MATLAB NIS / redGEM / redHUMAN pipelines are the algorithm-specification
source-of-truth, but they use different ID conventions, stoichiometric
treatments, and solver abstractions from stoika, so exact numerical
parity is not a validation gate. These helpers compute structural diffs
(Jaccard, set differences, count differences) and return them; tests
using them assert biological / structural correctness, not numerical
parity with MATLAB.

The dataclass and helpers here are deliberately stoichiometry-aware:
``compare_lumped_reactions`` matches lumps on their **overall
stoichiometry** rather than constituent-reaction IDs, because lump-back
of an alternative subnetwork can yield the same net reaction via
different intermediate reactions.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping


def _jaccard(a: set[str], b: set[str]) -> float | None:
    """Jaccard index ``|A ∩ B| / |A ∪ B|``. Returns ``None`` if both empty."""
    union = a | b
    if not union:
        return None
    return len(a & b) / len(union)


@dataclass
class MatlabComparisonResult:
    """Structured diff between a stoika output and a MATLAB reference.

    All set-valued attributes are keyed by category (``"reactions"``,
    ``"metabolites"``, ``"lumped_reactions"``, ...). Numeric attributes
    are ``None`` when the corresponding category is absent from both
    sides — a clearer signal than 0.0, which would falsely imply "we
    compared and found total disagreement".
    """

    jaccard_reactions: float | None = None
    jaccard_metabolites: float | None = None
    only_in_python: dict[str, set[str]] = field(default_factory=dict)
    only_in_matlab: dict[str, set[str]] = field(default_factory=dict)
    in_both: dict[str, set[str]] = field(default_factory=dict)
    python_count: dict[str, int] = field(default_factory=dict)
    matlab_count: dict[str, int] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    def summary(self) -> str:
        """Human-readable single-paragraph summary, suitable for test logs."""
        lines: list[str] = ["MATLAB comparison (informative-only):"]
        if self.jaccard_reactions is not None:
            lines.append(
                f"  reactions: Jaccard={self.jaccard_reactions:.3f} "
                f"(python={self.python_count.get('reactions', 0)}, "
                f"matlab={self.matlab_count.get('reactions', 0)})"
            )
        if self.jaccard_metabolites is not None:
            lines.append(
                f"  metabolites: Jaccard={self.jaccard_metabolites:.3f} "
                f"(python={self.python_count.get('metabolites', 0)}, "
                f"matlab={self.matlab_count.get('metabolites', 0)})"
            )
        for category in sorted(set(self.only_in_python) | set(self.only_in_matlab)):
            only_py = self.only_in_python.get(category, set())
            only_mat = self.only_in_matlab.get(category, set())
            if only_py or only_mat:
                lines.append(
                    f"  {category}: +{len(only_py)} python-only / "
                    f"+{len(only_mat)} matlab-only"
                )
        for note in self.notes:
            lines.append(f"  note: {note}")
        return "\n".join(lines)


def load_matlab_reference(path: Path | str) -> dict:
    """Load a MATLAB-derived JSON reference output.

    Expected location: ``tests/fixtures/mosaic/matlab_reference_outputs/``.
    See the README in that directory for the JSON schema.
    """
    return json.loads(Path(path).read_text())


def compare_reaction_sets(
    python_reactions: Iterable[str],
    matlab_reactions: Iterable[str],
) -> MatlabComparisonResult:
    """Compute Jaccard + set diffs over reaction IDs.

    Inputs are normalised to sets so callers can pass any iterable.
    """
    py = set(python_reactions)
    mat = set(matlab_reactions)
    return MatlabComparisonResult(
        jaccard_reactions=_jaccard(py, mat),
        only_in_python={"reactions": py - mat},
        only_in_matlab={"reactions": mat - py},
        in_both={"reactions": py & mat},
        python_count={"reactions": len(py)},
        matlab_count={"reactions": len(mat)},
    )


def compare_metabolite_sets(
    python_metabolites: Iterable[str],
    matlab_metabolites: Iterable[str],
) -> MatlabComparisonResult:
    """Compute Jaccard + set diffs over metabolite IDs."""
    py = set(python_metabolites)
    mat = set(matlab_metabolites)
    return MatlabComparisonResult(
        jaccard_metabolites=_jaccard(py, mat),
        only_in_python={"metabolites": py - mat},
        only_in_matlab={"metabolites": mat - py},
        in_both={"metabolites": py & mat},
        python_count={"metabolites": len(py)},
        matlab_count={"metabolites": len(mat)},
    )


def compare_model_outputs(
    python_reactions: Iterable[str],
    matlab_reactions: Iterable[str],
    python_metabolites: Iterable[str],
    matlab_metabolites: Iterable[str],
) -> MatlabComparisonResult:
    """Combined reactions + metabolites comparison (one call, one result)."""
    py_r, mat_r = set(python_reactions), set(matlab_reactions)
    py_m, mat_m = set(python_metabolites), set(matlab_metabolites)
    return MatlabComparisonResult(
        jaccard_reactions=_jaccard(py_r, mat_r),
        jaccard_metabolites=_jaccard(py_m, mat_m),
        only_in_python={"reactions": py_r - mat_r, "metabolites": py_m - mat_m},
        only_in_matlab={"reactions": mat_r - py_r, "metabolites": mat_m - py_m},
        in_both={"reactions": py_r & mat_r, "metabolites": py_m & mat_m},
        python_count={"reactions": len(py_r), "metabolites": len(py_m)},
        matlab_count={"reactions": len(mat_r), "metabolites": len(mat_m)},
    )


# Tolerance for matching lumped-reaction coefficients. Stoichiometry
# coefficients are typically small integers or simple fractions; a 1e-6
# tolerance distinguishes "same lump up to floating-point noise" from
# "genuinely different stoichiometry".
_STOICH_TOL = 1e-6


def _canonical_stoich_key(
    stoichiometry: Mapping[str, float], tol: float = _STOICH_TOL
) -> tuple[tuple[str, float], ...]:
    """Canonicalise a stoichiometry dict into a hashable key.

    Drops zero coefficients (within ``tol``), rounds to ``tol``-grid to
    absorb floating-point noise, and sorts by metabolite ID so two
    chemically identical lumps with different dict orderings produce the
    same key.
    """
    quantum = 1.0 / tol
    entries = [
        (met, round(coef * quantum) / quantum)
        for met, coef in stoichiometry.items()
        if abs(coef) > tol
    ]
    entries.sort()
    return tuple(entries)


def compare_lumped_reactions(
    python_lumps: list[Mapping],
    matlab_lumps: list[Mapping],
) -> MatlabComparisonResult:
    """Compare lumped-reaction lists by **overall stoichiometry**.

    Each lump is expected to be a dict with a ``"stoichiometry"`` key
    mapping metabolite IDs to coefficients (the
    ``LumpedReaction.stoichiometry`` shape). Two lumps match when their
    canonicalised stoichiometry keys (sorted, zero-stripped,
    tolerance-rounded) are identical — match-on-net-reaction, not
    match-on-id and not match-on-constituent-reactions, which would
    falsely diverge across alternative subnetworks that lump back to
    the same net reaction.
    """
    py_keys: dict[tuple, str] = {}
    for lump in python_lumps:
        stoich = lump.get("stoichiometry", {})
        py_keys[_canonical_stoich_key(stoich)] = str(lump.get("id", "<no id>"))

    mat_keys: dict[tuple, str] = {}
    for lump in matlab_lumps:
        stoich = lump.get("stoichiometry", {})
        mat_keys[_canonical_stoich_key(stoich)] = str(lump.get("id", "<no id>"))

    py_set = set(py_keys)
    mat_set = set(mat_keys)
    jaccard = _jaccard(py_set, mat_set)

    only_py_ids = {py_keys[k] for k in py_set - mat_set}
    only_mat_ids = {mat_keys[k] for k in mat_set - py_set}
    in_both_ids = {py_keys[k] for k in py_set & mat_set}

    result = MatlabComparisonResult(
        only_in_python={"lumped_reactions": only_py_ids},
        only_in_matlab={"lumped_reactions": only_mat_ids},
        in_both={"lumped_reactions": in_both_ids},
        python_count={"lumped_reactions": len(python_lumps)},
        matlab_count={"lumped_reactions": len(matlab_lumps)},
    )
    if jaccard is not None:
        result.notes.append(
            f"lumped_reactions Jaccard (stoichiometry-matched) = {jaccard:.3f}"
        )
    return result
