"""k* must be reported in original component coordinates, or not at all.

Four different integers have been observed under the single name ``z_star``:
the inactive-count over the counted universe, the same over an internally
reduced pool, the same over a phase sub-pool, and a ``-1`` sentinel meaning "no
master was solved".  Reading them uniformly gave k* = 10 where the reference
proves 3, and k* = 10 where the reference proves 1.  These tests pin the rule:
convert only when the basis is known to be the counted universe, otherwise
report ``None`` with the reason.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))
sys.path.insert(0, str(REPO / "src"))

from census_engine_adapter import (  # noqa: E402
    _from_backbone, _reduced_pool_from_summary,
)


@dataclass
class _Fake:
    positive_backbone: set
    negative_backbone: set
    flexible: set
    unknown: set
    z_star: float
    strategy: str = "x"
    n_milp_solves: int = 0
    wall_time_sec: float = 0.0
    proven_complete: bool = True
    extras: dict = field(default_factory=dict)


COUNTED = [f"r{i}" for i in range(12)]


def _res(z, extras=None, pos=None):
    return _from_backbone(
        _Fake(pos or {"r0"}, set(), set(), set(), z, extras=extras or {}),
        COUNTED, "m", "c", len(COUNTED))


# ---------------------------------------------------------------------------
# the four coordinates
# ---------------------------------------------------------------------------
def test_full_pool_converts_to_k_star():
    out = _res(9.0, {"preprocessing":
                     "EnumerationPreprocessing: 12 reactions → 12 need MILP"})
    assert out.k_star == 3
    assert "full counted pool" in out.k_star_evidence


def test_reduced_pool_is_refused_even_though_arithmetic_would_work():
    out = _res(2.0, {"preprocessing_pool_size": 5})
    assert out.k_star is None
    assert "INTERNALLY REDUCED pool" in out.k_star_evidence
    assert "5 of 12" in out.k_star_evidence


def test_reduced_pool_is_recovered_from_the_free_text_when_untyped():
    """Three of four backbone entries report the reduction only in prose."""
    out = _res(2.0, {"preprocessing":
                     "EnumerationPreprocessing: 12 reactions → 5 need MILP "
                     "(58.3% reduction)"})
    assert out.k_star is None
    assert "INTERNALLY REDUCED" in out.k_star_evidence


def test_the_sentinel_is_missing_not_zero():
    out = _res(-1.0)
    assert out.k_star is None
    assert "SENTINEL" in out.k_star_evidence
    assert "never measured" in out.k_star_evidence


def test_a_sub_pool_entry_never_converts():
    """hybrid_lprefix_probe's z* is taken over the unresolved sub-pool."""
    out = _from_backbone(
        _Fake({"r0"}, set(), set(), set(), 2.0, extras={}),
        COUNTED, "backbone.hybrid_lprefix_probe", "c", len(COUNTED))
    assert out.k_star is None
    assert "NOT derivable" in out.k_star_evidence


# ---------------------------------------------------------------------------
# the summary parser
# ---------------------------------------------------------------------------
def test_summary_parser_reads_the_engines_own_arrow():
    s = ("EnumerationPreprocessing: 12 reactions → 5 need MILP (58.3% "
         "reduction) | FVA-pre: 0 always_active, 5 always_inactive | "
         "Topology: 5 blocked, 2 subsets")
    assert _reduced_pool_from_summary(s) == 5


def test_summary_parser_returns_none_when_there_is_nothing_to_read():
    assert _reduced_pool_from_summary(None) is None
    assert _reduced_pool_from_summary("") is None
    assert _reduced_pool_from_summary("no numbers here") is None
    assert _reduced_pool_from_summary(12345) is None


# ---------------------------------------------------------------------------
# the bounds themselves stay in original coordinates
# ---------------------------------------------------------------------------
def test_bounds_are_reported_over_the_original_universe():
    out = _from_backbone(
        _Fake({"r0"}, {"r9"}, {"r1", "r2"}, {"r3"}, 9.0,
              extras={"preprocessing":
                      "EnumerationPreprocessing: 12 reactions → 12 need MILP"}),
        COUNTED, "m", "c", len(COUNTED))
    assert out.a_minus == frozenset({"r0", "r1", "r2"})
    assert out.a_plus == frozenset({"r0", "r1", "r2", "r3"})
    assert out.obligatory == frozenset({"r0"})
    assert out.excluded == frozenset({"r9"})
    assert out.a_minus <= out.a_plus
    assert out.a_plus <= set(COUNTED), "no component outside J may appear"


def test_components_outside_the_counted_universe_are_dropped_not_counted():
    out = _from_backbone(
        _Fake({"r0", "NOT_COUNTED"}, set(), set(), set(), 9.0,
              extras={"preprocessing":
                      "EnumerationPreprocessing: 12 reactions → 12 need MILP"}),
        COUNTED, "m", "c", len(COUNTED))
    assert "NOT_COUNTED" not in out.a_minus
    assert out.a_minus == frozenset({"r0"})
