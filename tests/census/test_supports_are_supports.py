"""A union is not a support, and a false support is not an acceptable arm.

Two defects found on 2026-09-22 while auditing the model-reduction workflow superset routes:

* ``_from_certified`` read ``entries[*]["active"]`` as a minimum support for
  EVERY strategy.  Two of them put the UNION there and say so in the engine —
  ``maxflip`` ("we don't track individual alternatives here since maxflip's
  primary output is the partition") and ``per_reaction_scan`` (one entry,
  ``"active": superset_union``).  The replay recorded a single "support" of size
  8, 9 or 10 against a reference ``k*`` of 1 to 4 on all 36 of those arms;
* ``judge`` computed ``supports_all_in_reference_family``, recorded ``False`` on
  nine arms, and accepted them anyway, because ``check_bounds`` only inspects
  ``A-`` and ``A+``.

No solver, no model.
"""
from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_engine_adapter import (  # noqa: E402
    ENUMERATING_STRATEGIES,
    PER_ALTERNATIVE_ENTRY_STRATEGIES,
    _from_certified,
)
from run_method_pilot import judge  # noqa: E402


class _Res:
    """The shape ``_from_certified`` reads off a Stage-4 result."""

    def __init__(self, *, superset, entries, absent=(), undefined=(),
                 z_star=2.0, proven_complete=True):
        self.superset = set(superset)
        self.certified_absent = set(absent)
        self.undefined = set(undefined)
        self.entries = list(entries)
        self.z_star = z_star
        self.p_floor = 0.0
        self.n_solutions = len(entries)
        self.proven_complete = proven_complete
        self.p_floor_certified = True
        self.converged_by = "test"


COUNTED = ["a", "b", "c", "d"]


def test_maxflip_and_the_scan_report_no_supports_at_all():
    """Their single entry is the union; recording it as a support is the bug."""
    res = _Res(superset={"a", "b", "c"},
               entries=[{"rank": 0, "active": {"a", "b", "c"}}])
    for mid in ("superset.maxflip", "superset.per_reaction_scan"):
        out = _from_certified(res, COUNTED, mid, "case", len(COUNTED))
        assert out.supports == [], f"{mid} must not claim a support"
        assert out.family_closed is False, f"{mid} cannot close a family"
        assert out.a_minus == frozenset({"a", "b", "c"}), "the union survives"


def test_a_per_alternative_strategy_still_reports_its_alternatives():
    res = _Res(superset={"a", "b", "c"},
               entries=[{"rank": 0, "active": {"a", "b"}},
                        {"rank": 1, "active": {"a", "c"}}])
    out = _from_certified(res, COUNTED, "superset.expansion", "case",
                          len(COUNTED))
    assert out.supports == [frozenset({"a", "b"}), frozenset({"a", "c"})]
    assert out.family_closed is False
    assert out.union_closed is False  # d was not classified by this stub
    assert out.unresolved == frozenset({"d"})


def test_maxflip_is_an_enumerator_but_not_a_per_alternative_reporter():
    """The two sets are deliberately different; the docstrings say why."""
    assert "superset.maxflip" in ENUMERATING_STRATEGIES
    assert "superset.maxflip" not in PER_ALTERNATIVE_ENTRY_STRATEGIES
    assert PER_ALTERNATIVE_ENTRY_STRATEGIES < ENUMERATING_STRATEGIES
    assert "superset.per_reaction_scan" not in ENUMERATING_STRATEGIES


def test_a_support_outside_the_reference_family_invalidates_the_arm():
    truth = {"union": ["a", "b", "c"], "k_star": 2,
             "family": [["a", "b"], ["a", "c"]]}
    res = _Res(superset={"a", "b", "c"},
               entries=[{"rank": 0, "active": {"a", "b"}},
                        {"rank": 1, "active": {"b", "c"}}])   # not in F_min
    out = _from_certified(res, COUNTED, "superset.expansion", "case",
                          len(COUNTED))
    v = judge(out, truth)
    assert v["supports_all_in_reference_family"] is False
    assert v["valid"] is False
    assert "not members of the reference family" in v["why_invalid"]


def test_an_arm_whose_supports_are_all_real_keeps_its_verdict():
    truth = {"union": ["a", "b", "c"], "k_star": 2,
             "family": [["a", "b"], ["a", "c"]]}
    res = _Res(superset={"a", "b", "c"},
               entries=[{"rank": 0, "active": {"a", "b"}}])
    out = _from_certified(res, COUNTED, "superset.expansion", "case",
                          len(COUNTED))
    v = judge(out, truth)
    assert v["supports_all_in_reference_family"] is True
    assert v["valid"] is True
    assert "why_invalid" not in v


def test_an_arm_that_reports_no_supports_is_judged_on_its_bounds_alone():
    truth = {"union": ["a", "b", "c"], "k_star": 2,
             "family": [["a", "b"], ["a", "c"]]}
    res = _Res(superset={"a", "b", "c"},
               entries=[{"rank": 0, "active": {"a", "b", "c"}}])
    out = _from_certified(res, COUNTED, "superset.maxflip", "case",
                          len(COUNTED))
    v = judge(out, truth)
    assert "supports_all_in_reference_family" not in v
    assert v["valid"] is True, "a union-only arm is not wrong, just less"
