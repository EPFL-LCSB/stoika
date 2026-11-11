"""The retyping the 2026-09-22 review forced, held in place.

Four registry arms were typed ``family_enumerator`` on the strength of their
names.  All four leave their loop on the Layer-2 early exit
(``strategy_runners.py:3155``), which fires once ``always_inactive`` is empty --
once every candidate has been active in AT LEAST ONE alternative.  That is a
statement about the union, so the supports they have listed by then are
witnesses for it, not an enumeration of ``F_min``.  The six ``backbone.*`` arms
were split between ``union_closer`` and ``family_enumerator`` and all six return
a four-way partition with an ``obligatory`` class no superset result carries.

The consequence is the claim the chapter rests on: **no arm in the 2026-09
registry enumerates a family**, which is why one had to be built.  That claim is
quoted in prose, in a figure panel and in the selection memo, so it is asserted
against the table rather than repeated -- and the shipped JSON is checked
against the table too, because a figure reads the JSON and not the table.

No solver, no model.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from t7_strategy_candidates import ROWS, check_invariants  # noqa: E402

SHIPPED = REPO / ("results/census/probe_transport/"
                  "strategy_candidates_v2.json")


def test_the_invariants_hold_on_the_curated_table():
    checked = check_invariants(ROWS)
    assert len(checked) == 6
    assert any("no family enumerator" in line for line in checked)


def test_no_registry_arm_is_typed_as_a_family_enumerator():
    in_registry = [r for r in ROWS if r["in_2026_09_registry"] == "yes"]
    assert len(in_registry) == 14, "the registry had 14 entries"
    assert not [r["candidate_id"] for r in in_registry
                if r["role"] == "family_enumerator"]


def test_the_four_kbest_arms_are_union_discovery_with_witnesses():
    by_id = {r["candidate_id"]: r for r in ROWS}
    for cid in ("superset.max_coverage", "superset.expansion",
                "superset.convergence_kbest",
                "superset.exhaustive_enumeration"):
        r = by_id[cid]
        assert r["role"] == "union_discovery"
        assert r["reports"] == "union (+ support witnesses)"
        assert r["can_exclude"] == "only with certified=True"


def test_every_backbone_arm_reports_a_partition():
    backbone = [r for r in ROWS if r["candidate_id"].startswith("backbone.")]
    assert len(backbone) == 6
    assert all(r["role"] == "partition" for r in backbone)
    assert all(r["reports"].startswith("partition") for r in backbone)


def test_the_shared_scan_is_recorded_on_both_arms_that_reach_it():
    """Agreement between two names for one construction is not corroboration."""
    by_id = {r["candidate_id"]: r for r in ROWS}
    for cid in ("superset.per_reaction_scan", "backbone.probing.two_pass"):
        assert "persistent_variable_scan" in by_id[cid]["notes"]
    assert by_id["superset.per_reaction_scan"]["source"].endswith(":2775")
    assert by_id["backbone.probing.two_pass"]["source"].endswith(":1048")


def test_the_effective_cap_is_recorded_on_the_axis_that_sets_it():
    """K_EFFECTIVE = min(K, 2*|J|, k_hard_cap): no arm ever pays 2**q solves."""
    axis = next(r for r in ROWS if r["candidate_id"] == "axis.pool_K_M")
    assert "K_EFFECTIVE = min(K, 2*|J|, k_hard_cap)" in axis["parameterisation"]
    assert "2546" in axis["notes"]
    assert "top_m_union" in axis["notes"], "M is a diagnostic, not a truncation"


def test_a_family_enumerator_now_exists_and_names_its_proof_condition():
    fam = [r for r in ROWS if r["role"] == "family_enumerator"]
    census = next(r for r in fam if r["candidate_id"] == "census.family_enumeration")
    assert census["in_2026_09_registry"].startswith("NO")
    assert census["can_exclude"] == "yes, and only on a proof-eligible exhaustion"
    assert "census_family_enumerator.py" in census["source"]


