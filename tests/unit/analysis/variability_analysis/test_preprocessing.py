# File: tests/unit/analysis/variability_analysis/test_preprocessing.py
"""Unit tests for FVA preprocessing helpers.

Covers:
- Coupling ratios computed by ``preprocess_topology`` (correct sign for
  reactions reversed against their partner, exact magnitude when
  proportional).
- Subset envelope propagation (positive and negative ratios, None handling).
- Connected component decomposition.
- Mass-balance bound propagation on a hand-built model.
- F2C2-style refutation from a bag of flux vectors.
- ``preprocess_for_fva`` end-to-end produces a sound, reduced target list.
"""
from __future__ import annotations

import pytest

from stoika.analysis.topology import (
    preprocess_topology,
)
from stoika.analysis.variability_analysis.preprocessing import (
    FVAPreprocessingResult,
    _classify_fixed_and_blocked,
    compute_connected_components,
    compute_subset_envelope,
    detect_partial_coupling_from_flux_vectors,
    expand_subset_envelopes,
    preprocess_for_fva,
    propagate_bounds_via_mass_balance,
)
from stoika.core import StoikaMetabolite, StoikaReaction, ThermoModel


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _linear_chain_with_deadend() -> ThermoModel:
    """EX_A → A → R1 → B → R2 → C → DM_C; A → D (R_dead, blocked).

    Standard COBRA exchange convention: ``EX_A.add_metabolites({A: -1})``,
    so ``v_EX_A < 0`` means uptake. Mass balance on A then reads
    ``-v_EX_A - v_R1 - v_R_dead = 0`` → ``v_R1 = -v_EX_A``, giving the
    chain {EX_A, R1, R2, DM_C} a non-trivial steady-state cone.
    """
    model = ThermoModel("chain")
    A = StoikaMetabolite("A_c", compartment="c")
    B = StoikaMetabolite("B_c", compartment="c")
    C = StoikaMetabolite("C_c", compartment="c")
    D = StoikaMetabolite("D_c", compartment="c")
    model.add_metabolites([A, B, C, D])

    EX_A = StoikaReaction("EX_A", lower_bound=-10, upper_bound=0)
    EX_A.add_metabolites({A: -1})
    R1 = StoikaReaction("R1", lower_bound=0, upper_bound=10)
    R1.add_metabolites({A: -1, B: 1})
    R2 = StoikaReaction("R2", lower_bound=0, upper_bound=10)
    R2.add_metabolites({B: -1, C: 1})
    DM_C = StoikaReaction("DM_C", lower_bound=0, upper_bound=1000)
    DM_C.add_metabolites({C: -1})
    R_dead = StoikaReaction("R_dead", lower_bound=0, upper_bound=10)
    R_dead.add_metabolites({A: -1, D: 1})

    for r in (EX_A, R1, R2, DM_C, R_dead):
        r.thermo = {"is_thermo_calculated": False}

    model.add_reactions([EX_A, R1, R2, DM_C, R_dead])
    return model


def _two_components() -> ThermoModel:
    """Two unconnected linear chains, sharing no metabolite."""
    model = ThermoModel("two_components")
    # Component 1: A1 → B1
    A1 = StoikaMetabolite("A1_c", compartment="c")
    B1 = StoikaMetabolite("B1_c", compartment="c")
    # Component 2: A2 → B2
    A2 = StoikaMetabolite("A2_c", compartment="c")
    B2 = StoikaMetabolite("B2_c", compartment="c")
    model.add_metabolites([A1, B1, A2, B2])

    EX1 = StoikaReaction("EX1", lower_bound=-10, upper_bound=0)
    EX1.add_metabolites({A1: -1})
    R1 = StoikaReaction("R1", lower_bound=0, upper_bound=10)
    R1.add_metabolites({A1: -1, B1: 1})
    DM1 = StoikaReaction("DM1", lower_bound=0, upper_bound=10)
    DM1.add_metabolites({B1: -1})

    EX2 = StoikaReaction("EX2", lower_bound=-10, upper_bound=0)
    EX2.add_metabolites({A2: -1})
    R2 = StoikaReaction("R2", lower_bound=0, upper_bound=10)
    R2.add_metabolites({A2: -1, B2: 1})
    DM2 = StoikaReaction("DM2", lower_bound=0, upper_bound=10)
    DM2.add_metabolites({B2: -1})

    for r in (EX1, R1, DM1, EX2, R2, DM2):
        r.thermo = {"is_thermo_calculated": False}
    model.add_reactions([EX1, R1, DM1, EX2, R2, DM2])
    return model


# ---------------------------------------------------------------------------
# Coupling ratios from preprocess_topology
# ---------------------------------------------------------------------------


def test_coupling_ratios_linear_chain_signs():
    model = _linear_chain_with_deadend()
    target = ["EX_A", "R1", "R2", "DM_C", "R_dead"]
    result = preprocess_topology(model, target)

    assert "R_dead" in result.blocked_reactions
    assert len(result.subsets) == 1
    members = result.subsets[0]
    assert set(members) == {"EX_A", "R1", "R2", "DM_C"}

    rep = next(iter(result.members_of.keys()))
    # Representative ratio is exactly 1.0 by construction.
    assert result.coupling_ratios[rep] == pytest.approx(1.0, abs=1e-12)
    # All other members have unit-magnitude ratios on this chain (no
    # stoichiometric multipliers other than ±1). EX_A has v_EX_A = -v_R1
    # etc., so depending on which one is the representative, ratios are
    # either {+1, -1, -1, -1} or {-1, +1, +1, +1} etc.
    for m in members:
        assert abs(abs(result.coupling_ratios[m]) - 1.0) < 1e-9, (
            f"unexpected magnitude for {m}: {result.coupling_ratios[m]}"
        )

    # Mass balance on A: -1·v_EX_A − 1·v_R1 − 1·v_R_dead = 0. With R_dead
    # blocked, v_EX_A = -v_R1, so EX_A is anti-correlated with R1/R2/DM_C
    # in the null space.
    ex_ratio = result.coupling_ratios["EX_A"]
    r1_ratio = result.coupling_ratios["R1"]
    r2_ratio = result.coupling_ratios["R2"]
    dm_ratio = result.coupling_ratios["DM_C"]
    assert ex_ratio * r1_ratio < 0
    assert ex_ratio * r2_ratio < 0
    assert ex_ratio * dm_ratio < 0
    assert r1_ratio * r2_ratio > 0
    assert r2_ratio * dm_ratio > 0


# ---------------------------------------------------------------------------
# compute_subset_envelope: positive and negative ratios
# ---------------------------------------------------------------------------


def test_compute_subset_envelope_positive_ratio_preserves_orientation():
    rep_env = (1.0, 5.0)
    out = compute_subset_envelope(rep_env, 2.0)
    assert out == (2.0, 10.0)


def test_compute_subset_envelope_negative_ratio_flips_bounds():
    rep_env = (1.0, 5.0)
    out = compute_subset_envelope(rep_env, -2.0)
    # -2 * v ∈ [-10, -2] when v ∈ [1, 5].
    assert out == (-10.0, -2.0)


def test_compute_subset_envelope_none_endpoints_propagate():
    out = compute_subset_envelope((None, 5.0), 2.0)
    assert out == (None, 10.0)
    out = compute_subset_envelope((1.0, None), -2.0)
    # negative ratio flips: new_min = c * rmax = None; new_max = c * rmin = -2.
    assert out == (None, -2.0)


def test_expand_subset_envelopes_round_trip():
    rep_envs = {"R_rep": (1.0, 5.0), "R_singleton": (-3.0, 3.0)}
    propagation = {
        "R_a": ("R_rep", 1.0),
        "R_b": ("R_rep", -2.0),
    }
    expanded = expand_subset_envelopes(rep_envs, propagation)
    assert expanded["R_rep"] == (1.0, 5.0)
    assert expanded["R_singleton"] == (-3.0, 3.0)
    assert expanded["R_a"] == (1.0, 5.0)
    assert expanded["R_b"] == (-10.0, -2.0)


# ---------------------------------------------------------------------------
# Connected components
# ---------------------------------------------------------------------------


def test_connected_components_two_chains():
    model = _two_components()
    comps = compute_connected_components(model)
    assert len(comps) == 2
    sizes = sorted(len(c) for c in comps)
    assert sizes == [3, 3]
    # Reactions in the same component should share at least one metabolite.
    comp1, comp2 = sorted(comps, key=lambda c: c[0])
    assert {"EX1", "R1", "DM1"} in (set(comp1), set(comp2))
    assert {"EX2", "R2", "DM2"} in (set(comp1), set(comp2))


def test_connected_components_excludes_blocked():
    model = _linear_chain_with_deadend()
    comps = compute_connected_components(model, exclude_reactions={"R_dead"})
    # Without R_dead, the chain is still one component (cofactor-free
    # toy model). With R_dead, D would still be a dead-end metabolite
    # appearing only in R_dead, so excluding it doesn't change much.
    assert len(comps) == 1
    assert "R_dead" not in comps[0]


# ---------------------------------------------------------------------------
# Bound propagation
# ---------------------------------------------------------------------------


def test_propagate_bounds_dead_end_metabolite_zeros_reaction():
    """A reaction whose ONLY consumer is itself (dead-end) gets bounds [0, 0]."""
    model = _linear_chain_with_deadend()
    tightened = propagate_bounds_via_mass_balance(model)
    # R_dead produces D, but no reaction consumes D → forced to 0.
    assert "R_dead" in tightened
    lb, ub = tightened["R_dead"]
    assert abs(lb) < 1e-9
    assert abs(ub) < 1e-9


def test_propagate_bounds_idempotent():
    """A second sweep on already-tightened bounds returns no further changes."""
    model = _linear_chain_with_deadend()
    first = propagate_bounds_via_mass_balance(model)
    # Use the tightened bounds as the starting point for a second pass
    # — should converge immediately.
    initial = {rid: first.get(rid, (None, None)) for rid in first}
    initial = {
        rid: bnd for rid, bnd in initial.items() if None not in bnd
    }
    second = propagate_bounds_via_mass_balance(model, initial_bounds=initial)
    # Either empty (already at fixed point) or only echoes the same
    # tightened values.
    for rid, (lb, ub) in second.items():
        if rid in first:
            f_lb, f_ub = first[rid]
            assert abs(lb - f_lb) < 1e-7
            assert abs(ub - f_ub) < 1e-7


# ---------------------------------------------------------------------------
# F2C2-style refutation from flux vectors
# ---------------------------------------------------------------------------


def test_partial_coupling_refutes_directional_when_witness_zeros_one():
    # Three FVA-like vectors: ra varies, rb stays at zero in all of them.
    # Then ra is NOT directionally coupled to rb (ra ≠ 0 ⇏ rb ≠ 0)
    # because we have witnesses where ra ≠ 0 and rb = 0.
    flux_vectors = [
        {"ra": 5.0, "rb": 0.0},
        {"ra": -2.0, "rb": 0.0},
        {"ra": 0.0, "rb": 0.0},
    ]
    out = detect_partial_coupling_from_flux_vectors(
        flux_vectors, ["ra", "rb"]
    )
    # ra ≠ 0 and rb = 0 in vector[0] and vector[1] → "rb does NOT imply ra"
    # phrased as "not_directional_a_to_b" with (b, a) = (rb, ra).
    assert ("rb", "ra") in out


def test_partial_coupling_sign_decoupled_pair():
    flux_vectors = [
        {"ra": 1.0, "rb": -1.0},  # opposite non-zero signs
        {"ra": 2.0, "rb": -2.0},
    ]
    out = detect_partial_coupling_from_flux_vectors(
        flux_vectors, ["ra", "rb"]
    )
    assert out.get(("ra", "rb")) == "sign_decoupled"


def test_partial_coupling_no_refutation_for_truly_coupled():
    # Co-vary perfectly: both zero or both same sign.
    flux_vectors = [
        {"ra": 0.0, "rb": 0.0},
        {"ra": 1.0, "rb": 2.0},
        {"ra": 5.0, "rb": 10.0},
    ]
    out = detect_partial_coupling_from_flux_vectors(
        flux_vectors, ["ra", "rb"]
    )
    # Nothing to refute — the pair survives for further investigation.
    assert ("ra", "rb") not in out
    assert ("rb", "ra") not in out


# ---------------------------------------------------------------------------
# Inferred envelopes (fixed flux + lb=ub=0)
# ---------------------------------------------------------------------------


def test_classify_fixed_flux_singleton():
    model = _linear_chain_with_deadend()
    # Pin DM_C to a fixed value; preprocessing should classify it without an LP.
    model.reactions.get_by_id("DM_C").lower_bound = 7.0
    model.reactions.get_by_id("DM_C").upper_bound = 7.0
    out = _classify_fixed_and_blocked(model, ["DM_C", "R1"])
    assert "DM_C" in out
    assert out["DM_C"] == pytest.approx((7.0, 7.0), abs=1e-12)
    assert "R1" not in out  # R1 still has a non-trivial range


# ---------------------------------------------------------------------------
# Top-level entry point
# ---------------------------------------------------------------------------


def test_preprocess_for_fva_collapses_chain_and_blocks_dead_end():
    model = _linear_chain_with_deadend()
    target = ["EX_A", "R1", "R2", "DM_C", "R_dead"]
    res = preprocess_for_fva(model, target)

    assert isinstance(res, FVAPreprocessingResult)
    # R_dead → blocked (envelope inferred [0, 0] without a solver call)
    assert res.inferred_envelopes.get("R_dead") == (0.0, 0.0)

    # The four-reaction chain collapses to a single representative + 3
    # propagated members.
    assert len(res.reduced_targets) == 1
    assert len(res.subset_propagation) == 3

    # The representative covers EXACTLY one of the chain members.
    rep = res.reduced_targets[0]
    assert rep in {"EX_A", "R1", "R2", "DM_C"}

    # Every other chain member is in the propagation map and points to rep.
    propagated = set(res.subset_propagation.keys())
    assert propagated == {"EX_A", "R1", "R2", "DM_C"} - {rep}
    for m, (rep_id, ratio) in res.subset_propagation.items():
        assert rep_id == rep
        # Ratios on this toy model are ±1.
        assert abs(abs(ratio) - 1.0) < 1e-9


def test_preprocess_for_fva_inferred_does_not_appear_in_targets():
    model = _linear_chain_with_deadend()
    target = ["R1", "R_dead"]
    res = preprocess_for_fva(model, target)
    # R_dead was inferred (blocked) so it is NOT in reduced_targets.
    assert "R_dead" not in res.reduced_targets
    assert res.inferred_envelopes["R_dead"] == (0.0, 0.0)


def test_preprocess_for_fva_summary_string_reads_cleanly():
    model = _linear_chain_with_deadend()
    res = preprocess_for_fva(model, ["EX_A", "R1", "R2", "DM_C", "R_dead"])
    s = res.summary_string()
    assert "FVAPreprocessing" in s
    assert "reduction" in s
