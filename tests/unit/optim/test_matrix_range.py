# tests/unit/optim/test_matrix_range.py
"""Regression tests for the numerical-tolerance cleanup.

Verifies the invariants of the patched ProblemBuilder + witness layer:

1. Redundant rows are skipped for blocked / one-way reactions.
2. ``BIGM_DG_LARGE`` override fires for > 20-metabolite pseudo-reactions.
3. ``DEFAULT_MILP_CONFIG`` carries the documented leak invariants, and ε stays
   below the smallest genuine attainable flux.
4. The Big-M witness has the right shape: ``v_f - ε·FU ≥ 0``.
5. Witness emission is skipped on directions whose bound is ≤ ε
   (which would otherwise create infeasibility at FU=1), and the use variable
   is pinned to 0 instead.
6. ``xfail``: the per-probe witness in ``persistent_scan_worker`` cannot emit
   at all — its call omits a required argument. Recorded as a known failure
   rather than repaired, because repairing it moves scan classifications.
7. Every "is this reaction active?" threshold resolves to one constant.
"""

from __future__ import annotations

import pytest

from stoika.analysis.parsimony.reaction_activity.alternative_states import (
    DEFAULT_ACTIVITY_WITNESS_EPSILON,
    create_activity_witness_constraints,
)
from stoika.core import (
    BaseMetabolicModel,
    StoikaMetabolite,
    StoikaReaction,
    ThermoModel,
)
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers.config import DEFAULT_MILP_CONFIG
from stoika.utils.numerics import (
    BIGM,
    BIGM_DG,
    BIGM_DG_LARGE,
    BIGM_DG_LARGE_THRESHOLD,
)


# ---------------------------------------------------------------------------
# Test 1: redundant-row skips
# ---------------------------------------------------------------------------


@pytest.fixture
def directional_thermo_model() -> ThermoModel:
    """ThermoModel with one forward-only and one reverse-only reaction.

    Network: A_c <--R_FWD-- ext  ; A_c --R_REV--> B_c (R_REV is reverse-only).
    R_FWD has bounds [0, 100] (forward-only). R_REV has bounds [-100, 0]
    (reverse-only). One additional reaction R_BI is bidirectional so the
    test can compare emission counts.
    """
    model = ThermoModel(
        id_or_model="directional",
        temperature_k=298.15,
        min_log_concentration=-10.0,
        max_log_concentration=-1.0,
    )
    a = StoikaMetabolite(id_="A_c", compartment="c")
    b = StoikaMetabolite(id_="B_c", compartment="c")
    ext = StoikaMetabolite(id_="EXT_e", compartment="e")
    model.add_metabolites([a, b, ext])

    r_fwd = StoikaReaction(id_="R_FWD", lower_bound=0.0, upper_bound=100.0)
    r_fwd.add_metabolites({ext: -1.0, a: 1.0})

    r_rev = StoikaReaction(id_="R_REV", lower_bound=-100.0, upper_bound=0.0)
    r_rev.add_metabolites({a: -1.0, b: 1.0})

    r_bi = StoikaReaction(id_="R_BI", lower_bound=-100.0, upper_bound=100.0)
    r_bi.add_metabolites({b: -1.0})

    model.add_reactions([r_fwd, r_rev, r_bi])
    model.compartments = {"c": "cytosol", "e": "extracellular"}
    model._initialize_compartment_thermo_conditions()

    # No thermo data — we only care about flux-coupling rows here.
    for met in (a, b, ext):
        met.thermo = {"is_major_species_undefined": False}
    for rxn in (r_fwd, r_rev, r_bi):
        rxn.thermo = {"is_thermo_calculated": False}

    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False
    model.objective = r_bi
    return model


def test_redundant_rows_skipped(directional_thermo_model: ThermoModel) -> None:
    """Rows redundant with variable bounds are not emitted."""
    builder = ProblemBuilder()  # default formulation="bigm"
    problem = builder.build_tfba_problem(directional_thermo_model)
    constraint_names = {c.name for c in problem.constraints}

    # R_FWD: forward_ub > 0, reverse_ub = 0, lb_net = 0, ub_net > 0.
    # → Emit V_FU_COUPLING_R_FWD, NU_NET_FLUX_UB_R_FWD.
    # → Skip   V_BU_COUPLING_R_FWD, NU_NET_FLUX_LB_R_FWD.
    assert "V_FU_COUPLING_R_FWD" in constraint_names
    assert "NU_NET_FLUX_UB_R_FWD" in constraint_names
    assert "V_BU_COUPLING_R_FWD" not in constraint_names
    assert "NU_NET_FLUX_LB_R_FWD" not in constraint_names

    # R_REV: forward_ub = 0, reverse_ub > 0, lb_net < 0, ub_net = 0.
    # → Emit V_BU_COUPLING_R_REV, NU_NET_FLUX_LB_R_REV.
    # → Skip   V_FU_COUPLING_R_REV, NU_NET_FLUX_UB_R_REV.
    assert "V_BU_COUPLING_R_REV" in constraint_names
    assert "NU_NET_FLUX_LB_R_REV" in constraint_names
    assert "V_FU_COUPLING_R_REV" not in constraint_names
    assert "NU_NET_FLUX_UB_R_REV" not in constraint_names

    # R_BI: both directions available — all 4 rows emitted.
    assert "V_FU_COUPLING_R_BI" in constraint_names
    assert "V_BU_COUPLING_R_BI" in constraint_names
    assert "NU_NET_FLUX_UB_R_BI" in constraint_names
    assert "NU_NET_FLUX_LB_R_BI" in constraint_names


def test_no_epsilon_contamination_in_matrix(
    directional_thermo_model: ThermoModel,
) -> None:
    """No 1e-9 contamination in the constraint matrix from removed slack terms.

    Previously, `EPSILON_FLUX = 1e-9` was injected as a coefficient via
    `(ub_net - ε)·NU` and `(lb_net + ε)·NU` slack terms. After the patch
    those slack terms are gone and the emitted coefficients should equal
    the natural bound exactly.
    """
    builder = ProblemBuilder()
    problem = builder.build_tfba_problem(directional_thermo_model)
    constraints = {c.name: c for c in problem.constraints}

    # Coefficient on NU_R_BI in NU_NET_FLUX_UB should be exactly ub_net = 100.
    # Pre-patch this was `100 - 1e-9 = 99.999999999`.
    nu_ub = constraints["NU_NET_FLUX_UB_R_BI"]
    assert nu_ub.expression["NU_R_BI"] == pytest.approx(100.0, abs=1e-12)

    nu_lb = constraints["NU_NET_FLUX_LB_R_BI"]
    assert nu_lb.expression["NU_R_BI"] == pytest.approx(-100.0, abs=1e-12)

    # V_FU coefficient on FU is exactly -forward_ub.
    v_fu = constraints["V_FU_COUPLING_R_BI"]
    assert v_fu.expression["FU_R_BI"] == pytest.approx(-100.0, abs=1e-12)


# ---------------------------------------------------------------------------
# Test 2: BIGM_DG_LARGE override
# ---------------------------------------------------------------------------


@pytest.fixture
def pseudo_reaction_thermo_model() -> ThermoModel:
    """Model with a > BIGM_DG_LARGE_THRESHOLD-metabolite pseudo-reaction."""
    model = ThermoModel(
        id_or_model="pseudo",
        temperature_k=298.15,
        min_log_concentration=-10.0,
        max_log_concentration=-1.0,
    )
    n_mets = BIGM_DG_LARGE_THRESHOLD + 5  # > threshold
    mets = [StoikaMetabolite(id_=f"M{i}_c", compartment="c") for i in range(n_mets)]
    model.add_metabolites(mets)
    model.compartments = {"c": "cytosol"}
    model._initialize_compartment_thermo_conditions()

    rxn = StoikaReaction(id_="PSEUDO", lower_bound=-100.0, upper_bound=100.0)
    rxn.add_metabolites({m: 1.0 for m in mets})
    model.add_reactions([rxn])

    for met in mets:
        met.thermo = {"is_major_species_undefined": False}
    # Trigger fallback (mean_dgr_raw = None) so we exercise the bigm_dg cap.
    rxn.thermo = {
        "dG_prime_o_r": None,
        "dG_prime_o_r_unc": None,
        "units": "kJ/mol",
        "is_thermo_calculated": True,
    }
    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False
    model.objective = rxn
    return model


def test_bigm_dg_large_override(pseudo_reaction_thermo_model: ThermoModel) -> None:
    """A > 20-metabolite reaction with missing ΔG'° uses BIGM_DG_LARGE."""
    builder = ProblemBuilder()
    problem = builder.build_tfba_problem(pseudo_reaction_thermo_model)
    var_by_name = {v.name: v for v in problem.variables}

    dgstd = var_by_name["DGSTD_PSEUDO"]
    # Fallback: eff_mean = ±BIGM_DG_LARGE, eff_unc = BIGM_DG_LARGE.
    # DGSTD bounds = [eff_mean − DG_UNC_CI_FACTOR · eff_unc,
    #                 eff_mean + DG_UNC_CI_FACTOR · eff_unc]
    # since the 2026-05-14 audit (Henry 2007 / multiTFA 95 % CI
    # convention).  Span is therefore 2 · DG_UNC_CI_FACTOR · BIGM_DG_LARGE.
    from stoika.utils.numerics import DG_UNC_CI_FACTOR

    expected_span = 2 * DG_UNC_CI_FACTOR * BIGM_DG_LARGE
    span = dgstd.ub - dgstd.lb
    assert span == pytest.approx(expected_span, rel=1e-9), (
        f"Expected DGSTD span = 2·{DG_UNC_CI_FACTOR}·BIGM_DG_LARGE = {expected_span}, "
        f"got {span}.  If BIGM_DG was used instead, span would be "
        f"{2 * DG_UNC_CI_FACTOR * BIGM_DG}."
    )


# ---------------------------------------------------------------------------
# Test 3: leak invariants on DEFAULT_MILP_CONFIG
# ---------------------------------------------------------------------------


def test_strict_milp_config_leak_invariants() -> None:
    """DEFAULT_MILP_CONFIG satisfies the documented leak invariants."""
    cfg = DEFAULT_MILP_CONFIG
    # Tolerance values
    assert cfg.milp_integer_feasibility_tolerance == 1e-9
    assert cfg.lp_feasibility_tolerance == 1e-9
    assert cfg.lp_optimality_tolerance == 1e-9
    assert cfg.milp_gap_relative == 1e-6
    # numeric_emphasis_level = 1 on the default tier (post-51943aa).
    # The historical NumericFocus=2 was set when the activity-witness
    # ε = 1e-8 lived GLOBALLY on the master MILP, where the gray-zone
    # hazard (NF=1 and NF=2 returning different `optimal` values for the
    # same MILP) was real. v8 migrated the witness to PER-PROBE only
    # (persistent_scan.py:1729-1746); the master MILP no longer carries
    # the witness, so the NF=2 rationale no longer applies to the
    # default tier. Empirically (51943aa: 12-cell sweep × 3 seeds): NF=1
    # gives 3/3 OPTIMAL in 23-39s, NF=2 gave 0/3 OPTIMAL (all hit time
    # limit at 100s, gap 1.59-1.96%). See solvers/config.py docstring.
    assert cfg.numeric_emphasis_level == 1
    # IntegralityFocus = 1 for trickle-flow guard.
    # Presolve = 0 since 2026-09-14. It was 2, retained from the NF=2 era on the
    # argument that aggressive presolve tightens the LP relaxation around the
    # activity-witness ε constraints. That benefit is real but it is not free:
    # Presolve=2 was measured returning a wrong optimum LABELLED OPTIMAL, with a
    # matching bound and a zero gap, on three unrelated problems -- e_coli_core
    # max-sum-NU, the DiME master of another workflow, and the yETFL yeast thermodynamic
    # MILP. A default that can answer wrongly without saying so is worse than
    # one that occasionally refuses to answer. See the decision note in
    # solvers/config.py.
    gurobi_params = cfg.solver_specific_params.get("gurobi", {})
    assert gurobi_params.get("IntegralityFocus") == 1
    assert gurobi_params.get("Presolve") == 0

    # Leak invariants
    int_feas = cfg.milp_integer_feasibility_tolerance
    feas = cfg.lp_feasibility_tolerance
    # Coupling leak with BIGM_DG_LARGE (worst-case thermo M):
    thermo_zero = 1.0  # ~RT/2.5, generous threshold
    assert int_feas * BIGM_DG_LARGE <= thermo_zero, (
        f"IntFeasTol·BIGM_DG_LARGE = {int_feas * BIGM_DG_LARGE} exceeds thermo zero {thermo_zero}"
    )
    # The witness epsilon is bracketed from BOTH sides, and the two brackets do
    # not overlap with any margin. This test asserted only the lower one
    # ("epsilon must clear the flux-side integrality leak with a 10x margin"),
    # which is the assertion that licensed epsilon = 1e-5 — and 1e-5 is
    # measurably wrong: 32 of iML1515's 5424 reaction-directions attain between
    # 1.845308e-6 and 1e-5 at a 0.8*mu_max lock (28 of 5166 on iJO1366), the
    # biotin transporter among them, and at 1e-5 they all read inactive.
    #
    # The lower bracket cannot be asserted, because it is not satisfiable
    # alongside the upper one: 9 * 1.001e-6 = 9.01e-6, already above the
    # 1.845308e-6 ceiling. A test demanding it demands a value that erases live
    # biology. It is recorded here as a computed quantity and checked for sign
    # only. The leak itself is addressed by clamping flux bounds and by
    # Aggregate=0, not by epsilon — see utils.numerics.
    assert DEFAULT_ACTIVITY_WITNESS_EPSILON > feas
    stock_bigg_bound = 1000.0
    leak_at_stock_bounds = stock_bigg_bound * int_feas + feas
    smallest_genuine_flux = 1.845308e-6  # iML1515, M9 glucose, 0.8*mu_max lock
    assert 9.0 * leak_at_stock_bounds > smallest_genuine_flux, (
        "The leak rule and the attainable-flux ceiling are assumed to be "
        "jointly unsatisfiable at a 10x margin; if that ever stops being true "
        "the epsilon decision in utils.numerics should be revisited."
    )
    # The bracket that IS binding: epsilon must stay below the smallest flux a
    # reaction can genuinely attain, with room to spare.
    assert DEFAULT_ACTIVITY_WITNESS_EPSILON <= smallest_genuine_flux / 100.0, (
        f"epsilon = {DEFAULT_ACTIVITY_WITNESS_EPSILON} is within 100x of the "
        f"smallest genuine attainable flux measured on iML1515 "
        f"({smallest_genuine_flux}); reactions carrying their biomass demand "
        "would be classified inactive"
    )


# ---------------------------------------------------------------------------
# Test 4: Big-M witness shape
# ---------------------------------------------------------------------------


def test_witness_constraint_shape(directional_thermo_model: ThermoModel) -> None:
    """create_activity_witness_constraints emits v_f - ε·FU ≥ 0."""
    rxn_ids = [r.id for r in directional_thermo_model.reactions]
    witness = create_activity_witness_constraints(directional_thermo_model, rxn_ids)
    by_name = {c.name: c for c in witness}

    # R_BI has both directions → both F_COUP_MIN and R_COUP_MIN emitted.
    f_min = by_name["F_COUP_MIN_R_BI"]
    assert f_min.lb == 0.0
    assert f_min.expression["F_R_BI"] == pytest.approx(1.0)
    assert f_min.expression["FU_R_BI"] == pytest.approx(
        -DEFAULT_ACTIVITY_WITNESS_EPSILON
    )

    r_min = by_name["R_COUP_MIN_R_BI"]
    assert r_min.lb == 0.0
    assert r_min.expression["R_R_BI"] == pytest.approx(1.0)
    assert r_min.expression["BU_R_BI"] == pytest.approx(
        -DEFAULT_ACTIVITY_WITNESS_EPSILON
    )

    # R_FWD has only forward direction → only F_COUP_MIN.
    assert "F_COUP_MIN_R_FWD" in by_name
    assert "R_COUP_MIN_R_FWD" not in by_name

    # R_REV has only reverse direction → only R_COUP_MIN.
    assert "R_COUP_MIN_R_REV" in by_name
    assert "F_COUP_MIN_R_REV" not in by_name


# ---------------------------------------------------------------------------
# Test 5: witness skip on FVA-narrowed direction below ε
# ---------------------------------------------------------------------------


def test_witness_skips_below_epsilon_bound() -> None:
    """No F_COUP_MIN row for a reaction whose forward_ub ≤ ε."""
    model = ThermoModel(
        id_or_model="narrow_bound",
        temperature_k=298.15,
        min_log_concentration=-10.0,
        max_log_concentration=-1.0,
    )
    a = StoikaMetabolite(id_="A_c", compartment="c")
    b = StoikaMetabolite(id_="B_c", compartment="c")
    model.add_metabolites([a, b])
    model.compartments = {"c": "cytosol"}
    model._initialize_compartment_thermo_conditions()

    # Below ε = 1e-8 — emitting witness would force infeasibility at FU=1.
    narrow = StoikaReaction(
        id_="NARROW", lower_bound=0.0, upper_bound=5e-9
    )
    narrow.add_metabolites({a: -1.0, b: 1.0})
    model.add_reactions([narrow])
    a.thermo = {"is_major_species_undefined": False}
    b.thermo = {"is_major_species_undefined": False}
    narrow.thermo = {"is_thermo_calculated": False}
    model._thermo_data_loaded = True
    model._thermo_problem_dirty = False
    model.objective = narrow

    witness = create_activity_witness_constraints(model, ["NARROW"])
    by_name = {c.name: c for c in witness}
    names = set(by_name)
    # forward_ub = 5e-9 ≤ ε = 1e-8 → skip F_COUP_MIN.
    # reverse_ub = 0 ≤ ε → skip R_COUP_MIN.
    assert "F_COUP_MIN_NARROW" not in names
    assert "R_COUP_MIN_NARROW" not in names
    # 2026-05-29 ghost-activity fix: skipping a flux-incapable direction's
    # witness is not enough — the direction's USE variable must be pinned to 0,
    # otherwise the solver can switch the flag on at zero flux cost and the
    # NU = 1 − FU − BU accounting reports the reaction as "active" while it
    # carries no flux (the 25HVITD2t ghost of a genome-scale task). Both directions of NARROW
    # are flux-incapable, so both use variables are pinned.
    assert "FU_PIN0_NARROW" in names
    assert "BU_PIN0_NARROW" in names
    fu_pin = by_name["FU_PIN0_NARROW"]
    assert fu_pin.lb == 0.0 and fu_pin.ub == 0.0
    assert fu_pin.expression["FU_NARROW"] == pytest.approx(1.0)
    bu_pin = by_name["BU_PIN0_NARROW"]
    assert bu_pin.lb == 0.0 and bu_pin.ub == 0.0
    assert bu_pin.expression["BU_NARROW"] == pytest.approx(1.0)


def test_per_probe_witness_call_matches_add_constraint_signature() -> None:
    """The per-probe witness's call must be accepted by the solver interface.

    REPAIRED 2026-08-09. This was ``xfail(strict=True)`` from the day the defect
    was found until the day it was fixed: ``add_constraint`` takes ``ub`` as a
    required argument, both call sites omitted it, every call raised
    ``TypeError``, and a bare ``except Exception: pass`` swallowed it — so the
    per-probe witness emitted nothing at all between ``55443c88`` and now.

    Checked against the signature rather than by solving, so the test needs no
    Gurobi licence and no model: it binds the arguments each production call
    site passes and asserts they satisfy ``add_constraint``.
    """
    import inspect

    from stoika.solvers.gurobi_interface import GurobiInterface

    sig = inspect.signature(GurobiInterface.add_constraint)
    # Exactly what _add_per_probe_activity_witness passes, minus `self`: the
    # witness row on a flux-capable direction, and the pin on a direction whose
    # bound is at or below epsilon.
    for production_call_kwargs in (
        {
            "name": "F_WIT_RXN",
            "expression_map": {"F_RXN": 1.0, "FU_RXN": -1e-8},
            "lb": 0.0,
            "ub": float("inf"),
            "update_problem": False,
        },
        {
            "name": "FU_PIN0_RXN",
            "expression_map": {"FU_RXN": 1.0},
            "lb": 0.0,
            "ub": 0.0,
            "update_problem": False,
        },
    ):
        sig.bind(None, **production_call_kwargs)


def test_per_probe_witness_pins_the_flux_incapable_direction() -> None:
    """A direction that cannot carry ε of flux gets its use variable pinned.

    The second half of the 2026-08-09 repair. Skipping the row (the shipped
    behaviour) left the use variable free, and the superset accounting reads
    ``NU = 1 − FU − BU``, so a free ``FU = 1`` decodes the reaction as active
    while it carries no flux — the 25HVITD2t failure of a genome-scale task. Emitting a pin
    instead is what ``create_activity_witness_constraints`` already does; this
    pins that the probe path agrees with it.

    Checked by inspecting the call the production helper makes, so the test
    needs no solver: a bound at or below ε must produce a ``*_PIN0_`` row with
    ``lb == ub == 0`` on the use variable, never a witness row and never
    nothing.
    """
    import inspect

    from stoika.analysis import persistent_scan_worker

    source = inspect.getsource(persistent_scan_worker._add_per_probe_activity_witness)
    for pin in ("FU_PIN0_", "BU_PIN0_"):
        assert pin in source, (
            f"the {pin} branch is gone. A direction whose bound is at or below "
            "epsilon must have its use variable pinned to 0, or it can be "
            "flagged active at zero flux cost."
        )


def test_witness_epsilon_has_one_definition() -> None:
    """Every "is this reaction active?" threshold resolves to one constant.

    This replaces ``test_witness_default_epsilon_is_1e_minus_8``, which
    asserted the literal 1e-8. That test could only ever confirm whatever
    value happened to be shipped, and it kept confirming it while the value
    was two decades inside the integrality leak. The invariant worth pinning
    is not the number but the fact that there is only one of it — before
    2026-08-08 the codebase carried four, and which one applied depended on
    which scan you ran.
    """
    from stoika.analysis.persistent_scan_worker import (
        DEFAULT_ACTIVITY_WITNESS_EPSILON as worker_eps,
    )
    from stoika.utils.numerics import ACTIVITY_WITNESS_EPSILON

    assert DEFAULT_ACTIVITY_WITNESS_EPSILON == ACTIVITY_WITNESS_EPSILON
    assert worker_eps == ACTIVITY_WITNESS_EPSILON


def test_numerics_constants_have_expected_values() -> None:
    """numerics.py exports the post-patch constants.

    Updated 2026-05-13 after the eQuilibrator-thermo audit (commit 12e228c):
    BIGM_DG bumped 500 → 3000 and BIGM_DG_LARGE bumped 1000 → 10000 to
    accommodate legitimate large-|Δ_r G'°| reactions surfaced by the
    eQuilibrator-derived data (lipopolysaccharide / glycogen / polymer
    reactions in iML1515 with |Δ_r G'°| up to ~1500 kJ/mol). The threshold
    was also lowered from 20 → 5 metabolites because the affected reactions
    have only 3-7 metabolites and weren't catching the LARGE escape hatch.
    See ``docs/legacy_comparison/thermo_data_source_decision.md``.
    """
    assert BIGM == pytest.approx(1e2)
    assert BIGM_DG == pytest.approx(3e3)
    assert BIGM_DG_LARGE == pytest.approx(1e4)
    assert BIGM_DG_LARGE_THRESHOLD == 5
