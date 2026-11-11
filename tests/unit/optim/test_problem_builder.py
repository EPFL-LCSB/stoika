# tests/unit/optim/test_problem_builder.py
import pytest

from stoika.core import (
    BaseMetabolicModel,
    StoikaMetabolite,
    StoikaReaction,
    ThermoModel,
)
from stoika.optim.constraints import IndicatorConstraint
from stoika.optim.problem_builder import ProblemBuilder
from stoika.thermo.units import R_GAS_KJ_PER_MOL_K
from stoika.utils.numerics import BIGM_DG, DG_UNC_CI_FACTOR

# Constants for test values to avoid magic numbers
R_IN_UB_FBA = 10  # Renamed to avoid clash
R1_BOUND_FBA = 100  # Renamed
# build_fba_problem emits a split-flux formulation (F_, R_, net + a
# NET_FLUX_DEF row per reaction) so FBA shares TFBA's variable namespace —
# required by the FVA / relaxation / warm-start machinery that operates
# identically on both problem kinds. The optimum is unchanged (F_/R_ appear
# only in NET_FLUX_DEF; stoichiometry stays net-flux-based). The 3-reaction,
# 3-metabolite fixture therefore has:
#   - 3 reactions × (F_, R_, net)            = 9 variables
#   - 3 NET_FLUX_DEF + 3 stoichiometry rows  = 6 constraints
NUM_VARIABLES_FBA = 9
NUM_CONSTRAINTS_FBA = 6

# Constants for TFBA tests
DEFAULT_MIN_LC = -10.0  # Example: ln(M)
DEFAULT_MAX_LC = -1.0  # Example: ln(M)
TEST_TEMP_K = 298.15
REACTION_BOUND_VALUE = 100.0

# New expected cardinalities after indicator-constraint refactor
# Variables (per 1 internal thermo-calculated reaction "R_AB" and 2 metabolites):
#   - Split flux (F_, R_) + net flux                         = 3
#   - Binary use variables (FU_, BU_, NU_)                   = 3
#   - LC_MetA_c, LC_MetB_c                                   = 2
#   - DG_R_AB, DGSTD_R_AB                                    = 2
#   --------------------------------------------------------------
#                                                      total = 10
NUM_VARIABLES_TFBA = 10
# Linear constraints:
#   - NET_FLUX_DEF_R_AB                                      = 1
#   - stoich_MetA_c, stoich_MetB_c                           = 2
#   - USE_SUM_R_AB                                           = 1
#   - GIBBS_R_AB                                             = 1
#   --------------------------------------------------------------
#                                                      total = 5
NUM_CONSTRAINTS_TFBA = 5
# Indicator constraints:
#   - V_FU_COUPLING_R_AB, V_BU_COUPLING_R_AB, NU_NET_FLUX_R_AB  (flux)  = 3
#   - TD_FEAS_F_R_AB, TD_FEAS_B_R_AB                            (thermo) = 2
#   --------------------------------------------------------------
#                                                      total = 5
NUM_INDICATORS_TFBA = 5


@pytest.fixture
def basic_model_for_fba() -> BaseMetabolicModel:
    """
    Create a basic metabolic model for FBA testing.

    Returns:
        BaseMetabolicModel: A simple metabolic model for FBA tests

    """
    model = BaseMetabolicModel(id_or_model="test_fba_model")
    m_a = StoikaMetabolite(id_="A_c", compartment="c")
    m_b = StoikaMetabolite(id_="B_c", compartment="c")
    m_ext = StoikaMetabolite(id_="EXT_e", compartment="e")
    model.add_metabolites([m_a, m_b, m_ext])

    r_in = StoikaReaction(id_="R_IN", lower_bound=0, upper_bound=R_IN_UB_FBA)
    r_in.add_metabolites({m_ext: -1.0, m_a: 1.0})

    r1 = StoikaReaction(
        id_="R1", lower_bound=-R1_BOUND_FBA, upper_bound=R1_BOUND_FBA
    )
    r1.add_metabolites({m_a: -1.0, m_b: 1.0})

    r_out = StoikaReaction(id_="R_OUT", lower_bound=0, upper_bound=1000)
    r_out.add_metabolites({m_b: -1.0})

    model.add_reactions([r_in, r1, r_out])
    model.objective = r_out
    return model


# --- Tests for build_fba_problem (existing tests) ---
def test_problem_builder_init() -> None:
    """Test initialization of ProblemBuilder."""
    builder = ProblemBuilder()
    assert isinstance(builder, ProblemBuilder)


def test_build_fba_problem_structure(basic_model_for_fba: BaseMetabolicModel) -> None:
    """Test structure of the FBA problem built by ProblemBuilder."""
    builder = ProblemBuilder()
    problem = builder.build_fba_problem(basic_model_for_fba)

    assert problem.name == "fba_test_fba_model"
    assert len(problem.variables) == NUM_VARIABLES_FBA
    assert len(problem.constraints) == NUM_CONSTRAINTS_FBA

    var_names = {v.name for v in problem.variables}
    assert "R_IN" in var_names
    assert "R1" in var_names
    assert "R_OUT" in var_names

    r_in_var = next(v for v in problem.variables if v.name == "R_IN")
    assert r_in_var.lb == 0
    assert r_in_var.ub == R_IN_UB_FBA

    const_a = next(c for c in problem.constraints if c.name == "stoich_A_c")
    assert const_a.expression == {"R_IN": 1.0, "R1": -1.0}

    # Split-flux formulation: each reaction also carries F_/R_ vars coupled to
    # its net-flux var via a NET_FLUX_DEF row (net == F − R).
    assert {"F_R_IN", "R_R_IN", "F_R1", "R_R1", "F_R_OUT", "R_R_OUT"} <= var_names
    net_def = next(c for c in problem.constraints if c.name == "NET_FLUX_DEF_R_IN")
    assert net_def.expression == {"R_IN": 1.0, "F_R_IN": -1.0, "R_R_IN": 1.0}
    assert net_def.lb == 0.0
    assert net_def.ub == 0.0

    assert problem.objective.expression == {"R_OUT": 1.0}


def test_build_fba_problem_empty_model() -> None:
    """Test building an FBA problem from an empty model."""
    builder = ProblemBuilder()
    empty_model = BaseMetabolicModel(id_or_model="empty")
    problem = builder.build_fba_problem(empty_model)
    assert not problem.variables
    assert not problem.constraints
    assert problem.objective.expression == {}


def test_build_fba_problem_invalid_input() -> None:
    """Test handling of invalid input to build_fba_problem."""
    builder = ProblemBuilder()
    with pytest.raises(
        TypeError, match="Input model must be a BaseMetabolicModel instance."
    ):
        builder.build_fba_problem("not_a_model")  # type: ignore[arg-type]


def test_fba_problem_with_only_exchange() -> None:
    """Test building an FBA problem with only exchange reactions."""
    model = BaseMetabolicModel(id_or_model="exchange_only")
    m_a = StoikaMetabolite(id_="A_e", compartment="e")
    model.add_metabolites([m_a])
    ex_a = StoikaReaction(
        id_="EX_A_e", lower_bound=-R_IN_UB_FBA, upper_bound=R_IN_UB_FBA
    )
    ex_a.add_metabolites({m_a: -1.0})
    model.add_reactions([ex_a])
    model.objective = ex_a
    builder = ProblemBuilder()
    problem = builder.build_fba_problem(model)
    # Split-flux: the single exchange yields F_/R_/net vars + a NET_FLUX_DEF row
    # alongside the stoichiometry row.
    var_names = {v.name for v in problem.variables}
    assert var_names == {"F_EX_A_e", "R_EX_A_e", "EX_A_e"}
    constr_names = {c.name for c in problem.constraints}
    assert constr_names == {"NET_FLUX_DEF_EX_A_e", "stoich_A_e"}


# --- Fixtures for TFBA tests ---
@pytest.fixture
def simple_thermo_model() -> ThermoModel:
    """
    Create a very simple ThermoModel: MetA_c <-> MetB_c

    Returns:
        ThermoModel: A simple thermodynamic model

    """
    model = ThermoModel(
        id_or_model="simple_thermo",
        temperature_k=TEST_TEMP_K,
        min_log_concentration=DEFAULT_MIN_LC,
        max_log_concentration=DEFAULT_MAX_LC,
    )
    met_a = StoikaMetabolite(id_="MetA_c", compartment="c")
    met_b = StoikaMetabolite(id_="MetB_c", compartment="c")
    model.add_metabolites([met_a, met_b])

    rxn_ab = StoikaReaction(
        id_="R_AB", lower_bound=-REACTION_BOUND_VALUE, upper_bound=REACTION_BOUND_VALUE
    )
    rxn_ab.add_metabolites({met_a: -1, met_b: 1})
    model.add_reactions([rxn_ab])

    # Manually set prepared thermo data for testing ProblemBuilder
    # Assume prepare_thermo_data() would have populated these
    # These values are arbitrary for testing structure, not thermodynamic correctness
    model.compartments = {"c": "cytosol"}  # Ensure compartment exists
    model._initialize_compartment_thermo_conditions()  # Apply defaults if any

    met_a.thermo = {
        "dG_prime_o_f": -20.0,  # kJ/mol
        "units": "kJ/mol",
        "is_major_species_undefined": False,
    }
    met_b.thermo = {
        "dG_prime_o_f": -10.0,  # kJ/mol
        "units": "kJ/mol",
        "is_major_species_undefined": False,
    }
    rxn_ab.thermo = {
        "dG_prime_o_r": met_b.thermo["dG_prime_o_f"]
        - met_a.thermo["dG_prime_o_f"],  # +10 kJ/mol
        "units": "kJ/mol",  # CRITICAL: ensure this matches expected units for RT calc
        "is_thermo_calculated": True,
    }
    model._thermo_data_loaded = True  # Simulate data loaded and prepared
    model._thermo_problem_dirty = False

    model.objective = rxn_ab  # Set some objective
    return model


# --- Tests for build_tfba_problem ---


def test_build_tfba_problem_invalid_input() -> None:
    """Test handling of invalid input to build_tfba_problem."""
    builder = ProblemBuilder()
    base_model = BaseMetabolicModel("not_thermo")
    with pytest.raises(TypeError, match="Input model must be a ThermoModel instance."):
        builder.build_tfba_problem(base_model)  # type: ignore[arg-type]


def test_build_tfba_problem_variables(simple_thermo_model: ThermoModel) -> None:
    """Test variables created in the TFBA problem."""
    builder = ProblemBuilder()
    problem = builder.build_tfba_problem(simple_thermo_model)

    var_names = {v.name for v in problem.variables}
    rxn_ab = simple_thermo_model.reactions.get_by_id("R_AB")

    # Split-flux / net-flux variables
    assert rxn_ab.forward_variable_name in var_names  # F_R_AB
    assert rxn_ab.reverse_variable_name in var_names  # R_R_AB
    assert "R_AB" in var_names  # Net flux

    # Log-concentration & thermodynamic variables
    assert "LC_MetA_c" in var_names
    assert "LC_MetB_c" in var_names
    assert "DG_R_AB" in var_names
    assert "DGSTD_R_AB" in var_names  # NEW: standard ΔG variable

    # Binary use variables (FU, BU, NU)
    assert rxn_ab.forward_use_variable_name in var_names  # FU_R_AB
    assert rxn_ab.backward_use_variable_name in var_names  # BU_R_AB
    assert rxn_ab.not_use_variable_name in var_names  # NU_R_AB (new)

    # Check LC variable bounds
    lc_a = next(v for v in problem.variables if v.name == "LC_MetA_c")
    assert lc_a.lb == DEFAULT_MIN_LC
    assert lc_a.ub == DEFAULT_MAX_LC
    assert lc_a.type == "continuous"

    # Check DG variable is continuous with finite bounds (no more hand-chosen Big-M on
    # the constraint, but DG still gets biologically meaningful finite bounds derived
    # from dGSTD ± uncertainty + Σ s·RT·[LCmin, LCmax]).
    dg_r_ab = next(v for v in problem.variables if v.name == "DG_R_AB")
    assert dg_r_ab.type == "continuous"
    assert dg_r_ab.lb < dg_r_ab.ub

    # Check DGSTD variable: dG_prime_o_r = +10, no unc provided → unc = BIGM_DG.
    # Since the 2026-05-14 audit, DGSTD bounds widen the raw uncertainty by
    # DG_UNC_CI_FACTOR (1.96) to give a 95 % CI envelope (Henry 2007 /
    # multiTFA convention).  So DGSTD ∈ [10 − 1.96·BIGM_DG, 10 + 1.96·BIGM_DG].
    dgstd_r_ab = next(v for v in problem.variables if v.name == "DGSTD_R_AB")
    assert dgstd_r_ab.type == "continuous"
    assert dgstd_r_ab.lb == pytest.approx(
        rxn_ab.thermo["dG_prime_o_r"] - DG_UNC_CI_FACTOR * BIGM_DG
    )
    assert dgstd_r_ab.ub == pytest.approx(
        rxn_ab.thermo["dG_prime_o_r"] + DG_UNC_CI_FACTOR * BIGM_DG
    )

    # Check use-variable types
    fu_r_ab = next(
        v for v in problem.variables if v.name == rxn_ab.forward_use_variable_name
    )
    assert fu_r_ab.type == "binary"
    bu_r_ab = next(
        v for v in problem.variables if v.name == rxn_ab.backward_use_variable_name
    )
    assert bu_r_ab.type == "binary"
    nu_r_ab = next(
        v for v in problem.variables if v.name == rxn_ab.not_use_variable_name
    )
    assert nu_r_ab.type == "binary"

    # Expected number of variables
    assert len(problem.variables) == NUM_VARIABLES_TFBA


def test_build_tfba_problem_constraints(simple_thermo_model: ThermoModel) -> None:
    """Test linear constraints in the TFBA problem under the indicator formulation.

    With ``formulation="indicator"``, flux-use coupling and thermo-feasibility
    are emitted as native indicator constraints (checked in a separate test), so
    the LINEAR constraints cover only: stoichiometry, NET_FLUX_DEF, USE_SUM, and
    GIBBS. (The default ``"bigm"`` formulation instead emits those couplings as
    linear Big-M rows — see ``test_build_tfba_problem_bigm_is_default``.)
    """
    builder = ProblemBuilder(formulation="indicator")
    problem = builder.build_tfba_problem(simple_thermo_model)
    constraints_dict = {c.name: c for c in problem.constraints}
    rxn_ab = simple_thermo_model.reactions.get_by_id("R_AB")

    # Stoichiometric constraints
    assert "stoich_MetA_c" in constraints_dict
    assert "stoich_MetB_c" in constraints_dict
    assert constraints_dict["stoich_MetA_c"].expression == {"R_AB": -1.0}
    assert constraints_dict["stoich_MetB_c"].expression == {"R_AB": 1.0}

    # Net flux definition: R_AB - F_R_AB + R_R_AB == 0
    net_flux_name = f"NET_FLUX_DEF_{rxn_ab.id}"
    assert net_flux_name in constraints_dict
    net_flux_constr = constraints_dict[net_flux_name]
    assert net_flux_constr.expression == {
        rxn_ab.id: 1.0,
        rxn_ab.forward_variable_name: -1.0,
        rxn_ab.reverse_variable_name: 1.0,
    }
    assert net_flux_constr.lb == 0.0
    assert net_flux_constr.ub == 0.0

    # Mutual exclusivity: FU + BU + NU == 1
    use_sum_constr_name = f"USE_SUM_{rxn_ab.id}"
    assert use_sum_constr_name in constraints_dict
    use_sum_constr = constraints_dict[use_sum_constr_name]
    assert use_sum_constr.expression == {
        rxn_ab.forward_use_variable_name: 1.0,
        rxn_ab.backward_use_variable_name: 1.0,
        rxn_ab.not_use_variable_name: 1.0,
    }
    assert use_sum_constr.lb == 1.0
    assert use_sum_constr.ub == 1.0

    # Flux-Use coupling and NU-net-flux are now indicators, NOT linear constraints.
    assert f"V_FU_COUPLING_{rxn_ab.id}" not in constraints_dict
    assert f"V_BU_COUPLING_{rxn_ab.id}" not in constraints_dict
    assert f"NU_NET_FLUX_{rxn_ab.id}" not in constraints_dict

    # Gibbs energy coupling: DG - DGSTD - Σ(s · RT · LC) == 0
    gibbs_constr_name = f"GIBBS_{rxn_ab.id}"
    assert gibbs_constr_name in constraints_dict
    gibbs_constr = constraints_dict[gibbs_constr_name]
    rt_value = R_GAS_KJ_PER_MOL_K * simple_thermo_model.temperature_k
    assert gibbs_constr.expression.get(f"DG_{rxn_ab.id}") == pytest.approx(1.0)
    assert gibbs_constr.expression.get(f"DGSTD_{rxn_ab.id}") == pytest.approx(-1.0)
    # MetA has stoich -1 (reactant) → -(-1)*rt = +rt
    assert gibbs_constr.expression.get("LC_MetA_c") == pytest.approx(1.0 * rt_value)
    # MetB has stoich +1 (product) → -(+1)*rt = -rt
    assert gibbs_constr.expression.get("LC_MetB_c") == pytest.approx(-1.0 * rt_value)
    assert gibbs_constr.lb == pytest.approx(0.0)
    assert gibbs_constr.ub == pytest.approx(0.0)

    # Thermodynamic feasibility is now an indicator constraint.
    assert f"TD_FEAS_F_{rxn_ab.id}" not in constraints_dict
    assert f"TD_FEAS_B_{rxn_ab.id}" not in constraints_dict

    # Expected total number of linear constraints
    assert len(problem.constraints) == NUM_CONSTRAINTS_TFBA


def test_build_tfba_problem_indicator_constraints(
    simple_thermo_model: ThermoModel,
) -> None:
    """Test the *indicator* constraints produced for the TFBA problem.

    These replace the old hand-chosen Big-M couplings:
      - ``V_FU_COUPLING_{rxn}``   : FU == 0  ⇒  F_{rxn}   <= 0  (⇔ == 0 since F >= 0)
      - ``V_BU_COUPLING_{rxn}``   : BU == 0  ⇒  R_{rxn}   <= 0  (⇔ == 0 since R >= 0)
      - ``NU_NET_FLUX_{rxn}``     : NU == 1  ⇒  net_{rxn} == 0
      - ``TD_FEAS_F_{rxn}``       : FU == 1  ⇒  DG_{rxn}  <= 0
      - ``TD_FEAS_B_{rxn}``       : BU == 1  ⇒  DG_{rxn}  >= 0
    """
    builder = ProblemBuilder(formulation="indicator")
    problem = builder.build_tfba_problem(simple_thermo_model)
    rxn_ab = simple_thermo_model.reactions.get_by_id("R_AB")

    indicators = problem.indicator_constraints
    assert all(isinstance(ic, IndicatorConstraint) for ic in indicators)
    assert len(indicators) == NUM_INDICATORS_TFBA

    ind_by_name = {ic.name: ic for ic in indicators}

    # V_FU_COUPLING: FU == 0 => F_R_AB <= 0
    v_fu = ind_by_name[f"V_FU_COUPLING_{rxn_ab.id}"]
    assert v_fu.binary_variable == rxn_ab.forward_use_variable_name
    assert v_fu.active_value == 0
    assert v_fu.expression == {rxn_ab.forward_variable_name: 1.0}
    assert v_fu.sense == "<="
    assert v_fu.rhs == 0.0

    # V_BU_COUPLING: BU == 0 => R_R_AB <= 0
    v_bu = ind_by_name[f"V_BU_COUPLING_{rxn_ab.id}"]
    assert v_bu.binary_variable == rxn_ab.backward_use_variable_name
    assert v_bu.active_value == 0
    assert v_bu.expression == {rxn_ab.reverse_variable_name: 1.0}
    assert v_bu.sense == "<="
    assert v_bu.rhs == 0.0

    # NU_NET_FLUX: NU == 1 => R_AB == 0
    nu_net = ind_by_name[f"NU_NET_FLUX_{rxn_ab.id}"]
    assert nu_net.binary_variable == rxn_ab.not_use_variable_name
    assert nu_net.active_value == 1
    assert nu_net.expression == {rxn_ab.id: 1.0}
    assert nu_net.sense == "=="
    assert nu_net.rhs == 0.0

    # TD_FEAS_F: FU == 1 => DG_R_AB <= 0
    td_f = ind_by_name[f"TD_FEAS_F_{rxn_ab.id}"]
    assert td_f.binary_variable == rxn_ab.forward_use_variable_name
    assert td_f.active_value == 1
    assert td_f.expression == {f"DG_{rxn_ab.id}": 1.0}
    assert td_f.sense == "<="
    assert td_f.rhs == 0.0

    # TD_FEAS_B: BU == 1 => DG_R_AB >= 0
    td_b = ind_by_name[f"TD_FEAS_B_{rxn_ab.id}"]
    assert td_b.binary_variable == rxn_ab.backward_use_variable_name
    assert td_b.active_value == 1
    assert td_b.expression == {f"DG_{rxn_ab.id}": 1.0}
    assert td_b.sense == ">="
    assert td_b.rhs == 0.0


def test_build_tfba_problem_bigm_is_default(simple_thermo_model: ThermoModel) -> None:
    """The default ``"bigm"`` formulation emits the on/off coupling and thermo
    feasibility as per-reaction tight Big-M LINEAR constraints — not indicators.

    ``ProblemBuilder()`` with no ``formulation`` argument is the production
    default that the whole pipeline rides; the module docstring in
    ``problem_builder.py`` explains why Big-M beats indicators for the
    variability-style workloads that dominate stoika. This pins that default
    so a silent flip to indicators — which would change the matrix the solver
    sees — is caught.
    """
    builder = ProblemBuilder()  # default formulation == "bigm"
    assert builder.formulation == "bigm"
    problem = builder.build_tfba_problem(simple_thermo_model)
    rxn_ab = simple_thermo_model.reactions.get_by_id("R_AB")
    constraints_dict = {c.name: c for c in problem.constraints}

    # No native indicator constraints in bigm mode.
    assert problem.indicator_constraints == []

    # The couplings/feasibility appear as LINEAR rows instead.
    assert f"V_FU_COUPLING_{rxn_ab.id}" in constraints_dict
    assert f"V_BU_COUPLING_{rxn_ab.id}" in constraints_dict
    # NU-net-flux is a two-sided Big-M (separate UB and LB rows) in linear form.
    assert f"NU_NET_FLUX_UB_{rxn_ab.id}" in constraints_dict
    assert f"NU_NET_FLUX_LB_{rxn_ab.id}" in constraints_dict
    assert f"TD_FEAS_F_{rxn_ab.id}" in constraints_dict
    assert f"TD_FEAS_B_{rxn_ab.id}" in constraints_dict

    # Per-reaction tight Big-M: the coefficient equals the reaction's own bound
    # (REACTION_BOUND_VALUE), not an inflated global M.
    #   V_FU_COUPLING:  v_forward − forward_ub·FU ≤ 0
    v_fu = constraints_dict[f"V_FU_COUPLING_{rxn_ab.id}"]
    assert v_fu.expression == {
        rxn_ab.forward_variable_name: 1.0,
        rxn_ab.forward_use_variable_name: -REACTION_BOUND_VALUE,
    }
    assert v_fu.ub == 0.0
    #   NU_NET_FLUX_UB:  v_net + ub_net·NU ≤ ub_net   (NU=1 ⇒ v_net ≤ 0)
    nu_ub = constraints_dict[f"NU_NET_FLUX_UB_{rxn_ab.id}"]
    assert nu_ub.expression == {
        rxn_ab.id: 1.0,
        rxn_ab.not_use_variable_name: REACTION_BOUND_VALUE,
    }
    assert nu_ub.ub == REACTION_BOUND_VALUE


def test_build_tfba_problem_objective(simple_thermo_model: ThermoModel) -> None:
    """Test objective created in the TFBA problem."""
    builder = ProblemBuilder()
    problem = builder.build_tfba_problem(simple_thermo_model)
    # Objective was set to R_AB in the fixture
    assert problem.objective.expression == {"R_AB": 1.0}
    assert (
        problem.objective.direction == "max"
    )  # Default for model.objective = reaction
