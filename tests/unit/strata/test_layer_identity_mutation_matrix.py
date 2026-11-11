"""STRATA-T0 — the layer-identity mutation matrix.

The claim these pin is that biology, mathematics and execution are separately
identifiable. That is only meaningful if each identity moves for exactly the
changes it should and for no others:

    change                              B digest    P digest    execution
    -----------------------------------------------------------------------
    repeated identical build            same        same        same
    biological bound / medium change    DIFFERENT   different   different
    big-M -> indicator, same biology    same        DIFFERENT   different
    solver-profile-only change          same        same        DIFFERENT
    backend-only change                 same        same        DIFFERENT

Zero solver calls: execution identity is checked through the profile and backend
identities, not by optimizing.

The third row is the one that matters most, because it is the precondition for
the whole formulation-parity experiment. If compiling under two encodings moved
the B digest, the two arms would not share a biological instance and no parity
claim would be available at all.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from stoika.core.state_digest import (B_DIGEST_VERSION,
                                          biological_state_digest)
from stoika.optim.canonical import P_DIGEST_VERSION, problem_digest
from stoika.optim.inspection import describe_problem
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers.profiles import apply_profile, get_profile, profile_digest
from stoika.solvers.config import SolverConfig

ROOT = Path(__file__).resolve().parents[3]
CORE = ROOT / "models/e_coli/e_coli_core/model.json"
THERMO = ROOT / "models/e_coli/e_coli_core/thermo.json"
COMPART = ROOT / "models/e_coli/e_coli_core/compartments.json"


def _fresh_model():
    from stoika.io.json_importer import load_model_from_json
    from stoika.model_setup.thermo_setup import (ThermoSetupConfig,
                                                     setup_thermo_model)
    m = load_model_from_json(str(CORE))
    tm = setup_thermo_model(
        m, ThermoSetupConfig(thermo_data_filepath=THERMO,
                             compartment_data_filepath=COMPART),
        model_name_suffix="t0_matrix").thermo_model
    tm.prepare_thermo_data(assume_input_dgf_units=tm.thermo_db_units)
    return tm


@pytest.fixture(scope="module")
def model():
    if not (CORE.is_file() and THERMO.is_file() and COMPART.is_file()):
        pytest.skip("e_coli_core thermo inputs are not present")
    return _fresh_model()


# --------------------------------------------------------------------------- #
# determinism
# --------------------------------------------------------------------------- #

class TestDigestsAreDeterministic:

    def test_b_digest_is_stable_across_repeated_computation(self, model):
        a = biological_state_digest(model)
        b = biological_state_digest(model)
        assert a["digest"] == b["digest"]
        assert a["version"] == B_DIGEST_VERSION

    def test_p_digest_is_stable_across_repeated_computation(self, model):
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        assert (problem_digest(p, formulation="bigm")["digest"]
                == problem_digest(p, formulation="bigm")["digest"])

    def test_b_digest_is_stable_across_a_rebuilt_model(self, model):
        """Two independent constructions of the same science must agree."""
        other = _fresh_model()
        assert (biological_state_digest(model)["digest"]
                == biological_state_digest(other)["digest"]), (
            "the same scientific instance built twice must have one identity"
        )

    def test_p_digest_ignores_emission_order(self, model):
        """Order is an artifact of construction, not mathematics."""
        from stoika.optim.problem import AbstractOptimizationProblem
        from stoika.optim.variables import OptimizationVariable
        from stoika.optim.constraints import OptimizationConstraint

        def build(order):
            p = AbstractOptimizationProblem(name="order")
            for i in order:
                p.add_variable(OptimizationVariable(name=f"v{i}", lb=0.0, ub=1.0))
            for i in order:
                p.add_constraint(OptimizationConstraint(
                    name=f"c{i}", expression={f"v{i}": 1.0}, lb=0.0, ub=1.0))
            return p

        assert (problem_digest(build([0, 1, 2, 3]))["digest"]
                == problem_digest(build([3, 1, 0, 2]))["digest"])


# --------------------------------------------------------------------------- #
# row 1 — repeated identical build
# --------------------------------------------------------------------------- #

class TestRepeatedIdenticalBuild:

    def test_all_three_identities_are_unchanged(self, model):
        b0 = biological_state_digest(model)["digest"]
        p0 = problem_digest(ProblemBuilder(formulation="bigm")
                            .build_tfba_problem(model), formulation="bigm")["digest"]
        b1 = biological_state_digest(model)["digest"]
        p1 = problem_digest(ProblemBuilder(formulation="bigm")
                            .build_tfba_problem(model), formulation="bigm")["digest"]
        prof = get_profile("milp_proof_v1")
        assert (b0, p0) == (b1, p1)
        assert profile_digest(prof) == profile_digest(get_profile("milp_proof_v1"))


# --------------------------------------------------------------------------- #
# row 2 — biological change
# --------------------------------------------------------------------------- #

class TestBiologicalChangeMovesBothIdentities:

    def test_a_flux_bound_change_moves_the_b_digest(self, model):
        before = biological_state_digest(model)
        rxn = model.reactions.get_by_id("EX_glc__D_e")
        original = rxn.lower_bound
        try:
            rxn.lower_bound = original + 1.0
            after = biological_state_digest(model)
        finally:
            rxn.lower_bound = original
        assert after["digest"] != before["digest"]
        assert after["components"]["reactions"] != before["components"]["reactions"]
        assert after["components"]["medium"] != before["components"]["medium"], (
            "an exchange bound IS the medium condition"
        )
        assert biological_state_digest(model)["digest"] == before["digest"], (
            "restoring the bound must restore the identity"
        )

    def test_the_change_localises_to_the_expected_components(self, model):
        """Stoichiometry must NOT move when only a bound moved."""
        before = biological_state_digest(model)
        rxn = model.reactions.get_by_id("EX_glc__D_e")
        original = rxn.lower_bound
        try:
            rxn.lower_bound = original + 1.0
            after = biological_state_digest(model)
        finally:
            rxn.lower_bound = original
        assert after["components"]["metabolites"] == before["components"]["metabolites"]
        assert after["components"]["compartments"] == before["components"]["compartments"]

    def test_a_thermodynamic_perturbation_moves_the_b_digest(self, model):
        """A 1e-6 kJ/mol change must be visible; the old signature could not see it."""
        before = biological_state_digest(model)
        target = next((r for r in model.reactions
                       if (getattr(r, "thermo", None) or {}).get("dG_prime_o_r")
                       is not None), None)
        if target is None:
            pytest.skip("no reaction carries a computed dG on this model")
        original = target.thermo["dG_prime_o_r"]
        try:
            target.thermo["dG_prime_o_r"] = original + 1e-6
            after = biological_state_digest(model)
        finally:
            target.thermo["dG_prime_o_r"] = original
        assert after["digest"] != before["digest"]
        assert after["components"]["thermo"] != before["components"]["thermo"]

    def test_a_compartment_condition_change_moves_the_b_digest(self, model):
        before = biological_state_digest(model)
        original = model.compartment_ph["c"]
        try:
            model.compartment_ph["c"] = original + 0.1
            after = biological_state_digest(model)
        finally:
            model.compartment_ph["c"] = original
        assert after["digest"] != before["digest"]
        assert after["components"]["compartments"] != before["components"]["compartments"]


# --------------------------------------------------------------------------- #
# row 3 — formulation change, same biology (the essential row)
# --------------------------------------------------------------------------- #

class TestFormulationChangeMovesOnlyTheMathematics:

    def test_same_biology_different_mathematics(self, model):
        b_before = biological_state_digest(model)["digest"]
        p_bigm = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        b_mid = biological_state_digest(model)["digest"]
        p_ind = ProblemBuilder(formulation="indicator").build_tfba_problem(model)
        b_after = biological_state_digest(model)["digest"]

        assert b_before == b_mid == b_after, (
            "compiling must not change the science. If this fails, the two "
            "formulation arms do not share a biological instance and NO parity "
            "claim is available -- report the mutation, do not weaken this test."
        )
        d_bigm = problem_digest(p_bigm, formulation="bigm")
        d_ind = problem_digest(p_ind, formulation="indicator")
        assert d_bigm["digest"] != d_ind["digest"]

    def test_the_difference_is_where_it_should_be(self, model):
        p_bigm = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        p_ind = ProblemBuilder(formulation="indicator").build_tfba_problem(model)
        a = problem_digest(p_bigm, formulation="bigm")["components"]
        b = problem_digest(p_ind, formulation="indicator")["components"]
        moved = {k for k in a if a[k] != b[k]}
        assert "constraints" in moved or "indicator_constraints" in moved, (
            f"the directionality encoding must show up in the rows; moved={moved}"
        )

    def test_the_two_encodings_have_different_structure(self, model):
        bigm = describe_problem(
            ProblemBuilder(formulation="bigm").build_tfba_problem(model),
            model=model, formulation="bigm")
        ind = describe_problem(
            ProblemBuilder(formulation="indicator").build_tfba_problem(model),
            model=model, formulation="indicator")
        assert bigm["B_digest"]["digest"] == ind["B_digest"]["digest"]
        assert (bigm["indicator_constraints"] != ind["indicator_constraints"]
                or bigm["constraints"]["linear_rows"] != ind["constraints"]["linear_rows"])


# --------------------------------------------------------------------------- #
# rows 4 and 5 — execution-only changes
# --------------------------------------------------------------------------- #

class TestExecutionOnlyChangesMoveNeitherScienceNorMathematics:

    def test_a_profile_change_moves_only_the_execution_identity(self, model):
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        b = biological_state_digest(model)["digest"]
        d = problem_digest(p, formulation="bigm")["digest"]

        witness = get_profile("milp_feasible_witness_v1")
        proof = get_profile("milp_proof_v1")
        cfg_w = apply_profile(witness, SolverConfig(), backend="gurobi")
        cfg_p = apply_profile(proof, SolverConfig(), backend="gurobi")

        assert profile_digest(witness) != profile_digest(proof), (
            "two inference contracts must be distinguishable"
        )
        assert cfg_w.solver_specific_params != cfg_p.solver_specific_params
        assert biological_state_digest(model)["digest"] == b
        assert problem_digest(p, formulation="bigm")["digest"] == d, (
            "applying a numerical policy must not touch the mathematics"
        )

    def test_a_backend_change_moves_only_the_execution_identity(self, model):
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        b = biological_state_digest(model)["digest"]
        d = problem_digest(p, formulation="bigm")["digest"]
        cont = get_profile("continuous_optimum_v1")
        g = apply_profile(cont, SolverConfig(), backend="gurobi")
        c = apply_profile(cont, SolverConfig(), backend="cplex")
        assert set(g.solver_specific_params) != set(c.solver_specific_params), (
            "the backend namespace is part of the execution identity"
        )
        assert biological_state_digest(model)["digest"] == b
        assert problem_digest(p, formulation="bigm")["digest"] == d


# --------------------------------------------------------------------------- #
# the inspector must not need a solver
# --------------------------------------------------------------------------- #

class TestTheInspectorIsSolverFree:

    def test_it_reports_without_building_a_backend(self, model, monkeypatch):
        import gurobipy

        def _boom(*a, **k):
            raise AssertionError("describe_problem built a solver model")

        monkeypatch.setattr(gurobipy.Model, "__init__", _boom)
        rep = describe_problem(
            ProblemBuilder(formulation="bigm").build_tfba_problem(model),
            model=model, formulation="bigm")
        assert rep["variables"]["total"] > 0
        assert rep["constraints"]["linear_rows"] > 0
        assert rep["P_digest"]["version"] == P_DIGEST_VERSION
        assert rep["B_digest"]["version"] == B_DIGEST_VERSION

    def test_it_reports_the_fields_the_experiment_needs(self, model):
        rep = describe_problem(
            ProblemBuilder(formulation="bigm").build_tfba_problem(model),
            model=model, formulation="bigm")
        assert set(rep["variables"]["by_domain"]) <= {"continuous", "binary",
                                                      "integer"}
        for key in ("variables", "constraints", "indicator_constraints",
                    "sos_constraints", "objective", "P_digest", "B_digest"):
            assert key in rep
        assert rep["constraints"]["nonzeros"] > rep["constraints"]["linear_rows"]


# --------------------------------------------------------------------------- #
# T0-CLOSE 1.1 — the formulation label is provenance, not identity
# --------------------------------------------------------------------------- #

class TestTheFormulationLabelIsNotHashed:
    """`P_digest_v1` covers emitted mathematics only.

    Excluding the label is sound ONLY because the emitted objects already
    determine the distinction. These tests are what makes that sound rather
    than assumed.
    """

    def test_the_label_does_not_enter_the_digest(self, model):
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        a = problem_digest(p, formulation="bigm")
        b = problem_digest(p, formulation="indicator")   # deliberate mislabel
        c = problem_digest(p)                            # no label at all
        assert a["digest"] == b["digest"] == c["digest"], (
            "the digest must describe what was EMITTED, not how it was described"
        )

    def test_the_label_is_still_reported_as_provenance(self, model):
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        assert problem_digest(p, formulation="bigm")["formulation_label"] == "bigm"
        assert problem_digest(p)["formulation_label"] is None

    def test_the_emitted_objects_alone_distinguish_the_encodings(self, model):
        """The redundancy claim, measured rather than asserted."""
        bigm = problem_digest(
            ProblemBuilder(formulation="bigm").build_tfba_problem(model))
        ind = problem_digest(
            ProblemBuilder(formulation="indicator").build_tfba_problem(model))
        assert bigm["digest"] != ind["digest"], (
            "if this ever fails, the label may NOT be excluded from the digest"
        )
        moved = {k for k in bigm["components"]
                 if bigm["components"][k] != ind["components"][k]}
        assert moved == {"constraints", "indicator_constraints"}, (
            f"the encodings must differ in the rows, and only there; got {moved}"
        )

    def test_formulation_is_absent_from_the_component_map(self, model):
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        assert "formulation" not in problem_digest(p, formulation="bigm")["components"]
        assert "version" not in problem_digest(p)["components"]


# --------------------------------------------------------------------------- #
# T0-CLOSE 1.3 — a preset is a numerical profile PLUS an evidence contract
# --------------------------------------------------------------------------- #

class TestPresetSeparation:

    def test_the_two_halves_are_addressable_separately(self):
        from stoika.solvers.profiles import (evidence_contract_of,
                                                 numerical_profile_of)
        p = get_profile("milp_proof_v1")
        n, e = numerical_profile_of(p), evidence_contract_of(p)
        assert n.profile_id == "milp_proof_v1"
        assert "Presolve" in n.must_read_back
        assert e.purpose and e.required_evidence

    def test_the_numerical_half_carries_no_claim_boundary(self):
        from stoika.solvers.profiles import numerical_profile_of
        n = numerical_profile_of(get_profile("milp_proof_v1"))
        for forbidden in ("claims_supported", "claims_not_supported",
                          "required_evidence"):
            assert not hasattr(n, forbidden), (
                f"the execution half must not carry {forbidden}"
            )

    def test_the_evidence_half_carries_no_solver_settings(self):
        from stoika.solvers.profiles import evidence_contract_of
        e = evidence_contract_of(get_profile("milp_proof_v1"))
        for forbidden in ("backend_requested", "engine_requested",
                          "must_read_back", "backends"):
            assert not hasattr(e, forbidden), (
                f"the inference half must not carry {forbidden}"
            )

    def test_the_two_presets_differ_in_what_they_license_not_only_in_settings(self):
        from stoika.solvers.profiles import evidence_contract_of
        witness = evidence_contract_of(get_profile("milp_feasible_witness_v1"))
        proof = evidence_contract_of(get_profile("milp_proof_v1"))
        assert witness.permits_optimality_claim() is False
        assert proof.permits_optimality_claim() is True

    def test_an_optimality_claim_is_gated_by_the_contract_not_the_settings(self):
        """The MIN-M2 lesson, pinned.

        A run under witness settings that happens to return `optimal` must
        still not license an optimality claim.
        """
        from stoika.solvers.profiles import check_evidence, evidence_contract_of
        looks_optimal = {"status": "optimal", "objective": 994.0,
                         "best_bound": 994.0, "primal_solution": [1.0]}
        witness = get_profile("milp_feasible_witness_v1")
        assert check_evidence(witness, looks_optimal).sufficient, (
            "the witness contract IS satisfied — for existence"
        )
        assert evidence_contract_of(witness).permits_optimality_claim() is False, (
            "but it must never license the optimality claim the status suggests"
        )
