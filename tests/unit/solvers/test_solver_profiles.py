"""Contract tests for the named solver-profile registry.

These pin the properties E-PROFILES-R1 claims. They are deliberately about the
*contract* — identity, backend scope, request application, read-back
requirements, override recording, and the separation of numerical settings from
evidence semantics — and not about solver performance.
"""

from __future__ import annotations

import pytest

from stoika.solvers.config import SolverConfig
from stoika.solvers.profiles import (
    PROFILES,
    ProfileError,
    ProfileIncompatibleError,
    UnknownProfileError,
    apply_profile,
    check_compatibility,
    check_evidence,
    get_profile,
    list_profiles,
    profile_digest,
    with_overrides,
)

PRODUCTION_IDS = {
    "continuous_optimum_v1",
    "milp_feasible_witness_v1",
    "milp_proof_v1",
    "milp_enumeration_v1",
    "canonical_representative_v1",
}
DIAGNOSTIC_IDS = {"numerical_diagnostic_v1"}


class TestIdentityIsStable:
    """Profile ids, versions and digests must not drift silently."""

    def test_the_expected_profiles_are_registered(self):
        assert set(PROFILES) == PRODUCTION_IDS | DIAGNOSTIC_IDS

    @pytest.mark.parametrize("pid", sorted(PRODUCTION_IDS | DIAGNOSTIC_IDS))
    def test_every_profile_declares_id_version_and_provenance(self, pid):
        p = get_profile(pid)
        assert p.profile_id == pid
        assert p.profile_version.count(".") == 2, "version must be semantic"
        assert len(p.provenance) > 80, (
            "every profile must record where its non-default values come from; "
            "the amendment forbids inventing tuning folklore"
        )

    def test_digest_is_deterministic_across_calls(self):
        for pid in PROFILES:
            assert profile_digest(get_profile(pid)) == profile_digest(get_profile(pid))

    def test_digests_are_distinct_across_profiles(self):
        digests = {profile_digest(p) for p in list_profiles()}
        assert len(digests) == len(PROFILES), "two profiles collide on their digest"

    def test_pinning_a_wrong_version_is_an_error(self):
        with pytest.raises(UnknownProfileError):
            get_profile("milp_proof_v1", version="9.9.9")

    def test_unknown_profile_is_an_error(self):
        with pytest.raises(UnknownProfileError):
            get_profile("no_such_profile_v1")


class TestBackendScopeIsExplicit:
    """Backend-specific parameters must never be implied portable."""

    @pytest.mark.parametrize("pid", sorted(PROFILES))
    def test_every_profile_names_its_backends(self, pid):
        assert get_profile(pid).backends, "backend scope must be explicit"

    def test_a_profile_refuses_a_backend_it_is_not_defined_for(self):
        p = get_profile("milp_proof_v1")
        assert "cplex" not in p.backends
        report = check_compatibility(p, backend="cplex", problem_class="milp")
        assert not report.compatible
        assert any("not portable" in r for r in report.reasons)
        with pytest.raises(ProfileIncompatibleError):
            report.raise_if_incompatible()

    def test_apply_profile_refuses_an_undefined_backend(self):
        with pytest.raises(ProfileIncompatibleError):
            apply_profile(get_profile("milp_proof_v1"), SolverConfig(),
                          backend="cplex")

    def test_canonical_representative_is_scoped_to_the_two_l2_backends(self):
        """relaxation.py:137 states the L2 path exists for gurobi and cplex only."""
        assert set(get_profile("canonical_representative_v1").backends) == {
            "gurobi", "cplex"}


class TestIncompatibilityIsDetectedBeforeSolving:
    def test_a_milp_profile_rejects_an_lp_problem_class(self):
        report = check_compatibility(get_profile("milp_proof_v1"),
                                     backend="gurobi", problem_class="lp")
        assert not report.compatible

    def test_a_missing_capability_is_detected(self):
        report = check_compatibility(
            get_profile("canonical_representative_v1"),
            backend="gurobi", problem_class="miqp",
            available_capabilities=("milp",),  # no quadratic_objective
        )
        assert not report.compatible
        assert any("quadratic_objective" in r for r in report.reasons)

    def test_a_compatible_request_passes(self):
        report = check_compatibility(get_profile("milp_proof_v1"),
                                     backend="gurobi", problem_class="milp",
                                     available_capabilities=("milp",))
        assert report.compatible and report.reasons == ()


class TestRequestedValuesReachTheConfig:
    def test_backend_parameters_land_in_the_backend_namespace(self):
        cfg = apply_profile(get_profile("milp_proof_v1"), SolverConfig(),
                            backend="gurobi")
        assert cfg.solver_specific_params["gurobi"]["Presolve"] == 0
        assert cfg.solver_specific_params["gurobi"]["IntFeasTol"] == 1e-9

    def test_engine_fields_land_on_the_config(self):
        cfg = apply_profile(get_profile("milp_proof_v1"), SolverConfig(),
                            backend="gurobi")
        assert cfg.lp_feasibility_tolerance == 1e-9
        assert cfg.milp_integer_feasibility_tolerance == 1e-9

    def test_the_source_config_is_not_mutated(self):
        base = SolverConfig()
        before = base.model_dump()
        apply_profile(get_profile("milp_proof_v1"), base, backend="gurobi")
        assert base.model_dump() == before

    def test_pre_existing_backend_params_survive(self):
        base = SolverConfig(solver_specific_params={"gurobi": {"TimeLimit": 30}})
        cfg = apply_profile(get_profile("milp_proof_v1"), base, backend="gurobi")
        assert cfg.solver_specific_params["gurobi"]["TimeLimit"] == 30
        assert cfg.solver_specific_params["gurobi"]["Presolve"] == 0


class TestReadBackIsRequired:
    """The parameters that must be attested off the live solver."""

    @pytest.mark.parametrize("pid", sorted(PROFILES))
    def test_every_profile_names_parameters_to_read_back(self, pid):
        assert get_profile(pid).must_read_back, (
            "a profile with no read-back requirement cannot support any claim "
            "about the policy it ran under"
        )

    def test_the_proof_profile_requires_presolve_read_back(self):
        """Because Presolve=2 returned a wrong optimum with a matching bound."""
        assert "Presolve" in get_profile("milp_proof_v1").must_read_back

    def test_the_witness_profile_matches_the_accepted_audit_tuple(self):
        """a separate analysis script and three sibling audits."""
        assert set(get_profile("milp_feasible_witness_v1").must_read_back) == {
            "IntFeasTol", "FeasibilityTol"}

    @pytest.mark.parametrize("pid", sorted(PROFILES))
    def test_read_back_names_are_actually_requested(self, pid):
        p = get_profile(pid)
        requested = set()
        for params in p.backend_requested.values():
            requested |= set(params)
        assert set(p.must_read_back) <= requested, (
            f"{pid} demands read-back of parameters it never requests: "
            f"{sorted(set(p.must_read_back) - requested)}"
        )


class TestEvidenceSemanticsAreSeparateFromParameters:
    """The essential distinction: same result, different licensed claim."""

    INCUMBENT_ONLY = {"status": "optimal", "objective": 313.0,
                      "primal_solution": [1.0], "best_bound": None}
    WITH_BOUND = {"status": "optimal", "objective": 313.0,
                  "primal_solution": [1.0], "best_bound": 313.0}

    def test_an_incumbent_suffices_for_existence(self):
        check = check_evidence(get_profile("milp_feasible_witness_v1"),
                               self.INCUMBENT_ONLY)
        assert check.sufficient

    def test_the_same_incumbent_does_not_suffice_for_optimality(self):
        check = check_evidence(get_profile("milp_proof_v1"), self.INCUMBENT_ONLY)
        assert not check.sufficient
        assert "best_bound" in check.missing_evidence
        assert check.notes, "the reason must be reported, not just the verdict"

    def test_an_incumbent_plus_bound_suffices_for_the_proof_profile(self):
        assert check_evidence(get_profile("milp_proof_v1"), self.WITH_BOUND).sufficient

    def test_the_witness_profile_forbids_an_optimality_claim(self):
        p = get_profile("milp_feasible_witness_v1")
        assert any("optimality" in c for c in p.claims_not_supported)

    def test_the_enumeration_profile_separates_membership_from_completeness(self):
        p = get_profile("milp_enumeration_v1")
        joined = " ".join(p.claims_supported + p.claims_not_supported).lower()
        assert "completeness" in joined
        assert "termination_reason" in p.required_evidence, (
            "a capped enumeration must not be silently reportable as exhaustion"
        )

    @pytest.mark.parametrize("pid", sorted(PROFILES))
    def test_every_profile_declares_both_halves_of_its_claim_boundary(self, pid):
        p = get_profile(pid)
        assert p.claims_supported and p.claims_not_supported


class TestProductionAndDiagnosticStayDistinguishable:
    def test_the_diagnostic_profile_is_marked_non_production(self):
        assert get_profile("numerical_diagnostic_v1").production is False

    def test_production_listing_excludes_it(self):
        ids = {p.profile_id for p in list_profiles(production_only=True)}
        assert ids == PRODUCTION_IDS

    def test_the_diagnostic_profile_forbids_becoming_project_policy(self):
        p = get_profile("numerical_diagnostic_v1")
        assert any("project-wide" in c or "canonical" in c
                   for c in p.claims_not_supported)

    def test_all_other_profiles_are_production(self):
        for pid in PRODUCTION_IDS:
            assert get_profile(pid).production is True


class TestAdvancedOverridesAreRecorded:
    def test_an_override_changes_the_identity_and_the_digest(self):
        base = get_profile("milp_proof_v1")
        over = with_overrides(base, {"Presolve": 2},
                              reason="reproducing the 311 screening result")
        assert over.profile_id.endswith("+override")
        assert profile_digest(over) != profile_digest(base)

    def test_the_override_value_actually_applies(self):
        over = with_overrides(get_profile("milp_proof_v1"), {"Presolve": 2},
                              reason="screening reproduction")
        cfg = apply_profile(over, SolverConfig(), backend="gurobi")
        assert cfg.solver_specific_params["gurobi"]["Presolve"] == 2

    def test_the_reason_is_retained(self):
        over = with_overrides(get_profile("milp_proof_v1"), {"Presolve": 2},
                              reason="screening reproduction")
        assert over.overrides["__reason__"] == "screening reproduction"

    def test_an_override_without_a_reason_is_refused(self):
        with pytest.raises(ProfileError):
            with_overrides(get_profile("milp_proof_v1"), {"Presolve": 2}, reason="")

    def test_the_registry_entry_is_unchanged_by_an_override(self):
        base_digest = profile_digest(get_profile("milp_proof_v1"))
        with_overrides(get_profile("milp_proof_v1"), {"Presolve": 2}, reason="x")
        assert profile_digest(get_profile("milp_proof_v1")) == base_digest


class TestProvenanceIsTraceable:
    """The amendment forbids invented tuning; each value must trace to practice."""

    def test_the_proof_profile_cites_the_measured_presolve_defect(self):
        prov = get_profile("milp_proof_v1").provenance
        assert "a separate workflow" in prov
        assert "311" in prov and "313" in prov

    def test_the_canonical_profile_cites_the_relaxation_docstring(self):
        prov = get_profile("canonical_representative_v1").provenance
        assert "_deterministic_relax_config" in prov
        assert "Threads=4" in prov, "the code sets 4, not 1"

    def test_the_canonical_profile_does_not_claim_determinism(self):
        p = get_profile("canonical_representative_v1")
        assert any("DETERMINISM" in c or "determinism" in c.lower()
                   for c in p.claims_not_supported)
