"""THERMO-CLOSE-ID — the preparation-identity mutation matrix.

EXPECTED OUTCOMES ARE DECLARED HERE, taken verbatim from the work order, before
any result was inspected:

  controlled mutation                                | prep identity | P identity | execution
  ---------------------------------------------------|---------------|------------|----------
  consumed reference datum that changes an emitted   | CHANGES       | CHANGES    | changes
    Gibbs coefficient                                 |               | (expected  | through P
                                                      |               |  row family)|
  declared reference input NOT emitted in the tested  | CHANGES under | MAY remain | no invented
    problem                                           | declared scope| identical  | difference
  Presolve only                                       | unchanged     | unchanged  | CHANGES
  path / serialisation order only                     | unchanged     | unchanged  | provenance only
  missing charge info vs explicit zero/omission       | DISTINGUISH-  | depends on | refusal or
                                                      | ABLE          | emitted    | override
                                                      |               | maths      | explicit

Two additional required properties: canonical repeatability in a FRESH process,
and no unexpected mutation of the source model.

`B_digest_v1` is NOT modified by any of this. Legacy values stay valid; v2 is a
composite that *includes* v1 rather than replacing it.
"""

from __future__ import annotations

import copy
import json
import subprocess
import sys
from pathlib import Path

import pytest

from stoika.core.preparation_identity import (B_DIGEST_V2_VERSION,
                                                  execution_manifest,
                                                  preparation_identity,
                                                  reference_package_identity)
from stoika.core.state_digest import biological_state_digest
from stoika.optim.canonical import problem_digest
from stoika.optim.problem_builder import ProblemBuilder

ROOT = Path(__file__).resolve().parents[3]
CORE = ROOT / "models/e_coli/e_coli_core/model.json"
THERMO = ROOT / "models/e_coli/e_coli_core/thermo.json"
COMPART = ROOT / "models/e_coli/e_coli_core/compartments.json"


def _prepared():
    from stoika.io.json_importer import load_model_from_json
    from stoika.model_setup.thermo_setup import (ThermoSetupConfig,
                                                     setup_thermo_model)
    m = load_model_from_json(str(CORE))
    tm = setup_thermo_model(
        m, ThermoSetupConfig(thermo_data_filepath=THERMO,
                             compartment_data_filepath=COMPART),
        model_name_suffix="prep_id").thermo_model
    tm.prepare_thermo_data(assume_input_dgf_units=tm.thermo_db_units)
    return tm


@pytest.fixture(scope="module")
def model():
    if not all(p.is_file() for p in (CORE, THERMO, COMPART)):
        pytest.skip("e_coli_core preparation inputs are not present")
    return _prepared()


@pytest.fixture(scope="module")
def package():
    return json.loads(THERMO.read_text())


class TestVersioningIsExplicit:
    """v1 keeps its version and its values; v2 is a composite that includes it."""

    def test_v2_is_a_distinct_version(self, model, package):
        assert preparation_identity(model, package=package)["version"] == \
            B_DIGEST_V2_VERSION == "B_digest_v2"

    def test_v2_contains_the_unmodified_v1_digest(self, model, package):
        v2 = preparation_identity(model, package=package)
        assert (v2["components"]["biological_state_v1"]
                == biological_state_digest(model)["digest"]), (
            "v1 must be embedded unchanged, so legacy values stay comparable"
        )

    def test_v2_declares_what_it_covers(self, model, package):
        v2 = preparation_identity(model, package=package)
        assert "Does NOT cover emitted mathematics" in v2["covers"]

    def test_package_scope_is_recorded_not_assumed(self, model, package):
        consumed = {m.id for m in model.metabolites}
        sub = reference_package_identity(package, consumed_ids=consumed,
                                         scope="consumed_subset")
        full = reference_package_identity(package, scope="complete_source")
        assert sub["package_scope"] == "consumed_subset"
        assert full["package_scope"] == "complete_source"
        assert sub["digest"] != full["digest"], (
            "the two scopes are different definitions and must not collide"
        )

    def test_consumed_subset_requires_the_consumed_ids(self, package):
        with pytest.raises(ValueError):
            reference_package_identity(package, scope="consumed_subset")


class TestRowConsumedReferenceDatumChanges:
    """Row 1: a consumed datum that changes an emitted Gibbs coefficient."""

    def test_prep_identity_changes(self, model, package):
        before = preparation_identity(model, package=package)["digest"]
        consumed = {m.id for m in model.metabolites}
        target = next(k for k, e in package["metabolites"].items()
                      if k in consumed and e.get("error") == "Nil"
                      and e.get("deltaGf_std") is not None)
        mutated = copy.deepcopy(package)
        mutated["metabolites"][target]["deltaGf_std"] = \
            float(mutated["metabolites"][target]["deltaGf_std"]) + 1.0
        after = preparation_identity(model, package=mutated)["digest"]
        assert after != before

    def test_the_change_localises_to_the_package_component(self, model, package):
        consumed = {m.id for m in model.metabolites}
        target = next(k for k, e in package["metabolites"].items()
                      if k in consumed and e.get("error") == "Nil")
        mutated = copy.deepcopy(package)
        mutated["metabolites"][target]["deltaGf_std"] = 12345.0
        a = preparation_identity(model, package=package)["components"]
        b = preparation_identity(model, package=mutated)["components"]
        assert a["biological_state_v1"] == b["biological_state_v1"], (
            "the model object did not change, so v1 must not move"
        )
        assert a["reference_package"] != b["reference_package"]


class TestRowUnconsumedReferenceInput:
    """Row 2: a declared input NOT consumed by the tested problem.

    Under consumed_subset the identity must NOT move (it is out of scope);
    under complete_source it MUST. Both are correct — the point is that the
    scope is declared, so the two are never silently interchanged.
    """

    def _with_unconsumed_entry(self, model, package):
        """e_coli_core consumes EVERY entry of its own package, so an unconsumed
        input has to be introduced rather than found. Injecting one into a copy
        is the honest way to create the condition the row describes: a declared
        reference input that the tested problem does not emit.
        """
        consumed = {m.id for m in model.metabolites}
        key = "__unconsumed_probe_c__"
        assert key not in consumed
        base = copy.deepcopy(package)
        base["metabolites"][key] = {"id": key, "name": "probe",
                                    "deltaGf_std": -100.0, "deltaGf_err": 1.0,
                                    "error": "Nil"}
        mutated = copy.deepcopy(base)
        mutated["metabolites"][key]["deltaGf_std"] = 99999.0
        return base, mutated

    def test_consumed_subset_scope_does_not_move(self, model, package):
        base, mutated = self._with_unconsumed_entry(model, package)
        assert (preparation_identity(model, package=mutated,
                                     package_scope="consumed_subset")["digest"]
                == preparation_identity(model, package=base,
                                        package_scope="consumed_subset")["digest"])

    def test_complete_source_scope_does_move(self, model, package):
        base, mutated = self._with_unconsumed_entry(model, package)
        assert (preparation_identity(model, package=mutated,
                                     package_scope="complete_source")["digest"]
                != preparation_identity(model, package=base,
                                        package_scope="complete_source")["digest"])

    def test_no_invented_mathematical_difference(self, model, package):
        """P must not move for a package edit the problem never emits."""
        _base, mutated = self._with_unconsumed_entry(model, package)
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        before = problem_digest(p)["digest"]
        preparation_identity(model, package=mutated,
                             package_scope="complete_source")
        assert problem_digest(p)["digest"] == before


class TestRowPresolveOnly:
    """Row 3: changing only Presolve moves the execution record and nothing else."""

    def test_neither_preparation_nor_p_moves(self, model, package):
        from stoika.solvers.config import SolverConfig
        from stoika.solvers.profiles import apply_profile, get_profile
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        prep = preparation_identity(model, package=package)["digest"]
        pd = problem_digest(p)["digest"]
        a = apply_profile(get_profile("milp_feasible_witness_v1"),
                          SolverConfig(), backend="gurobi")
        b = apply_profile(get_profile("milp_proof_v1"),
                          SolverConfig(), backend="gurobi")
        assert (a.solver_specific_params["gurobi"].get("Presolve")
                != b.solver_specific_params["gurobi"].get("Presolve"))
        assert preparation_identity(model, package=package)["digest"] == prep
        assert problem_digest(p)["digest"] == pd

    def test_the_execution_record_does_move(self):
        m1 = execution_manifest(object(), problem_digest="P",
                                requested={"Presolve": 0}, effective={"Presolve": 0})
        m2 = execution_manifest(object(), problem_digest="P",
                                requested={"Presolve": 2}, effective={"Presolve": 2})
        assert m1["digest"] != m2["digest"]


class TestRowPathAndOrderOnly:
    """Row 4: provenance-only changes must not move semantic identity."""

    def test_serialisation_order_does_not_move_the_package_identity(self, model,
                                                                    package):
        consumed = {m.id for m in model.metabolites}
        reordered = {"metabolites": dict(reversed(list(
            package["metabolites"].items())))}
        for k in ("units", "conditions", "microspecies_source", "cc_basis"):
            if k in package:
                reordered[k] = package[k]
        assert (reference_package_identity(reordered, consumed_ids=consumed)["digest"]
                == reference_package_identity(package, consumed_ids=consumed)["digest"])

    def test_a_provenance_only_field_does_not_move_the_identity(self, model,
                                                               package):
        mutated = copy.deepcopy(package)
        mutated["name"] = "renamed for provenance only"
        for e in list(mutated["metabolites"].values())[:5]:
            e["name"] = "provenance-only rename"
        assert (preparation_identity(model, package=mutated)["digest"]
                == preparation_identity(model, package=package)["digest"])


class TestRowChargeInformationState:
    """Row 5: missing charge info vs a declared omission must be distinguishable."""

    def test_declaring_the_override_moves_the_preparation_identity(self, model,
                                                                   package):
        before = preparation_identity(model, package=package)["digest"]
        original = getattr(model, "allow_uninformative_charge_vector", False)
        try:
            model.allow_uninformative_charge_vector = True
            after = preparation_identity(model, package=package)["digest"]
        finally:
            model.allow_uninformative_charge_vector = original
        assert after != before, (
            "a declared override changes what the prepared case MEANS and must "
            "be visible in its identity"
        )

    def test_the_override_is_recorded_explicitly(self, model, package):
        original = getattr(model, "allow_uninformative_charge_vector", False)
        try:
            model.allow_uninformative_charge_vector = True
            v2 = preparation_identity(model, package=package)
        finally:
            model.allow_uninformative_charge_vector = original
        assert v2["declared_conventions"]["allow_uninformative_charge_vector"] is True


class TestRepeatabilityAndNonMutation:

    def test_repeatable_in_the_same_process(self, model, package):
        assert (preparation_identity(model, package=package)["digest"]
                == preparation_identity(model, package=package)["digest"])

    def test_repeatable_in_a_fresh_process(self):
        script = (
            "import json,sys;sys.path.insert(0,'src')\n"
            "from pathlib import Path\n"
            "from stoika.io.json_importer import load_model_from_json\n"
            "from stoika.model_setup.thermo_setup import ThermoSetupConfig, setup_thermo_model\n"
            "from stoika.core.preparation_identity import preparation_identity\n"
            f"m=load_model_from_json(r'{CORE}')\n"
            f"tm=setup_thermo_model(m,ThermoSetupConfig(thermo_data_filepath=Path(r'{THERMO}'),"
            f"compartment_data_filepath=Path(r'{COMPART}')),model_name_suffix='fresh').thermo_model\n"
            "tm.prepare_thermo_data(assume_input_dgf_units=tm.thermo_db_units)\n"
            f"pkg=json.loads(Path(r'{THERMO}').read_text())\n"
            "print(preparation_identity(tm,package=pkg)['digest'])\n"
        )
        outs = []
        for _ in range(2):
            r = subprocess.run([sys.executable, "-c", script], cwd=ROOT,
                               capture_output=True, text=True, timeout=900)
            assert r.returncode == 0, r.stderr[-1500:]
            outs.append(r.stdout.strip().splitlines()[-1])
        assert outs[0] == outs[1], f"not reproducible across processes: {outs}"

    def test_computing_the_identity_does_not_mutate_the_model(self, model, package):
        before = biological_state_digest(model)["digest"]
        preparation_identity(model, package=package)
        preparation_identity(model, package=package,
                             package_scope="complete_source")
        assert biological_state_digest(model)["digest"] == before


class TestExecutionManifestScope:

    def test_unavailable_fields_are_recorded_not_omitted(self):
        m = execution_manifest(object())
        assert m["backend"] == "unavailable"
        assert m["native_shape"] == "unavailable"
        assert m["P_digest"] == "unavailable"

    def test_it_states_its_own_scope_limit(self):
        assert "not the live solver memory state" in execution_manifest(object())["scope_note"]

    def test_a_real_solver_populates_the_shape(self, model):
        pytest.importorskip("gurobipy")
        from stoika.solvers.gurobi_interface import GurobiInterface
        p = ProblemBuilder(formulation="bigm").build_tfba_problem(model)
        s = GurobiInterface()
        s.build_problem_from_abstract(p)
        man = execution_manifest(s, problem_digest=problem_digest(p)["digest"])
        assert man["native_object_present"] is True
        assert isinstance(man["native_shape"]["num_vars"], int)
        assert man["backend"].lower().startswith("gurobi")
