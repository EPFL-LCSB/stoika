"""The correlated ΔG′° block has to survive a ``save_json_model`` round trip.

The defect, measured on 2026-08-11 before the fix:

* ``core/thermo_model.py`` holds ``cc_uncertainty_basis`` / ``cc_component_slack``
  in memory only;
* ``io/json_exporter.py`` wrote exactly one model-level thermo key,
  ``thermo_db_units`` -- the basis was never serialised;
* ``io/json_importer.py`` then set ``_thermo_data_loaded=True`` and
  ``_thermo_problem_dirty=False``, so the reloaded model *claimed a complete and
  consistent thermodynamic state* while its basis was ``None``;
* every downstream guard re-prepares only ``if _thermo_problem_dirty or not
  _thermo_data_loaded``, so nothing was ever re-derived, and the rebuilt MILP
  silently lost the whole shared block.

Measured cost of the loss: ``e_coli_core`` 1039 x 895 fresh against 790 x 760
resumed (188 ``Z_CC``, 61 ``G_CC``, 74 ``CC_DGSTD`` rows, 61 ``CC_COORD`` rows
gone); ``iML1515`` 24368 x 21125 against the same problem missing 2749 columns
and 2105 rows. Nothing covered this: ``tests/unit/io/`` had no ``cc_*``
reference at all.

There were two independent breaks, and fixing either alone leaves the correlated
path off -- the basis object, and the ``cc_basis`` provenance block that
``ThermoModel._correlated_path_enabled`` gates on, which is read from the
*thermo database file* and is never re-read by a reloaded model. Both are
asserted below.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from stoika.core.thermo_model import ThermoModel
from stoika.io.json_exporter import CC_STATE_KEY, save_json_model
from stoika.io.json_importer import load_model_from_json
from stoika.optim.problem_builder import (
    CC_COORD_PREFIX,
    CC_COUPLING_PREFIX,
    CC_G_PREFIX,
    CC_W_PREFIX,
    CC_Z_PREFIX,
    ProblemBuilder,
)
from stoika.thermo.cc_basis import (
    CC_STATE_SCHEMA_VERSION,
    CCStateDecodeError,
    ReactionUncertaintyBasis,
    SharedBlockFactorization,
    decode_index_map,
    encode_index_map,
)
from stoika.utils.exceptions import ThermodynamicDataError
from tests.helpers.thermoguard import (
    CORE_MODEL_JSON,
    CORE_THERMO_DB_JSON,
    ECOLI_COMPARTMENTS_JSON,
    REPO_ROOT,
    load_core_model,
)

CORE_LEXICON = REPO_ROOT / "models/e_coli/e_coli_core/lexicon.csv"

requires_core_thermo_db = pytest.mark.skipif(
    not (CORE_THERMO_DB_JSON.is_file() and CORE_MODEL_JSON.is_file()),
    reason=(
        f"{CORE_THERMO_DB_JSON} is absent; data/equilibrator_thermo/ is "
        "gitignored and regenerable"
    ),
)


# --------------------------------------------------------------- the codec
# These need no eQuilibrator parameter file and no curated data: they build a
# basis by hand, which is also what tests/unit/optim/test_cc_coupling.py does.


def _hand_made_factorized_basis() -> ReactionUncertaintyBasis:
    """Three reactions over two coordinates and two one-hot columns."""
    coord_sqrt = np.array([[2.5, -0.125], [0.0, 1.0 / 3.0]])
    factorization = SharedBlockFactorization(
        coord_ids=[7, 41],
        coord_sqrt=coord_sqrt,
        coord_rows=[{0: 1.0, 1: -2.0}, {}, {1: 0.5}],
        direct_columns=["inf:0", "tr:3"],
        direct_rows=[{}, {0: 1.0e-9, 1: -0.25}, {1: 7.0 / 3.0}],
        n_inf_columns=1,
        n_residual_columns=0,
        n_transform_columns=1,
    )
    u = factorization.dense_u()
    raw = np.linalg.norm(u, axis=1)
    return ReactionUncertaintyBasis(
        reaction_ids=["A", "B", "C"],
        U=u,
        floor_slack=np.zeros(3),
        sigma=raw,
        sigma_raw=raw,
        n_naive=11,
        n_naive_l_c=9,
        rmse_inf_kj=1.0e5,
        sigma_floor_kj=0.0,
        n_residual_columns=0,
        n_transform_columns=1,
        factorization=factorization,
        n_null_columns_dropped=2,
        max_dropped_column_kj=4.7e-10,
    )


def _hand_made_flat_basis() -> ReactionUncertaintyBasis:
    """No factorization -- the flat form the small models and the unit tests use."""
    u = np.array([[1.5, -0.5, 0.0], [0.0, 2.0, 0.0]])
    raw = np.linalg.norm(u, axis=1)
    slack = np.array([0.75, 0.0])
    return ReactionUncertaintyBasis(
        reaction_ids=["R1", "R2"],
        U=u,
        floor_slack=slack,
        sigma=np.sqrt(raw**2 + slack**2),
        sigma_raw=raw,
        n_naive=3,
        n_naive_l_c=3,
        rmse_inf_kj=1.0e5,
        sigma_floor_kj=0.75,
    )


def _through_json(basis: ReactionUncertaintyBasis) -> ReactionUncertaintyBasis:
    """Round trip through a real JSON document, not just through the dicts."""
    return ReactionUncertaintyBasis.from_json_dict(
        json.loads(json.dumps(basis.to_json_dict()))
    )


@pytest.mark.parametrize(
    "make_basis", [_hand_made_factorized_basis, _hand_made_flat_basis]
)
def test_the_basis_round_trips_bit_for_bit(make_basis) -> None:
    """Every array identical -- ``==``, not ``approx``. A coupling coefficient
    that moved in the 15th digit is a different MILP."""
    before = make_basis()
    after = _through_json(before)

    assert after.reaction_ids == before.reaction_ids
    assert np.array_equal(after.U, before.U)
    assert np.array_equal(after.floor_slack, before.floor_slack)
    assert np.array_equal(after.sigma, before.sigma)
    assert np.array_equal(after.sigma_raw, before.sigma_raw)
    assert after.k == before.k
    assert after.rmse_inf_kj == before.rmse_inf_kj
    assert after.sigma_floor_kj == before.sigma_floor_kj
    assert after.summary() == before.summary()


def test_the_factorization_round_trips_bit_for_bit() -> None:
    before = _hand_made_factorized_basis().factorization
    after = _through_json(_hand_made_factorized_basis()).factorization

    assert after is not None
    assert after.coord_ids == before.coord_ids
    assert np.array_equal(after.coord_sqrt, before.coord_sqrt)
    assert after.coord_sqrt.shape == before.coord_sqrt.shape
    assert after.coord_rows == before.coord_rows
    assert after.direct_columns == before.direct_columns
    assert after.direct_rows == before.direct_rows
    assert after.n_inf_columns == before.n_inf_columns
    assert after.n_transform_columns == before.n_transform_columns
    assert [after.u_row(i) for i in range(3)] == [before.u_row(i) for i in range(3)]


def test_sparse_rows_keep_their_insertion_order() -> None:
    """Not cosmetic. ``u_row`` sums ``acc += v · coord_sqrt[c]`` in
    dict-iteration order and floating-point addition is not associative, so
    sorting the entries on the way out is a *different* matrix.

    Caught 2026-08-11 by round-tripping a relaxed model: two ``DGSTD`` bounds
    on ``e_coli_core`` came back 1-2 ULP away (0.006518301319001871 against
    ...857) once ``cc_component_slack`` was non-empty, because the box widening
    is the only caller of ``u_row`` and it is skipped when nothing is relaxed.
    """
    unsorted = {5: 1.0, 0: 2.0, 3: -0.5}
    blob = json.loads(json.dumps(encode_index_map(unsorted)))

    assert blob["i"] == [5, 0, 3]
    assert list(decode_index_map(blob)) == [5, 0, 3]

    # (1e16 + -1e16) + 1 is 1; (-1e16 + 1) + 1e16 is 0. Same three numbers.
    factorization = SharedBlockFactorization(
        coord_ids=[0, 1, 2],
        coord_sqrt=np.array([[1e16], [-1e16], [1.0]]),
        coord_rows=[{1: 1.0, 2: 1.0, 0: 1.0}],
        direct_columns=[],
        direct_rows=[{}],
    )
    assert factorization.u_row(0) == {}  # the insertion order cancels to zero

    after = SharedBlockFactorization.from_json_dict(
        json.loads(json.dumps(factorization.to_json_dict()))
    )
    assert after.coord_rows == factorization.coord_rows
    assert list(after.coord_rows[0]) == [1, 2, 0]
    assert after.u_row(0) == factorization.u_row(0)


def test_u_is_not_stored_when_the_factorization_reproduces_it() -> None:
    """The size argument: ``U`` is ``n x k`` dense (1741 x 2393 on iML1515) and
    is ``factorization.dense_u()`` by construction, so it is recomputed rather
    than written."""
    blob = _hand_made_factorized_basis().to_json_dict()
    assert blob["u"] is None
    assert blob["factorization"] is not None

    flat = _hand_made_flat_basis().to_json_dict()
    assert flat["factorization"] is None
    assert flat["u"] is not None  # nothing to recompute from


def test_an_all_zero_column_block_keeps_its_shape() -> None:
    """``coord_sqrt`` legitimately has zero columns, and ``k`` is read off its
    shape -- so the encoding stores the shape rather than inferring it."""
    empty = SharedBlockFactorization(
        coord_ids=[],
        coord_sqrt=np.zeros((0, 0)),
        coord_rows=[{}, {}],
        direct_columns=["tr:0"],
        direct_rows=[{0: 1.0}, {0: -1.0}],
    )
    after = SharedBlockFactorization.from_json_dict(
        json.loads(json.dumps(empty.to_json_dict()))
    )
    assert after.coord_sqrt.shape == (0, 0)
    assert after.n_coordinates == 0
    assert after.n_coord_directions == 0
    assert after.k == 1


def _column_out_of_range(blob: dict[str, Any]) -> None:
    blob["factorization"]["coord_sqrt"]["rows"][0] = {"i": [99], "v": [1.0]}


def _index_and_value_lists_disagree(blob: dict[str, Any]) -> None:
    blob["factorization"]["coord_sqrt"]["rows"][0]["i"] = [0]


@pytest.mark.parametrize(
    ("mutate", "match"),
    [
        (lambda b: b.__setitem__("reaction_ids", ["A", "B"]), "names 2 reactions"),
        (lambda b: b["factorization"].__setitem__("coord_rows", [{"i": [], "v": []}]),
         "coordinate rows"),
        (lambda b: b["factorization"]["coord_sqrt"].__setitem__("shape", [9, 2]),
         "declares 9 rows"),
        (_column_out_of_range, "outside the declared shape"),
        (_index_and_value_lists_disagree, "malformed sparse matrix row 0"),
        (lambda b: b.__setitem__("factorization", None), "neither a factorization"),
    ],
)
def test_a_malformed_basis_raises_rather_than_decoding_to_something_else(
    mutate, match
) -> None:
    blob = _hand_made_factorized_basis().to_json_dict()
    mutate(blob)
    with pytest.raises(CCStateDecodeError, match=match):
        ReactionUncertaintyBasis.from_json_dict(blob)


# ------------------------------------------------- the model-level cc_state


def _model_with_state(basis: ReactionUncertaintyBasis | None) -> ThermoModel:
    model = ThermoModel(id_or_model="cc_state_probe")
    model.cc_uncertainty_basis = basis
    model.cc_basis_provenance = {"cc_params_md5": "deadbeef", "dim": 794}
    model.cc_component_slack = {3: 0.25}
    model.cc_basis_report = {"k": 0 if basis is None else basis.k}
    model.dg_unc_ci_factor = 2.5
    model.cc_sigma_floor_kj = 0.0
    model.thermo_db_conditions = {"rmse_inf_kj": 1.0e5}
    return model


def test_the_model_block_restores_the_basis_and_the_provenance_together() -> None:
    """Both breaks in one assertion: restoring only one leaves the correlated
    path off, because ``_correlated_path_enabled`` short-circuits on a missing
    ``cc_basis_provenance`` before it ever looks at the basis."""
    source = _model_with_state(_hand_made_factorized_basis())
    blob = json.loads(json.dumps(source.cc_state_to_dict()))

    target = ThermoModel(id_or_model="target")
    target.load_cc_state_from_dict(blob)

    assert target.cc_uncertainty_basis is not None
    assert np.array_equal(
        target.cc_uncertainty_basis.U, source.cc_uncertainty_basis.U
    )
    assert target.cc_basis_provenance == source.cc_basis_provenance
    assert target.cc_component_slack == {3: 0.25}
    assert target.dg_unc_ci_factor == 2.5
    assert target.thermo_db_conditions == {"rmse_inf_kj": 1.0e5}


def test_a_model_that_never_had_a_basis_records_that_it_never_had_one() -> None:
    """``basis_present`` is written separately so a reader can tell "no basis"
    from "lost the basis"."""
    blob = _model_with_state(None).cc_state_to_dict()
    assert blob["basis_present"] is False
    assert blob["basis"] is None

    target = ThermoModel(id_or_model="target")
    target.load_cc_state_from_dict(blob)
    assert target.cc_uncertainty_basis is None
    assert target.cc_basis_provenance == {"cc_params_md5": "deadbeef", "dim": 794}


def test_no_block_at_all_leaves_the_model_untouched() -> None:
    """Model JSONs written before 2026-08-11 carry no block and must still load."""
    target = ThermoModel(id_or_model="target")
    target.load_cc_state_from_dict(None)
    assert target.cc_uncertainty_basis is None
    assert target.cc_basis_provenance is None


def test_a_recorded_basis_that_cannot_be_restored_refuses() -> None:
    blob = _model_with_state(_hand_made_factorized_basis()).cc_state_to_dict()
    blob["basis"]["factorization"]["coord_rows"] = [{"i": [], "v": []}]

    target = ThermoModel(id_or_model="target")
    with pytest.raises(ThermodynamicDataError) as excinfo:
        target.load_cc_state_from_dict(blob)
    assert "cannot be restored" in str(excinfo.value)


def test_a_future_schema_version_that_records_a_basis_refuses() -> None:
    blob = _model_with_state(_hand_made_factorized_basis()).cc_state_to_dict()
    blob["schema_version"] = CC_STATE_SCHEMA_VERSION + 1

    with pytest.raises(ThermodynamicDataError, match="schema_version"):
        ThermoModel(id_or_model="target").load_cc_state_from_dict(blob)


def test_a_future_schema_version_with_no_basis_is_a_warning_not_a_refusal(
    caplog,
) -> None:
    """Nothing is lost, so nothing is refused."""
    blob = _model_with_state(None).cc_state_to_dict()
    blob["schema_version"] = CC_STATE_SCHEMA_VERSION + 1

    target = ThermoModel(id_or_model="target")
    target.load_cc_state_from_dict(blob)
    assert target.cc_uncertainty_basis is None
    assert "schema_version" in caplog.text


# ------------------------------------------------------- through a real file


@pytest.fixture(scope="module")
def prepared_core_model() -> ThermoModel:
    """``e_coli_core`` with the correlated path actually running."""
    from stoika.model_setup.thermo_setup import (
        ThermoSetupConfig,
        setup_thermo_model,
    )

    result = setup_thermo_model(
        load_core_model(),
        ThermoSetupConfig(
            thermo_data_filepath=CORE_THERMO_DB_JSON,
            compartment_data_filepath=ECOLI_COMPARTMENTS_JSON,
            lexicon_filepath=CORE_LEXICON if CORE_LEXICON.is_file() else None,
        ),
        model_name_suffix="cc_round_trip",
    )
    model = result.thermo_model
    model.prepare_thermo_data(assume_input_dgf_units=model.thermo_db_units)
    if model.cc_uncertainty_basis is None:
        pytest.skip("the correlated path did not run on this thermo database")
    return model


def _shape(problem) -> tuple[int, int]:
    return len(problem.variables), len(problem.constraints)


def _count(items, prefix: str) -> int:
    return sum(1 for item in items if item.name.startswith(prefix))


def _fingerprint(problem) -> tuple[dict[str, Any], dict[str, Any]]:
    variables = {v.name: (v.lb, v.ub, v.type) for v in problem.variables}
    constraints = {
        c.name: (tuple(sorted(c.expression.items())), c.lb, c.ub)
        for c in problem.constraints
    }
    return variables, constraints


@requires_core_thermo_db
@pytest.mark.parametrize("relaxed", [False, True])
def test_a_reloaded_model_rebuilds_the_identical_milp(
    prepared_core_model: ThermoModel, tmp_path: Path, monkeypatch, relaxed: bool
) -> None:
    """**The deliverable.** Save, reload, rebuild -- same shape, same
    ``CC_DGSTD`` row count, same coefficients.

    Asserted on the BUILT problem, never on the prepared model:
    ``build_tfba_problem`` re-runs ``prepare_thermo_data`` whenever
    ``_thermo_problem_dirty`` is set, so a model that looks right can still
    produce a different matrix.

    The ``relaxed`` arm is what step 3 actually resumes from: a non-default
    bracket and a widened shared block. It is also the only arm that reaches
    ``_cc_box_widening`` -> ``u_row``, which is where the entry ordering of the
    sparse rows starts to matter.
    """
    if relaxed:
        monkeypatch.setattr(prepared_core_model, "dg_unc_ci_factor", 2.5)
        monkeypatch.setattr(
            prepared_core_model,
            "cc_component_slack",
            {0: 0.4, 7: 1.25, prepared_core_model.cc_uncertainty_basis.k - 1: 0.05},
        )

    builder = ProblemBuilder()
    fresh = builder.build_tfba_problem(prepared_core_model)

    path = tmp_path / "core_with_basis.json"
    save_json_model(prepared_core_model, path)
    resumed_model = load_model_from_json(str(path))
    resumed = builder.build_tfba_problem(resumed_model)

    assert _shape(resumed) == _shape(fresh)

    # The block itself, named row by row and column by column: this is what
    # went missing, so counting it is not redundant with the shape assertion.
    for prefix in (CC_Z_PREFIX, CC_G_PREFIX, CC_W_PREFIX):
        assert _count(resumed.variables, prefix) == _count(fresh.variables, prefix)
    assert _count(fresh.variables, CC_Z_PREFIX) > 0
    for prefix in (CC_COUPLING_PREFIX, CC_COORD_PREFIX):
        assert _count(resumed.constraints, prefix) == _count(
            fresh.constraints, prefix
        )
    assert _count(fresh.constraints, CC_COUPLING_PREFIX) > 0

    fresh_vars, fresh_rows = _fingerprint(fresh)
    resumed_vars, resumed_rows = _fingerprint(resumed)
    assert resumed_vars == fresh_vars
    assert resumed_rows == fresh_rows


@requires_core_thermo_db
def test_an_old_format_file_with_no_cc_state_block_still_loads(
    prepared_core_model: ThermoModel, tmp_path: Path, caplog
) -> None:
    """Every model JSON on disk before 2026-08-11 is this file.

    It cannot be refused -- nothing in it says whether it once had a basis. It
    is graded instead: a stored ``cc_compound_vector`` is the signature of the
    checkpoints that lost one, and that gets a WARNING naming what is gone.
    """
    path = tmp_path / "old_format.json"
    save_json_model(prepared_core_model, path)
    data = json.loads(path.read_text())
    assert CC_STATE_KEY in data
    del data[CC_STATE_KEY]
    path.write_text(json.dumps(data))

    with caplog.at_level(logging.WARNING):
        model = load_model_from_json(str(path))

    assert model.cc_uncertainty_basis is None
    assert model._thermo_data_loaded is True  # unchanged: the file has thermo
    assert model._thermo_problem_dirty is False
    # Assert on the CONSEQUENCE, not on the wording. This previously matched the
    # literal "no 'cc_state' block", which was the old message's way of saying
    # the file predated serialisation -- but that phrasing only ever applied to
    # the absent-block branch. The grading now also runs when the block is
    # PRESENT and records no basis, because one save/load cycle turns "predates
    # the block" into "asserts it never had one" (see
    # ThermoModel._grade_absent_cc_basis), and a message tied to one branch
    # could not cover both. What must hold on either path is that the load says
    # a basis is missing and says the vectors are still there.
    assert "restores NO shared" in caplog.text
    assert "Component-Contribution vector" in caplog.text
    assert "predates correlated-uncertainty serialisation" in caplog.text
    assert "CC_DGSTD" in caplog.text


def test_a_file_with_no_block_and_no_vectors_is_not_warned_about(caplog) -> None:
    """A model that never went near Component Contribution is not a loss."""
    model = ThermoModel(id_or_model="plain")
    with caplog.at_level(logging.WARNING):
        model.load_cc_state_from_dict(None)
    assert caplog.text == ""


@requires_core_thermo_db
def test_a_stripped_file_does_not_come_back_reporting_a_clean_thermo_state(
    prepared_core_model: ThermoModel, tmp_path: Path
) -> None:
    """The heart of it: "load succeeds, block missing, flags say clean" must be
    unreachable.

    The refusal is what the two checkpoint-resume sites of another workflow want -- both wrap
    the load in ``except Exception`` and recompute the step. Leaving the model
    dirty instead would send it into ``build_tfba_problem``'s re-prepare, which
    on a reloaded model runs against an empty ``_metabolite_thermo`` and was
    measured to produce a *smaller* problem with the basis still ``None``.
    """
    path = tmp_path / "stripped.json"
    save_json_model(prepared_core_model, path)
    data = json.loads(path.read_text())
    # The file still says a basis was there; the payload is gone.
    data[CC_STATE_KEY]["basis"] = None
    path.write_text(json.dumps(data))

    with pytest.raises(ThermodynamicDataError) as excinfo:
        load_model_from_json(str(path))
    message = str(excinfo.value)
    assert "cannot be restored" in message
    assert "CC_DGSTD" in message


@requires_core_thermo_db
def test_the_saved_file_carries_the_provenance_the_correlated_gate_reads(
    prepared_core_model: ThermoModel, tmp_path: Path
) -> None:
    """The second break. ``cc_basis_provenance`` comes from the thermo database
    file, which a reloaded model never re-reads, so
    ``_correlated_path_enabled`` short-circuited to ``False`` on every resumed
    model no matter what else was restored."""
    assert prepared_core_model.cc_basis_provenance

    path = tmp_path / "with_provenance.json"
    save_json_model(prepared_core_model, path)
    model = load_model_from_json(str(path))

    assert model.cc_basis_provenance == prepared_core_model.cc_basis_provenance
    assert model._correlated_path_enabled() is True
