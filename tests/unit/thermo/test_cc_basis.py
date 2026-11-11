"""Unit tests for ``stoika.thermo.cc_basis`` — the correlated-uncertainty data layer.

The sparse-encoding, provenance-checking and rank-reduction machinery is tested
against a synthetic basis so it runs without the 68 MB ``cc_params.npz``. The
handful of tests that need the real basis are skipped when the eQuilibrator
parameter cache is not present.
"""

from __future__ import annotations

import numpy as np
import pytest

from stoika.thermo import cc_basis as CB


def _synthetic_basis(dim: int = 6, n_fin: int = 4, n_inf: int = 2) -> CB.CCBasis:
    rng = np.random.default_rng(0)
    return CB.CCBasis(
        L_c=rng.normal(size=(n_fin, dim)),
        L_inf=rng.normal(size=(n_inf, dim)),
        n_c=dim - 2,
        n_g=2,
        rmse_rc=2.5,
        rmse_gc=6.0,
        params_md5="deadbeef",
    )


def _real_basis_available() -> bool:
    try:
        CB.load_cc_basis()
    except Exception:  # noqa: BLE001
        return False
    return True


needs_real_basis = pytest.mark.skipif(
    not _real_basis_available(),
    reason="eQuilibrator cc_params.npz not present in ~/.cache/equilibrator",
)


# --- sparse encoding ---------------------------------------------------------


def test_encode_sparse_vector_keeps_only_nonzeros() -> None:
    dense = np.zeros(794)
    dense[3] = 1.0
    dense[700] = -2.5
    dense[10] = 1e-15  # below SPARSE_TOL: floating-point debris, not a coordinate

    sparse = CB.encode_sparse_vector(dense)

    assert sparse == {"i": [3, 700], "v": [1.0, -2.5]}


def test_encode_decode_round_trip() -> None:
    dense = np.zeros(20)
    dense[[2, 7, 19]] = [1.0, 3.0, -4.0]

    back = CB.decode_sparse_vector(CB.encode_sparse_vector(dense), 20)

    assert np.array_equal(back, dense)


def test_decode_rejects_an_out_of_range_index() -> None:
    """A vector written against a wider basis must not be silently truncated."""
    with pytest.raises(CB.IncompatibleCCBasisError):
        CB.decode_sparse_vector({"i": [999], "v": [1.0]}, 20)


def test_accumulate_sparse_sums_with_coefficients() -> None:
    target: dict[int, float] = {}
    CB.accumulate_sparse(target, {"i": [1, 4], "v": [1.0, 2.0]}, -1.0)
    CB.accumulate_sparse(target, {"i": [4, 5], "v": [2.0, 1.0]}, 1.0)

    assert target == {1: -1.0, 4: 0.0, 5: 1.0}


# --- provenance --------------------------------------------------------------


def test_check_basis_compatibility_rejects_a_missing_block() -> None:
    with pytest.raises(CB.IncompatibleCCBasisError):
        CB.check_basis_compatibility(None)


@needs_real_basis
def test_check_basis_compatibility_accepts_the_installed_basis() -> None:
    CB.check_basis_compatibility(CB.basis_provenance())


@needs_real_basis
@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("cc_params_md5", "0" * 32),
        ("n_c", 999),
        ("dim", 999),
        ("l_c_shape", [1, 2]),
        ("schema_version", 999),
    ],
)
def test_check_basis_compatibility_rejects_each_mismatch(key: str, value: object) -> None:
    prov = dict(CB.basis_provenance())
    prov[key] = value
    with pytest.raises(CB.IncompatibleCCBasisError):
        CB.check_basis_compatibility(prov)


# --- the correlated sigma ----------------------------------------------------


def test_correlated_sigma_of_a_cancelling_loop_is_zero() -> None:
    """The whole point: x_r summing to zero means sigma is zero, exactly.

    Under the independent-error rule the same pair of reactions keeps two full
    error bars and their difference can be driven to a non-zero Gibbs energy.
    """
    basis = _synthetic_basis()
    forward = {0: 1.0, 3: -2.0}
    reverse = {0: -1.0, 3: 2.0}
    loop = dict(forward)
    CB.accumulate_sparse(loop, {"i": list(reverse), "v": list(reverse.values())}, 1.0)

    raw, _ = CB.correlated_sigma(loop, sigma_floor_kj=0.0, basis=basis)

    assert raw == pytest.approx(0.0, abs=1e-12)
    # ... while each leg on its own is not zero.
    fwd_raw, _ = CB.correlated_sigma(forward, sigma_floor_kj=0.0, basis=basis)
    assert fwd_raw > 1.0


def test_sigma_floor_is_applied_and_configurable() -> None:
    basis = _synthetic_basis()
    empty: dict[int, float] = {}

    raw, floored = CB.correlated_sigma(empty, sigma_floor_kj=2.9, basis=basis)
    assert raw == pytest.approx(0.0)
    assert floored == pytest.approx(2.9)

    raw, floored = CB.correlated_sigma(empty, sigma_floor_kj=0.0, basis=basis)
    assert floored == pytest.approx(0.0)


def test_sigma_floor_never_lowers_a_larger_sigma() -> None:
    basis = _synthetic_basis()
    x = {0: 100.0}

    raw, floored = CB.correlated_sigma(x, sigma_floor_kj=2.9, basis=basis)

    assert floored == pytest.approx(raw)
    assert raw > 2.9


def test_rmse_inf_scales_only_the_out_of_span_part() -> None:
    basis = _synthetic_basis()
    x = {0: 1.0}

    lo, _ = CB.correlated_sigma(x, rmse_inf_kj=1.0, sigma_floor_kj=0.0, basis=basis)
    hi, _ = CB.correlated_sigma(x, rmse_inf_kj=1e5, sigma_floor_kj=0.0, basis=basis)

    assert hi > lo * 1e3


def test_sigma_components_rejects_an_out_of_basis_index() -> None:
    basis = _synthetic_basis()
    with pytest.raises(CB.IncompatibleCCBasisError):
        CB.sigma_components({999: 1.0}, basis=basis)


def test_default_sigma_floor_is_zero() -> None:
    """The flat per-reaction floor is off by default.

    An independent per-reaction residual is the same modelling error as the
    independent DGSTD boxes: it lets a closed loop manufacture
    ``2·k·Σ|n_j|·floor`` kJ/mol. The shared, species-keyed transform block
    replaces it. See ``thermo/cc_basis.py``.
    """
    assert CB.default_sigma_floor_kj() == 0.0


@needs_real_basis
def test_rmse_rc_floor_is_still_available_and_matches_the_basis() -> None:
    """Phase 1's floor is retained as an explicit opt-in, and still tracks the basis."""
    assert CB.rmse_rc_floor_kj() == pytest.approx(CB.load_cc_basis().rmse_rc, abs=0.0)
    assert CB.rmse_rc_floor_kj() == pytest.approx(CB.RMSE_RC_REFERENCE_KJ)


# --- the shared block --------------------------------------------------------


def _many_reactions(n: int = 12) -> dict[str, dict[int, float]]:
    """Enough reactions over few coordinates that factoring is the cheaper form.

    The factorisation pays one auxiliary column per *coordinate* and is repaid
    once per *reaction*, so a three-reaction toy is the one shape where writing
    ``U`` out flat wins. Real models sit far the other side of that line —
    iML1515 has 1741 reactions over 370 coordinates.
    """
    rng = np.random.default_rng(1)
    out: dict[str, dict[int, float]] = {}
    for i in range(n):
        cols = rng.choice(4, size=2, replace=False)
        out[f"R{i}"] = {int(c): float(v) for c, v in zip(cols, (1.0, -1.0))}
    return out


def test_the_shared_block_is_carried_in_coordinate_space() -> None:
    """The block factors through the coordinates, not through a rotation of the rows.

    ``k`` is deliberately no longer bounded by the reaction count. The rotated
    form bought 2.9x in columns and paid for it in nonzeros — 92 % of iML1515's
    constraint matrix — because the rank-revealing QR densifies every row. Here
    ``W`` is one small triangular factor over the coordinates the model touches
    and each reaction contributes only its own ``x_r``.
    """
    basis = _synthetic_basis(dim=6, n_fin=4, n_inf=2)
    x_by_rxn = _many_reactions()

    out = CB.build_reaction_uncertainty_basis(
        x_by_rxn, sigma_floor_kj=0.0, basis=basis,
        require_rank_below_reaction_count=False,
    )

    assert out.n_naive == 6  # every stacked row has support
    assert out.n_naive_l_c == 4

    f = out.factorization
    assert f is not None
    assert f.coord_ids == [0, 1, 2, 3]
    # one shared component per coordinate direction, plus the out-of-span
    # directions kept in their own natural basis
    assert f.n_coord_directions + len(f.direct_columns) == out.k
    assert f.n_inf_columns == 2
    # each reaction's row holds only the coordinates that reaction has
    assert f.coord_rows == [x_by_rxn[r] for r in out.reaction_ids]
    assert f.n_encoding_nonzeros() < out.n_flat_nonzeros()


def test_the_factored_and_flat_forms_are_the_same_matrix() -> None:
    basis = _synthetic_basis(dim=6, n_fin=4, n_inf=2)
    x_by_rxn = _many_reactions()

    out = CB.build_reaction_uncertainty_basis(
        x_by_rxn, sigma_floor_kj=0.0, basis=basis,
        require_rank_below_reaction_count=False,
    )

    assert np.allclose(out.factorization.dense_u(), out.U, atol=0.0)
    for row in range(out.n_reactions):
        sparse = out.factorization.u_row(row)
        dense = np.zeros(out.k)
        for k, v in sparse.items():
            dense[k] = v
        assert np.allclose(dense, out.U[row], atol=1e-12)


def test_a_column_that_moves_no_reaction_is_dropped_whole() -> None:
    """Column-wise, never coefficient-wise — that is what keeps loops closed.

    Zeroing entries of a rotated ``U`` leaves the column in place with its
    couplings broken and lets a cycle manufacture driving force. Dropping the
    whole column removes a degree of freedom, so every remaining block still
    cancels around every loop.
    """
    real = _synthetic_basis(dim=6, n_fin=4, n_inf=2)
    basis = CB.CCBasis(
        L_c=real.L_c, L_inf=np.zeros((2, 6)),
        n_c=real.n_c, n_g=real.n_g, rmse_rc=1.0, rmse_gc=1.0, params_md5="test",
    )
    x_by_rxn = _many_reactions()

    out = CB.build_reaction_uncertainty_basis(
        x_by_rxn, sigma_floor_kj=0.0, basis=basis,
        require_rank_below_reaction_count=False,
    )

    # L_inf is identically zero, so both out-of-span columns are dropped.
    assert out.factorization.n_inf_columns == 0
    assert out.n_null_columns_dropped == 2
    assert out.max_dropped_column_kj == 0.0
    # ...and dropping them left every reaction's sigma exactly where it was.
    reference = np.array(
        [
            np.linalg.norm(basis.L_c @ CB.decode_sparse_vector(
                {"i": list(x_by_rxn[r]), "v": list(x_by_rxn[r].values())}, 6))
            for r in out.reaction_ids
        ]
    )
    assert np.allclose(out.sigma, reference, atol=1e-12)


def test_rank_reduced_basis_reproduces_the_covariance() -> None:
    basis = _synthetic_basis(dim=6, n_fin=4, n_inf=2)
    x_by_rxn = {"R1": {0: 1.0}, "R2": {1: 1.0}, "R3": {2: 1.0, 3: -1.0}, "R4": {0: 2.0}}

    out = CB.build_reaction_uncertainty_basis(
        x_by_rxn, rmse_inf_kj=3.0, sigma_floor_kj=0.0, basis=basis,
        require_rank_below_reaction_count=False,
    )

    sigma_matrix = np.vstack(
        [CB.sigma_components(x_by_rxn[r], rmse_inf_kj=3.0, basis=basis)
         for r in out.reaction_ids]
    )
    assert np.allclose(out.U @ out.U.T, sigma_matrix @ sigma_matrix.T, atol=1e-9)


def test_floor_enters_as_an_independent_diagonal_block() -> None:
    """The floor is uncorrelated across reactions, so it adds no shared rank."""
    basis = _synthetic_basis(dim=6, n_fin=4, n_inf=2)
    x_by_rxn = {"R1": {0: 1.0}, "R2": {}, "R3": {2: 1.0}}

    unfloored = CB.build_reaction_uncertainty_basis(
        x_by_rxn, sigma_floor_kj=0.0, basis=basis,
        require_rank_below_reaction_count=False,
    )
    floored = CB.build_reaction_uncertainty_basis(
        x_by_rxn, sigma_floor_kj=50.0, basis=basis,
        require_rank_below_reaction_count=False,
    )

    assert floored.k == unfloored.k
    assert np.allclose(floored.U, unfloored.U)
    # R2 has no Component-Contribution support at all, so the whole 50 is slack.
    i = floored.reaction_ids.index("R2")
    assert floored.floor_slack[i] == pytest.approx(50.0)
    assert np.allclose(floored.sigma, np.maximum(unfloored.sigma_raw, 50.0))


def test_compression_assertion_fires_when_the_block_compresses_nothing() -> None:
    """The gate moved from rank to nonzeros, because that is what the block costs.

    ``L_c`` is the identity here, so the Component-Contribution directions
    already *are* the coordinates: there is nothing for ``W`` to fold together
    and the factored form only adds an auxiliary column per coordinate.
    """
    basis = CB.CCBasis(
        L_c=np.eye(3), L_inf=np.zeros((1, 3)),
        n_c=3, n_g=0, rmse_rc=1.0, rmse_gc=1.0, params_md5="test",
    )
    x_by_rxn = {"R1": {0: 1.0}, "R2": {1: 1.0}, "R3": {2: 1.0}}

    with pytest.raises(AssertionError, match="compressed nothing"):
        CB.build_reaction_uncertainty_basis(x_by_rxn, sigma_floor_kj=0.0, basis=basis)


def test_the_flat_form_is_used_when_the_factored_one_is_bigger() -> None:
    """A safety valve, not a policy: never pay more for the factorisation.

    The MILP layer falls back to writing ``U`` out row by row, which still
    closes the loop law — it is the same matrix — so a model too small to
    benefit loses nothing but the sparsity.
    """
    basis = CB.CCBasis(
        L_c=np.eye(3), L_inf=np.zeros((1, 3)),
        n_c=3, n_g=0, rmse_rc=1.0, rmse_gc=1.0, params_md5="test",
    )
    x_by_rxn = {"R1": {0: 1.0}, "R2": {1: 1.0}, "R3": {2: 1.0}}

    out = CB.build_reaction_uncertainty_basis(
        x_by_rxn, sigma_floor_kj=0.0, basis=basis,
        require_rank_below_reaction_count=False,
    )

    assert out.factorization is None
    assert out.summary()["encoding"] == "flat"
    assert np.allclose(out.sigma, [1.0, 1.0, 1.0])
