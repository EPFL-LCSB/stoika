# src/stoika/thermo/cc_basis.py
"""Component-Contribution basis: correlated ΔG′° uncertainty, data layer.

Why this module exists
----------------------
eQuilibrator's Component Contribution (CC) predicts a compound's standard
formation energy as a **linear image of one shared parameter vector**::

    mu_i      = mu  @ x_i
    sigma_i   = L_c @ x_i        (finite-covariance directions)
    sigma_i^∞ = L_inf @ x_i      (directions CC does not span)

(``component_contribution/preprocessor.py::get_compound_prediction``.)
``x_i`` lives in a fixed ``Nc + Ng`` dimensional space: the first ``Nc``
coordinates are reactant-contribution indicators (one per training compound),
the remaining ``Ng`` are group counts.

Because ``mu`` and ``sigma`` are linear in ``x``, a reaction's coefficients
compose exactly::

    x_r = Σ_i n_i x_i        (protons excluded — see below)
    sigma_r = || [ L_c x_r ; rmse_inf · L_inf x_r ] ||

The historic STRATA path instead L2-normed each compound's sigma vector into a
single scalar and then combined reactions by quadrature,
``sqrt(Σ (n_i σ_i)²)``. That treats every metabolite's error as independent.
It is not: the errors are linear images of one 794-dimensional vector, so
contributions **cancel** whenever ``x_r`` cancels. Under quadrature they never
can, which lets the MILP layer manufacture Gibbs energy around closed loops
(measured at 126.05 kJ/mol on ``e_coli_core``'s SUCDi + FRD7 futile pair, where
the correlated treatment gives 0 exactly).

Protons
-------
``x_H+`` is 0 by construction. eQuilibrator itself accumulates reactions over
``reaction.items(protons=False)``, and the transformed formation energy of H⁺
is 0 by convention rather than by measurement, so it carries no error bar.
See the M4 fix (commit ``d395853c``).

What is stored on disk, and what is rebuilt
-------------------------------------------
``x`` is stored per metabolite in the thermo-data JSON (sparse: median 4
nonzeros on iML1515, max 27, against a dense length of 794). ``L_c``,
``L_inf`` and ``mu`` are **not** stored: they are model-independent, they
rebuild bitwise identically from ``~/.cache/equilibrator/cc_params.npz``, and
they do not depend on ``rmse_inf``. The JSON instead carries a provenance
block (``cc_basis``) so a loader can prove that the ``x`` it is about to
interpret was written against the same basis.

Three column blocks, not one
---------------------------
A reaction's uncertainty row is the concatenation of three blocks, each of
which is a linear image of the stoichiometric matrix and therefore cancels
around a closed loop:

``L_c x_r``
    Component Contribution's finite-covariance directions.

``rmse_inf · L_inf x_r`` **and** ``rmse_inf · residual_r``
    The out-of-span directions. The residual block is eQuilibrator's own
    (``predict.py::combine_uncertainties`` stacks ``RMSE_inf · sigma_res``):
    one shared column per compound Component Contribution cannot represent at
    all, holding that compound's stoichiometric coefficient. It is what lets an
    unknown moiety cancel when it appears on both sides of a reaction. Measured
    on iML1515 / M9: 487 metabolites have no Component-Contribution vector and
    collapse to 330 residual columns, and the block moves 304 reactions from
    "no thermodynamic constraint at all" to fully determined. (Another 104 join
    them because the correlated σ falls below ``MAX_THERMO_UNC`` where the
    quadrature one did not: 1333 constrained reactions become 1741, none lost.)

``transform_r``
    The residual uncertainty of the Legendre / Debye-Hückel transform, one
    shared column per (species, protonation step). See
    :mod:`stoika.thermo.transform_uncertainty`.

Why the σ floor moved
---------------------
Phase 1 floored every reaction's σ at ``RMSE_rc`` = 2.932 kJ/mol through an
*independent, per-reaction* residual (:attr:`ReactionUncertaintyBasis.floor_slack`).
That floor is the same modelling error as the independent ±1.96σ boxes it was
built to replace, one level down: it lets each reaction's floor term move on
its own, so a closed loop can still manufacture ``2 · k · Σ_j |n_j| · floor``
of driving force. It also bound on 1009 of the 1741 iML1515 reactions that end
up constrained (58 %) and 52 of 75 on ``e_coli_core`` (69 %), making
well-characterised reactions *wider* than the scalar path they replaced.

What the floor stood in for — stereochemistry and the transform — are
properties of a **species**, not of a reaction: an error in Δ_f G'° of
ru5p-D is one number wherever ru5p-D appears. So it belongs in a shared block
keyed by species, which is what the ``transform_r`` block above is. The default
floor is therefore 0 (:data:`DEFAULT_SIGMA_FLOOR_KJ`); ``RMSE_rc`` remains
available through :func:`rmse_rc_floor_kj` for anyone who wants the phase-1
behaviour back, and it is still reported so the choice stays visible.

With the floor at 0 and the transform block in place, the correlated σ is
*narrower* than the scalar quadrature one on 90 % of the reactions both paths
can do (median ratio 0.221 on iML1515), and wider on 132 of 1332. The 429
reactions that come out at exactly 0 are all transport: the chemistry cancels
across the membrane and what is left — the membrane-potential term — is not in
the uncertainty model at all. That is a real gap, not a tight bound; see
``analysis/relaxation.py``'s note on unrelaxable reactions.

Coordinate space, not rotated space
-----------------------------------
The square root ``U`` above is what the MILP layer used to write out row by row,
and that is what made the coupling block unaffordable: the rank-revealing QR
compresses 2726 naive columns to 914 on iML1515, but it rotates every row
**dense**, so the block arrived at 683 568 of the problem's 740 462 constraint
nonzeros — 92 % — and cost 63x the per-reaction solve time (31.6 s against the
scalar path's 0.50 s, iML1515 / M9, 8 threads, two FVA plus two forced-flux
solves). Rank compression was 2.9x; the compression that matters is sparsity.

So the shared block is carried in **coordinate space** instead
(:class:`SharedBlockFactorization`). The same linear map, factored differently::

    Δ_r G'°_j = μ_j + Σ_c x_r,j[c] · g_c + Σ_d direct_j[d] · z_d
    g_c       = Σ_k W[c,k] · z_k

``x_r,j`` is the reaction's own Component-Contribution coordinate vector — the
thing already stored per metabolite, median 4 nonzeros — and ``W`` is a square
root of ``L_c[:,coords]ᵀ L_c[:,coords]`` over the 370 coordinates the model
actually touches, upper-triangular from the same ``qr_rank_deficient`` helper, so
it holds ~p²/2 entries rather than ``n_reactions · k``. Everything that is
already a one-hot column — the out-of-span (``L_inf``) directions, the residual
block, the transform block — stays in its own natural basis and enters the
coupling row directly, sparse. On iML1515 that is 78 899 nonzeros in place of
683 568, and 135 793 constraint nonzeros in the whole problem in place of
740 462 — 4.6x off the per-reaction solve time, 31.6 s to 6.9 s. The remaining
13.7x over the scalar path is the price of the coupling itself, not of how it is
written.

Two properties survive exactly, and they are the two that matter:

*Covariance.* ``U Uᵀ`` is unchanged, so every reaction's σ and every ``DGSTD``
bracket are the same numbers to ~1e-13 kJ/mol.

*The loop law.* Around a closed loop ``Σ_j n_j x_r,j = 0`` and
``Σ_j n_j direct_j = 0`` — both are linear images of the stoichiometry — so the
loop sum collapses to ``Σ_j n_j μ_j`` whatever ``g`` and ``z`` are. It is the
same argument as before, applied one factorisation earlier.

What does *not* survive is the ℓ∞ box itself. ``|z_k| ≤ ci`` in the pivoted-QR
basis and ``|z_k| ≤ ci`` in the coordinate basis are two different outer
approximations of the same ellipsoid, and neither is the model: the QR basis is
whatever column pivoting happened to produce. Measured on ``e_coli_core``, the
two agree exactly on every single-reaction projection (≤1.6e-6 kJ/mol, LP
tolerance) and on every loop direction (both exactly the central sum), and differ
by a median 0.2 % / worst 7 % on random joint directions, always in the direction
of the coordinate basis being the looser of the two. See
``CC_NULL_COLUMN_TOL_KJ`` for the one place a column is deliberately discarded.

Why ``L_inf`` is not folded into ``W``
-------------------------------------
It could be, and the arithmetic is identical. It is not, because ``rmse_inf`` is
10⁵: folding it in gives the ``g_c`` columns a reach of ±1.96e5 kJ/mol that then
has to cancel back down to a Δ_r G'° of order 10. That cancellation is exact in
real arithmetic — a reaction inside Component Contribution's span has
``L_inf x_r = 0`` identically, and one outside it is dropped upstream by
``MAX_THERMO_UNC`` — but asking a simplex basis to reproduce it in the matrix
turns the loop law into a numerical accident. Kept in its natural basis the
cancellation instead happens once, in double precision, when the coefficient is
computed: measured on iML1515 the largest surviving ``rmse_inf·(L_inf x_r)`` is
4.7e-10 kJ/mol, i.e. zero on any scale this model uses, and ``max|W|`` is 12.2
rather than 1e5.

Known issue, deliberately NOT addressed here
--------------------------------------------
``core/thermo_model.py``'s drop rule (σ > ``MAX_THERMO_UNC`` = 10³ kJ/mol AND
the ±1.96σ bracket straddles zero) has its 10³ threshold tuned against the
inflated *scalar quadrature* σ. It now runs against the correlated σ, which is
the honest magnitude, but the threshold itself has not been recalibrated.
"""

from __future__ import annotations

from dataclasses import dataclass
import functools
import logging
from typing import Any

logger = logging.getLogger(__name__)
logger.addHandler(logging.NullHandler())


#: Schema version for the ``cc_basis`` provenance block and the per-metabolite
#: ``cc_compound_vector`` / ``cc_vector_status`` fields. Bump when the meaning
#: of either changes.
CC_VECTOR_SCHEMA_VERSION: int = 1

#: Schema version for the ``cc_state`` block a *model* JSON carries — the
#: serialised :class:`ReactionUncertaintyBasis` plus the model-level settings
#: that decide whether the correlated path runs at all. Independent of
#: :data:`CC_VECTOR_SCHEMA_VERSION`, which versions the *thermo-database*
#: format. Bump when the meaning of any field below changes.
CC_STATE_SCHEMA_VERSION: int = 1

#: eQuilibrator's default kJ/mol weight on the out-of-span (``L_inf``)
#: directions. Every curation build of a separate analysis used ``--rmse-inf 1e5``, which is
#: also ``Preprocessor.DEFAULT_RMSE_INF``.
DEFAULT_RMSE_INF_KJ: float = 1.0e5

#: Component Contribution's own reactant-contribution RMSE, ``RMSE_rc`` =
#: ``sqrt(params.MSE.at["rc", "MSE"])``, 2.9318707535840454 kJ/mol under the
#: shipped ``cc_params.npz`` (md5 ``d20c72a4…``). Phase 1 used this as a
#: per-reaction σ floor; it is no longer the default (see the module docstring),
#: but it is kept as the documented reference value so a basis swap is visible
#: and so :func:`rmse_rc_floor_kj` can restore the old behaviour on request.
RMSE_RC_REFERENCE_KJ: float = 2.9318707535840454

#: **The default floor on a reaction's correlated σ, in kJ/mol: none.**
#:
#: The floor stood in for what Component Contribution cannot see —
#: stereochemistry and the Legendre transform. Both are properties of a
#: species, so both are now carried by the shared transform block rather than
#: by an independent per-reaction residual that would let closed loops
#: manufacture ``2 · k · Σ_j |n_j| · floor`` kJ/mol of driving force. Set a
#: non-zero floor explicitly to get an independent residual back.
DEFAULT_SIGMA_FLOOR_KJ: float = 0.0

#: Tolerance below which a coordinate of ``x`` is treated as structurally zero.
#: ``x`` holds integer group counts and unit indicators, so anything smaller is
#: floating-point debris from an accumulation.
SPARSE_TOL: float = 1e-12

#: A shared column is dropped when it cannot move **any** reaction's Δ_r G'° by
#: this much (kJ/mol). This is a column test, not a coefficient test, and the
#: distinction is the whole point: thresholding entries of a rotated ``U`` leaves
#: the column in place with its couplings broken, which lets a closed loop
#: manufacture driving force (measured at up to 1.4 kJ/mol). Dropping a whole
#: column removes a degree of freedom instead — the remaining blocks still cancel
#: around every loop, exactly, and the only effect is that the ``DGSTD``
#: zonotope shrinks by at most ``ci · Σ_dropped |coefficient|``.
#:
#: What it removes in practice is the out-of-span block. ``L_inf x_r`` is
#: identically zero for every reaction Component Contribution can represent, and
#: a reaction it cannot represent is dropped upstream by ``MAX_THERMO_UNC``; the
#: values that survive to here are the floating-point residue of that identity,
#: largest 4.7e-10 kJ/mol on iML1515 (79 columns, 55 671 nonzeros of noise). At
#: 1e-9 the induced change in any σ is ~1e-17 kJ/mol — below double precision —
#: and a genuine out-of-span contribution, which would be ``rmse_inf``-scale, is
#: kept in full.
CC_NULL_COLUMN_TOL_KJ: float = 1e-9


# --- vector status vocabulary -------------------------------------------------
#: ``x`` was obtained and is stored.
VECTOR_OK = "ok"
#: The compound resolved, but ``Preprocessor.get_compound_vector`` returned
#: ``None``: it is neither in the CC training set nor group-decomposable, so CC
#: has no representation for it at all. This is the same condition that makes
#: ``standard_dg_formation`` return ``mu = None``.
VECTOR_UNDECOMPOSABLE = "undecomposable"
#: No eQuilibrator ``Compound`` was resolved for this metabolite, so a vector
#: was never asked for. Distinct from ``undecomposable``: the compound may well
#: be decomposable, we simply never reached it.
VECTOR_NOT_ATTEMPTED = "not_attempted"
#: A vector was asked for but the CC preprocessor could not be reached or
#: returned something that is not a numeric array (a patched/mocked build, or
#: an eQuilibrator API change). Distinct from both cases above.
VECTOR_UNAVAILABLE = "unavailable"

#: Per-reaction accumulation outcomes, reported in ``correlated_details``.
COVERAGE_COMPLETE = "complete"
COVERAGE_INCOMPLETE = "incomplete"
COVERAGE_ABSENT = "absent"


class IncompatibleCCBasisError(RuntimeError):
    """A stored ``x`` was written against a different Component-Contribution basis.

    Interpreting the coordinates of ``x`` against the wrong ``L_c`` / ``L_inf``
    is silently wrong — the arithmetic succeeds and the numbers are meaningless.
    """


class CCStateDecodeError(RuntimeError):
    """A serialised ``cc_state`` block is present but yields no usable basis.

    Distinct from :class:`IncompatibleCCBasisError`: nothing here is being
    interpreted against the installed Component-Contribution parameters, the
    stored numbers are simply not a well-formed basis. Raised rather than
    downgraded because the alternative is a model that reports a complete and
    consistent thermodynamic state while its MILP is missing the whole shared
    uncertainty block.
    """


@dataclass(frozen=True)
class CCBasis:
    """The model-independent half of the Component-Contribution parameters."""

    L_c: Any  # np.ndarray, shape (n_fin, dim)
    L_inf: Any  # np.ndarray, shape (n_inf, dim)
    n_c: int  # Nc — reactant-contribution coordinates
    n_g: int  # Ng — group-contribution coordinates
    rmse_rc: float
    rmse_gc: float
    params_md5: str

    @property
    def dim(self) -> int:
        """Length of a compound vector ``x`` (``Nc + Ng``)."""
        return self.n_c + self.n_g

    def provenance(self) -> dict[str, Any]:
        """The block written into the thermo-data JSON so a loader can verify."""
        return {
            "schema_version": CC_VECTOR_SCHEMA_VERSION,
            "source": "equilibrator component_contribution",
            "cc_params_md5": self.params_md5,
            "cc_params_filename": "cc_params.npz",
            "n_c": self.n_c,
            "n_g": self.n_g,
            "dim": self.dim,
            "l_c_shape": list(self.L_c.shape),
            "l_inf_shape": list(self.L_inf.shape),
            "rmse_rc_kj": self.rmse_rc,
            "rmse_gc_kj": self.rmse_gc,
            "note": (
                "Per-metabolite 'cc_compound_vector' holds the sparse Component "
                "Contribution vector x (NOT L_c·x). L_c / L_inf / mu are "
                "model-independent and are rebuilt at load time from the "
                "cc_params.npz identified above; they are deliberately not "
                "stored here. Verify this block before interpreting any x."
            ),
        }


def _cc_params_md5() -> str:
    from component_contribution import DEFAULT_CC_PARAMS_SETTINGS

    return str(DEFAULT_CC_PARAMS_SETTINGS.md5)


@functools.lru_cache(maxsize=1)
def load_cc_basis() -> CCBasis:
    """Load ``L_c`` / ``L_inf`` and the CC scales, cached process-wide.

    ``L_c`` and ``L_inf`` are built by ``component_contribution.Preprocessor``
    from ``cc_params.npz`` alone and do **not** depend on ``rmse_inf``, so one
    cached instance serves every ``rmse_inf``. Costs ~1 s on first call.
    """
    from component_contribution import CCModelParameters, Preprocessor

    params = CCModelParameters.from_zenodo()
    pre = Preprocessor(params)
    basis = CCBasis(
        L_c=pre.L_c,
        L_inf=pre.L_inf,
        n_c=int(pre.Nc),
        n_g=int(pre.Ng),
        rmse_rc=float(pre.RMSE_rc),
        rmse_gc=float(pre.RMSE_gc),
        params_md5=_cc_params_md5(),
    )
    logger.info(
        "Loaded CC basis: dim=%d (Nc=%d, Ng=%d), L_c%s, L_inf%s, "
        "RMSE_rc=%.6f kJ/mol, cc_params md5=%s",
        basis.dim,
        basis.n_c,
        basis.n_g,
        basis.L_c.shape,
        basis.L_inf.shape,
        basis.rmse_rc,
        basis.params_md5,
    )
    return basis


def basis_provenance() -> dict[str, Any]:
    """Provenance block for the currently-installed CC basis."""
    return load_cc_basis().provenance()


def default_sigma_floor_kj() -> float:
    """The default σ floor. See :data:`DEFAULT_SIGMA_FLOOR_KJ` — it is 0."""
    return DEFAULT_SIGMA_FLOOR_KJ


def rmse_rc_floor_kj() -> float:
    """``RMSE_rc`` of the loaded basis — phase 1's floor. See :data:`RMSE_RC_REFERENCE_KJ`.

    Reads the value off the *loaded* basis rather than trusting the module
    constant, and warns when the two disagree so a parameter-file swap cannot
    move the floor silently.
    """
    floor = load_cc_basis().rmse_rc
    if abs(floor - RMSE_RC_REFERENCE_KJ) > 1e-9:
        logger.warning(
            "CC basis RMSE_rc = %.10f kJ/mol differs from the documented "
            "reference %.10f kJ/mol; the σ floor moves with the basis.",
            floor,
            RMSE_RC_REFERENCE_KJ,
        )
    return floor


def check_basis_compatibility(
    provenance: dict[str, Any] | None, *, strict: bool = True
) -> None:
    """Verify a stored ``cc_basis`` block against the installed basis.

    Parameters
    ----------
    provenance:
        The ``cc_basis`` block read back from a thermo-data JSON. ``None`` (an
        older file with no block) is reported and, under ``strict``, raised.
    strict:
        Raise :class:`IncompatibleCCBasisError` on mismatch. When ``False``,
        log at ERROR and return — for callers that only want the scalar path.
    """
    here = load_cc_basis().provenance()
    if not provenance:
        msg = (
            "thermo data carries no 'cc_basis' provenance block, so its "
            "'cc_compound_vector' entries (if any) cannot be shown to match "
            f"the installed basis (md5 {here['cc_params_md5']}). Rebuild the "
            "thermo JSON."
        )
        if strict:
            raise IncompatibleCCBasisError(msg)
        logger.error(msg)
        return

    mismatches: list[str] = []
    for key in ("cc_params_md5", "n_c", "n_g", "dim", "l_c_shape", "l_inf_shape"):
        stored = provenance.get(key)
        installed = here[key]
        if isinstance(installed, list):
            same = stored is not None and list(stored) == list(installed)
        else:
            same = stored == installed
        if not same:
            mismatches.append(f"{key}: stored {stored!r} vs installed {installed!r}")

    if mismatches:
        msg = (
            "Component-Contribution basis mismatch — the stored compound "
            "vectors were written against a different basis and interpreting "
            "them here would be silently wrong: " + "; ".join(mismatches)
        )
        if strict:
            raise IncompatibleCCBasisError(msg)
        logger.error(msg)
        return

    stored_version = provenance.get("schema_version")
    if stored_version != CC_VECTOR_SCHEMA_VERSION:
        msg = (
            f"cc_basis schema_version {stored_version!r} != "
            f"{CC_VECTOR_SCHEMA_VERSION} (this build)."
        )
        if strict:
            raise IncompatibleCCBasisError(msg)
        logger.error(msg)


# --- sparse encoding ----------------------------------------------------------


def encode_sparse_vector(x: Any) -> dict[str, list[float]]:
    """Encode a dense ``x`` as ``{"i": [indices], "v": [values]}``.

    ``x`` has 1–27 nonzeros against a dense length of 794 on iML1515, so the
    sparse form is ~140x smaller and keeps the thermo JSON readable.
    """
    import numpy as np

    arr = np.asarray(x, dtype=float).ravel()
    idx = np.flatnonzero(np.abs(arr) > SPARSE_TOL)
    return {"i": [int(i) for i in idx], "v": [float(arr[i]) for i in idx]}


def decode_sparse_vector(sparse: dict[str, Any], dim: int) -> Any:
    """Rebuild a dense ``x`` of length ``dim`` from the sparse form."""
    import numpy as np

    out = np.zeros(dim, dtype=float)
    for i, v in zip(sparse["i"], sparse["v"], strict=True):
        idx = int(i)
        if not 0 <= idx < dim:
            msg = (
                f"compound-vector index {idx} is outside the basis dimension "
                f"{dim}; the vector was written against a different basis."
            )
            raise IncompatibleCCBasisError(msg)
        out[idx] += float(v)
    return out


def accumulate_sparse(
    target: dict[int, float], sparse: dict[str, Any], coefficient: float
) -> None:
    """In-place ``target += coefficient · sparse`` on a sparse index→value dict."""
    for i, v in zip(sparse["i"], sparse["v"], strict=True):
        target[int(i)] = target.get(int(i), 0.0) + coefficient * float(v)


# --- exact sparse encoding, for the model-JSON ``cc_state`` block -------------
#
# Deliberately *not* :func:`encode_sparse_vector`: that one drops anything below
# SPARSE_TOL, which is right for compound vectors of integer group counts and
# wrong here. These entries are constraint coefficients in kJ/mol, they are
# already the result of a rotation, and the round trip has to reproduce the MILP
# exactly — so the only value dropped is an exact zero. JSON round-trips a
# Python float exactly (``float.__repr__`` is the shortest string that reads
# back identically), so no pickling and no base64 blob is needed.


def encode_index_map(row: dict[int, float]) -> dict[str, list[Any]]:
    """Encode ``{index: value}`` as ``{"i": [...], "v": [...]}``, zeros dropped.

    **Insertion order is preserved, deliberately not sorted.**
    :meth:`SharedBlockFactorization.u_row` sums ``acc += v · coord_sqrt[c]`` in
    dict-iteration order, and floating-point addition is not associative: sorting
    the entries here moved two ``DGSTD`` bounds by 1–2 ULP on ``e_coli_core``
    (measured 0.006518301319001871 against …857) once a relaxation gave the
    shared components a non-zero slack. Same numbers, different order, different
    MILP.
    """
    kept = [(int(i), float(v)) for i, v in row.items() if float(v) != 0.0]
    return {"i": [i for i, _ in kept], "v": [v for _, v in kept]}


def decode_index_map(blob: dict[str, Any]) -> dict[int, float]:
    """Inverse of :func:`encode_index_map`."""
    return {
        int(i): float(v) for i, v in zip(blob["i"], blob["v"], strict=True)
    }


def encode_sparse_matrix(a: Any) -> dict[str, Any]:
    """Encode a 2-D array as ``{"shape": [r, c], "rows": [{"i": …, "v": …}, …]}``.

    The shape is explicit so an all-zero row or an empty column block survives
    the round trip; ``coord_sqrt`` legitimately has zero columns on a model with
    no Component-Contribution coordinates.
    """
    import numpy as np

    arr = np.asarray(a, dtype=float)
    if arr.ndim != 2:
        msg = f"expected a 2-D array to encode, got shape {arr.shape}"
        raise ValueError(msg)
    rows: list[dict[str, list[Any]]] = []
    for r in range(arr.shape[0]):
        idx = np.flatnonzero(arr[r])
        rows.append(
            {"i": [int(i) for i in idx], "v": [float(arr[r, i]) for i in idx]}
        )
    return {"shape": [int(arr.shape[0]), int(arr.shape[1])], "rows": rows}


def decode_sparse_matrix(blob: dict[str, Any]) -> Any:
    """Inverse of :func:`encode_sparse_matrix`. Raises on a malformed block."""
    import numpy as np

    try:
        n_rows, n_cols = (int(x) for x in blob["shape"])
        rows = blob["rows"]
    except (KeyError, TypeError, ValueError) as exc:
        msg = f"malformed sparse matrix block: {exc}"
        raise CCStateDecodeError(msg) from exc
    if len(rows) != n_rows:
        msg = f"sparse matrix declares {n_rows} rows but carries {len(rows)}"
        raise CCStateDecodeError(msg)
    out = np.zeros((n_rows, n_cols), dtype=float)
    for r, row in enumerate(rows):
        try:
            pairs = list(zip(row["i"], row["v"], strict=True))
        except (KeyError, TypeError, ValueError) as exc:
            msg = f"malformed sparse matrix row {r}: {exc}"
            raise CCStateDecodeError(msg) from exc
        for i, v in pairs:
            j = int(i)
            if not 0 <= j < n_cols:
                msg = (
                    f"sparse matrix entry ({r}, {j}) is outside the declared "
                    f"shape ({n_rows}, {n_cols})"
                )
                raise CCStateDecodeError(msg)
            out[r, j] = float(v)
    return out


# --- the correlated uncertainty ----------------------------------------------


def sigma_components(
    x_sparse: dict[int, float],
    *,
    rmse_inf_kj: float = DEFAULT_RMSE_INF_KJ,
    basis: CCBasis | None = None,
) -> Any:
    """Return the stacked square-root covariance vector for one reaction.

    ``[ L_c x_r ; rmse_inf · L_inf x_r ]``, length ``n_fin + n_inf``. Its
    2-norm is the reaction's correlated σ; the outer product of two such
    vectors is the covariance between the two reactions.

    Built by sparse column accumulation, so the cost is
    ``nnz(x_r) · (n_fin + n_inf)`` rather than a dense 794-wide matvec.
    """
    import numpy as np

    b = basis if basis is not None else load_cc_basis()
    fin = np.zeros(b.L_c.shape[0], dtype=float)
    inf = np.zeros(b.L_inf.shape[0], dtype=float)
    for i, v in x_sparse.items():
        if not 0 <= i < b.dim:
            msg = (
                f"compound-vector index {i} is outside the basis dimension "
                f"{b.dim}; the vector was written against a different basis."
            )
            raise IncompatibleCCBasisError(msg)
        if v == 0.0:
            continue
        fin += v * b.L_c[:, i]
        inf += v * b.L_inf[:, i]
    return np.concatenate([fin, rmse_inf_kj * inf])


def correlated_sigma(
    x_sparse: dict[int, float],
    *,
    rmse_inf_kj: float = DEFAULT_RMSE_INF_KJ,
    sigma_floor_kj: float | None = None,
    basis: CCBasis | None = None,
    residual: dict[str, float] | None = None,
    transform: dict[str, float] | None = None,
) -> tuple[float, float]:
    """Correlated σ for one reaction, before and after the floor.

    Returns ``(sigma_raw, sigma_floored)`` in kJ/mol. ``sigma_floor_kj=None``
    resolves to :func:`default_sigma_floor_kj` (0); pass ``RMSE_rc`` to get
    phase 1's floor back.

    ``residual`` is ``{species_key: net stoichiometric coefficient}`` over
    compounds Component Contribution cannot represent, and ``transform`` is
    ``{column_key: weight in kJ/mol}`` for the Legendre-transform residual.
    Each key is its own one-hot column, so for a *single* reaction their
    contribution is just the 2-norm of the coefficients — no global column
    ordering is needed here. :func:`build_reaction_uncertainty_basis` does need
    one, and builds it.
    """
    import numpy as np

    b = basis if basis is not None else load_cc_basis()
    floor = default_sigma_floor_kj() if sigma_floor_kj is None else float(sigma_floor_kj)
    parts = [sigma_components(x_sparse, rmse_inf_kj=rmse_inf_kj, basis=b)]
    if residual:
        parts.append(rmse_inf_kj * np.asarray(list(residual.values()), dtype=float))
    if transform:
        parts.append(np.asarray(list(transform.values()), dtype=float))
    raw = float(np.linalg.norm(np.concatenate(parts)))
    return raw, max(raw, floor)


# --- rank-reduced basis over a set of reactions -------------------------------


@dataclass(frozen=True)
class SharedBlockFactorization:
    """``U`` in the form the MILP layer emits: sparse rows over a small dense ``W``.

    ``U = [ X @ coord_sqrt | direct ]`` with ``X`` the reactions' own
    Component-Contribution coordinate vectors and ``direct`` the blocks that are
    already one-hot (out-of-span directions, residual, transform). The MILP
    never materialises the product: it carries one auxiliary column ``g_c`` per
    coordinate, defined once by ``g_c = Σ_k coord_sqrt[c,k] z_k``, and each
    reaction's coupling row then references only the handful of coordinates that
    reaction actually touches.

    Shared components are numbered ``0 … n_coord_directions-1`` for the
    coordinate directions (columns of ``coord_sqrt``) and
    ``n_coord_directions … k-1`` for :attr:`direct_columns`, in that order.
    """

    #: Component-Contribution coordinate ids the model touches, ascending.
    coord_ids: list[int]
    #: ``W``, shape ``(len(coord_ids), n_coord_directions)``, with
    #: ``W Wᵀ == L_c[:,coord_ids]ᵀ L_c[:,coord_ids]``. Upper-triangular in the
    #: QR's pivot order, so ~p²/2 nonzeros.
    coord_sqrt: Any
    #: Per reaction, ``{position in coord_ids: coefficient}``.
    coord_rows: list[dict[int, float]]
    #: Keys of the one-hot shared columns, in component order.
    direct_columns: list[str]
    #: Per reaction, ``{position in direct_columns: coefficient in kJ/mol}``.
    direct_rows: list[dict[int, float]]
    n_inf_columns: int = 0
    n_residual_columns: int = 0
    n_transform_columns: int = 0

    @property
    def n_coordinates(self) -> int:
        return len(self.coord_ids)

    @property
    def n_coord_directions(self) -> int:
        return int(self.coord_sqrt.shape[1]) if self.coord_sqrt.size else 0

    @property
    def k(self) -> int:
        return self.n_coord_directions + len(self.direct_columns)

    def u_row(self, row: int) -> dict[int, float]:
        """One reaction's row of ``U``, in shared-component space, sparse.

        Only used off the hot path (relaxation reach, box widening); the
        coupling rows never need it.
        """
        import numpy as np

        out: dict[int, float] = {}
        r = self.n_coord_directions
        coords = self.coord_rows[row]
        if coords and r:
            acc = np.zeros(r, dtype=float)
            for c, v in coords.items():
                acc += v * self.coord_sqrt[c]
            for k, v in enumerate(acc):
                if v != 0.0:
                    out[k] = float(v)
        for d, v in self.direct_rows[row].items():
            out[r + d] = out.get(r + d, 0.0) + float(v)
        return out

    def dense_u(self) -> Any:
        """``U`` written out flat — what the coupling rows used to hold."""
        import numpy as np

        n = len(self.coord_rows)
        p = self.n_coordinates
        x = np.zeros((n, p), dtype=float)
        for row, entries in enumerate(self.coord_rows):
            for c, v in entries.items():
                x[row, c] += v
        left = x @ self.coord_sqrt if p else np.zeros((n, 0), dtype=float)
        right = np.zeros((n, len(self.direct_columns)), dtype=float)
        for row, entries in enumerate(self.direct_rows):
            for d, v in entries.items():
                right[row, d] += v
        return np.hstack([left, right])

    def n_encoding_nonzeros(self, *, tol: float = 0.0) -> int:
        """Constraint nonzeros the factored form costs, auxiliary rows included."""
        import numpy as np

        w = int((np.abs(self.coord_sqrt) > tol).sum()) if self.coord_sqrt.size else 0
        aux = self.n_coordinates + w  # one identity entry per g_c, plus W
        rows = sum(
            1 + len(a) + len(b)  # the DGSTD entry, the coordinates, the one-hots
            for a, b in zip(self.coord_rows, self.direct_rows, strict=True)
        )
        return aux + rows

    def to_json_dict(self) -> dict[str, Any]:
        """Every field, as explicit JSON arrays. No pickling, no base64."""
        return {
            "coord_ids": [int(c) for c in self.coord_ids],
            "coord_sqrt": encode_sparse_matrix(self.coord_sqrt),
            "coord_rows": [encode_index_map(r) for r in self.coord_rows],
            "direct_columns": [str(s) for s in self.direct_columns],
            "direct_rows": [encode_index_map(r) for r in self.direct_rows],
            "n_inf_columns": int(self.n_inf_columns),
            "n_residual_columns": int(self.n_residual_columns),
            "n_transform_columns": int(self.n_transform_columns),
        }

    @classmethod
    def from_json_dict(cls, blob: dict[str, Any]) -> SharedBlockFactorization:
        """Inverse of :meth:`to_json_dict`; raises :class:`CCStateDecodeError`."""
        try:
            coord_ids = [int(c) for c in blob["coord_ids"]]
            coord_rows = [decode_index_map(r) for r in blob["coord_rows"]]
            direct_columns = [str(s) for s in blob["direct_columns"]]
            direct_rows = [decode_index_map(r) for r in blob["direct_rows"]]
            coord_sqrt = decode_sparse_matrix(blob["coord_sqrt"])
        except CCStateDecodeError:
            raise
        except (KeyError, TypeError, ValueError) as exc:
            msg = f"malformed shared-block factorization: {exc}"
            raise CCStateDecodeError(msg) from exc

        if len(coord_rows) != len(direct_rows):
            msg = (
                f"factorization carries {len(coord_rows)} coordinate rows but "
                f"{len(direct_rows)} direct rows; they index the same reactions"
            )
            raise CCStateDecodeError(msg)
        if coord_sqrt.shape[0] != len(coord_ids):
            msg = (
                f"coord_sqrt has {coord_sqrt.shape[0]} rows but the block names "
                f"{len(coord_ids)} coordinates"
            )
            raise CCStateDecodeError(msg)
        return cls(
            coord_ids=coord_ids,
            coord_sqrt=coord_sqrt,
            coord_rows=coord_rows,
            direct_columns=direct_columns,
            direct_rows=direct_rows,
            n_inf_columns=int(blob.get("n_inf_columns", 0)),
            n_residual_columns=int(blob.get("n_residual_columns", 0)),
            n_transform_columns=int(blob.get("n_transform_columns", 0)),
        )


@dataclass(frozen=True)
class ReactionUncertaintyBasis:
    """A rank-reduced square root of the reaction ΔG′° covariance.

    ``cov = U @ U.T + diag(floor_slack**2)``.

    ``U`` is ``n_reactions x k``, one column per shared component. It is the
    *flat* form: :attr:`factorization` holds the same matrix factored through
    the model's Component-Contribution coordinates, and that is what the MILP
    layer emits. ``U`` is kept because the relaxation layer reads whole rows and
    columns of it and because it is what ``sigma`` is measured from; it is never
    written into a constraint when a factorization is present.

    ``k`` is no longer bounded by the reaction count and is not meant to be:
    the coordinate encoding pays for nonzeros, not for columns, and on iML1515
    it carries 2393 shared components for 1741 reactions in 8.7x fewer nonzeros
    than the 914-column rotated form. The naive construction — one variable per
    ``L_c`` row that any reaction touches — is still reported as
    :attr:`n_naive`, and is still the thing both encodings beat.

    ``floor_slack`` is the *independent* residual added by the σ floor:
    ``sqrt(max(0, floor² − ||U_j||²))``. It is deliberately diagonal — the
    floor stands in for effects Component Contribution cannot see at all
    (stereochemistry, the Legendre transform), which are not correlated across
    reactions — so it costs zero extra rank in the shared block and phase 2 can
    take it or leave it.
    """

    reaction_ids: list[str]
    U: Any  # np.ndarray, (n_reactions, k)
    floor_slack: Any  # np.ndarray, (n_reactions,)
    sigma: Any  # np.ndarray, (n_reactions,) — sqrt(||U_j||² + slack_j²)
    sigma_raw: Any  # np.ndarray, (n_reactions,) — ||U_j||, pre-floor
    n_naive: int
    n_naive_l_c: int
    rmse_inf_kj: float
    sigma_floor_kj: float
    n_residual_columns: int = 0
    n_transform_columns: int = 0
    #: The sparse form the MILP layer emits. ``None`` falls the builder back to
    #: writing ``U`` out row by row, which is what the hand-made bases in the
    #: unit tests do and what happens if the factored form is not smaller.
    factorization: SharedBlockFactorization | None = None
    n_null_columns_dropped: int = 0
    max_dropped_column_kj: float = 0.0

    @property
    def k(self) -> int:
        """Rank of the shared covariance block — the number of ``z`` variables."""
        return int(self.U.shape[1])

    def n_flat_nonzeros(self, *, tol: float = 0.0) -> int:
        """Constraint nonzeros the flat (row-by-row ``U``) form costs."""
        import numpy as np

        if not self.U.size:
            return self.n_reactions
        return self.n_reactions + int((np.abs(self.U) > tol).sum())

    @property
    def n_reactions(self) -> int:
        return len(self.reaction_ids)

    def index(self) -> dict[str, int]:
        """``{reaction_id: row}`` for the MILP layer."""
        return {rid: i for i, rid in enumerate(self.reaction_ids)}

    def to_json_dict(self) -> dict[str, Any]:
        """The whole basis as JSON, exactly enough to rebuild the same MILP.

        ``U`` is normally *not* written: when a factorization is present it is
        ``factorization.dense_u()`` by construction, so the round trip recomputes
        it from the same call rather than storing an ``n × k`` dense matrix
        (1741 × 2393 on iML1515). The identity is checked here rather than
        assumed, and ``U`` is stored explicitly whenever it does not hold —
        which is also the flat-form case, where there is no factorization to
        recompute from.
        """
        import numpy as np

        u = np.asarray(self.U, dtype=float)
        fact = self.factorization
        store_u = fact is None or not np.array_equal(fact.dense_u(), u)
        if fact is not None and store_u:
            logger.warning(
                "Shared basis: U is not factorization.dense_u(); writing the "
                "dense U into the model JSON so the round trip stays exact."
            )
        return {
            "reaction_ids": [str(r) for r in self.reaction_ids],
            "floor_slack": [float(v) for v in np.asarray(self.floor_slack).ravel()],
            "sigma": [float(v) for v in np.asarray(self.sigma).ravel()],
            "sigma_raw": [float(v) for v in np.asarray(self.sigma_raw).ravel()],
            "n_naive": int(self.n_naive),
            "n_naive_l_c": int(self.n_naive_l_c),
            "rmse_inf_kj": float(self.rmse_inf_kj),
            "sigma_floor_kj": float(self.sigma_floor_kj),
            "n_residual_columns": int(self.n_residual_columns),
            "n_transform_columns": int(self.n_transform_columns),
            "n_null_columns_dropped": int(self.n_null_columns_dropped),
            "max_dropped_column_kj": float(self.max_dropped_column_kj),
            "factorization": fact.to_json_dict() if fact is not None else None,
            "u": encode_sparse_matrix(u) if store_u else None,
        }

    @classmethod
    def from_json_dict(cls, blob: dict[str, Any]) -> ReactionUncertaintyBasis:
        """Inverse of :meth:`to_json_dict`; raises :class:`CCStateDecodeError`."""
        import numpy as np

        if not isinstance(blob, dict):
            msg = f"expected a mapping for the shared basis, got {type(blob).__name__}"
            raise CCStateDecodeError(msg)

        fact_blob = blob.get("factorization")
        factorization = (
            SharedBlockFactorization.from_json_dict(fact_blob)
            if fact_blob is not None
            else None
        )

        u_blob = blob.get("u")
        if u_blob is not None:
            u = decode_sparse_matrix(u_blob)
        elif factorization is not None:
            u = factorization.dense_u()
        else:
            msg = (
                "shared basis carries neither a factorization nor an explicit U, "
                "so there is nothing to write into the coupling rows"
            )
            raise CCStateDecodeError(msg)

        try:
            reaction_ids = [str(r) for r in blob["reaction_ids"]]
            floor_slack = np.asarray(blob["floor_slack"], dtype=float)
            sigma = np.asarray(blob["sigma"], dtype=float)
            sigma_raw = np.asarray(blob["sigma_raw"], dtype=float)
        except (KeyError, TypeError, ValueError) as exc:
            msg = f"malformed shared basis: {exc}"
            raise CCStateDecodeError(msg) from exc

        n = len(reaction_ids)
        for name, arr in (
            ("floor_slack", floor_slack),
            ("sigma", sigma),
            ("sigma_raw", sigma_raw),
        ):
            if arr.shape != (n,):
                msg = (
                    f"shared basis names {n} reactions but '{name}' has shape "
                    f"{arr.shape}"
                )
                raise CCStateDecodeError(msg)
        if u.shape[0] != n:
            msg = f"shared basis names {n} reactions but U has {u.shape[0]} rows"
            raise CCStateDecodeError(msg)
        if factorization is not None and len(factorization.coord_rows) != n:
            msg = (
                f"shared basis names {n} reactions but the factorization has "
                f"{len(factorization.coord_rows)} rows"
            )
            raise CCStateDecodeError(msg)

        return cls(
            reaction_ids=reaction_ids,
            U=u,
            floor_slack=floor_slack,
            sigma=sigma,
            sigma_raw=sigma_raw,
            n_naive=int(blob.get("n_naive", 0)),
            n_naive_l_c=int(blob.get("n_naive_l_c", 0)),
            rmse_inf_kj=float(blob.get("rmse_inf_kj", DEFAULT_RMSE_INF_KJ)),
            sigma_floor_kj=float(blob.get("sigma_floor_kj", DEFAULT_SIGMA_FLOOR_KJ)),
            n_residual_columns=int(blob.get("n_residual_columns", 0)),
            n_transform_columns=int(blob.get("n_transform_columns", 0)),
            factorization=factorization,
            n_null_columns_dropped=int(blob.get("n_null_columns_dropped", 0)),
            max_dropped_column_kj=float(blob.get("max_dropped_column_kj", 0.0)),
        )

    def summary(self) -> dict[str, Any]:
        """A JSON-safe description, for provenance and logging."""
        import numpy as np

        f = self.factorization
        return {
            "n_reactions": self.n_reactions,
            "k": self.k,
            "n_naive": self.n_naive,
            "n_naive_l_c": self.n_naive_l_c,
            "n_residual_columns": self.n_residual_columns,
            "n_transform_columns": self.n_transform_columns,
            "n_coordinates": f.n_coordinates if f else 0,
            "n_coord_directions": f.n_coord_directions if f else 0,
            "n_inf_columns": f.n_inf_columns if f else 0,
            "encoding": "coordinate" if f else "flat",
            "n_encoding_nonzeros": (
                f.n_encoding_nonzeros() if f else self.n_flat_nonzeros()
            ),
            "n_flat_nonzeros": self.n_flat_nonzeros(),
            "n_null_columns_dropped": self.n_null_columns_dropped,
            "max_dropped_column_kj": self.max_dropped_column_kj,
            "rmse_inf_kj": self.rmse_inf_kj,
            "sigma_floor_kj": self.sigma_floor_kj,
            "n_floored": int((self.floor_slack > 0).sum()) if self.n_reactions else 0,
            "sigma_median_kj": (
                float(np.median(self.sigma)) if self.n_reactions else 0.0
            ),
            "sigma_max_kj": float(np.max(self.sigma)) if self.n_reactions else 0.0,
            "n_sigma_zero": (
                int((self.sigma <= SPARSE_TOL).sum()) if self.n_reactions else 0
            ),
        }


def _one_hot_block(
    per_reaction: dict[str, dict[str, float]],
    reaction_ids: list[str],
    *,
    scale: float = 1.0,
) -> Any:
    """Stack ``{reaction: {column_key: value}}`` into a dense one-hot-column block.

    Each distinct ``column_key`` becomes one shared column, which is exactly
    what makes an unknown moiety (or a transform residual) cancel when the same
    key appears on both sides of a reaction, or in two reactions of a loop.
    """
    import numpy as np

    keys = sorted({k for row in per_reaction.values() for k in row})
    if not keys:
        return np.zeros((len(reaction_ids), 0), dtype=float)
    col = {k: i for i, k in enumerate(keys)}
    out = np.zeros((len(reaction_ids), len(keys)), dtype=float)
    for row, rxn_id in enumerate(reaction_ids):
        for key, val in per_reaction.get(rxn_id, {}).items():
            out[row, col[key]] += scale * float(val)
    return out


def build_reaction_uncertainty_basis(
    x_by_reaction: dict[str, dict[int, float]],
    *,
    rmse_inf_kj: float = DEFAULT_RMSE_INF_KJ,
    sigma_floor_kj: float | None = None,
    basis: CCBasis | None = None,
    require_rank_below_reaction_count: bool = True,
    residual_by_reaction: dict[str, dict[str, float]] | None = None,
    transform_by_reaction: dict[str, dict[str, float]] | None = None,
) -> ReactionUncertaintyBasis:
    """Build the rank-reduced covariance square root over a set of reactions.

    Parameters
    ----------
    x_by_reaction:
        ``{reaction_id: sparse x_r}`` for every reaction that is to carry a
        correlated ΔG′° uncertainty.
    rmse_inf_kj:
        kJ/mol weight on the out-of-span ``L_inf`` directions. Must match the
        value the thermo data was built with.
    sigma_floor_kj:
        Floor on each reaction's σ; ``None`` resolves to
        :func:`default_sigma_floor_kj` (0). A non-zero floor enters as an
        *independent* diagonal block, so it costs no shared rank — and lets
        closed loops leak, which is why it is no longer the default.
    basis:
        Component-Contribution basis to use; ``None`` loads the installed one.
    require_rank_below_reaction_count:
        Assert that the shared block is smaller than the naive construction —
        one free variable per supported Component-Contribution direction,
        written out flat. **What "smaller" means moved with the encoding**: it
        used to be a rank test (``k < n_reactions``), because the block was
        emitted as a dense ``U``. The block is now emitted in coordinate space,
        where ``k`` is no longer the cost — nonzeros are — and ``k`` is
        routinely *above* the reaction count (2393 shared components for 1741
        reactions on iML1515) while the block itself is 8.7x smaller. The
        parameter keeps its name for callers; the assertion counts nonzeros.
    residual_by_reaction:
        ``{reaction_id: {species_key: net coefficient}}`` over compounds
        Component Contribution cannot represent. Scaled by ``rmse_inf_kj``,
        matching ``component_contribution.predict::combine_uncertainties``.
    transform_by_reaction:
        ``{reaction_id: {column_key: weight in kJ/mol}}`` for the Legendre
        transform residual, already in energy units.
    """
    from component_contribution.linalg import LINALG
    import numpy as np

    b = basis if basis is not None else load_cc_basis()
    floor = default_sigma_floor_kj() if sigma_floor_kj is None else float(sigma_floor_kj)

    reaction_ids = list(x_by_reaction)
    n_rxn = len(reaction_ids)

    # --- the coordinates the model touches ---------------------------------
    coord_ids = sorted(
        {i for x_r in x_by_reaction.values() for i, v in x_r.items() if v != 0.0}
    )
    for i in coord_ids:
        if not 0 <= i < b.dim:
            msg = (
                f"compound-vector index {i} is outside the basis dimension "
                f"{b.dim}; the vector was written against a different basis."
            )
            raise IncompatibleCCBasisError(msg)
    n_coord = len(coord_ids)
    at = {c: j for j, c in enumerate(coord_ids)}
    coord_rows = [
        {at[i]: float(v) for i, v in x_by_reaction[rid].items() if v != 0.0}
        for rid in reaction_ids
    ]
    x_dense = np.zeros((n_rxn, n_coord), dtype=float)
    for row, entries in enumerate(coord_rows):
        for c, v in entries.items():
            x_dense[row, c] += v

    l_c_used = b.L_c[:, coord_ids]
    l_inf_used = b.L_inf[:, coord_ids]

    # --- the finite-covariance block, rotated once, in coordinate space -----
    # qr_rank_deficient(A) returns R with R.T @ R == A.T @ A, so W = R.T gives
    # W @ W.T == L_c_used.T @ L_c_used: the covariance of the *coordinates*,
    # which is 370x370 on iML1515 rather than 1741x1741, and comes back
    # triangular. Same helper as before, applied one factorisation earlier.
    if n_coord:
        coord_sqrt = LINALG.qr_rank_deficient(l_c_used).T
    else:
        coord_sqrt = np.zeros((0, 0), dtype=float)

    # --- everything that is already one-hot stays one-hot -------------------
    inf_block = rmse_inf_kj * (x_dense @ l_inf_used.T)
    residual_block = _one_hot_block(
        residual_by_reaction or {}, reaction_ids, scale=rmse_inf_kj
    )
    transform_block = _one_hot_block(transform_by_reaction or {}, reaction_ids)

    fin_block = x_dense @ l_c_used.T
    n_naive_l_c = int((np.abs(fin_block) > SPARSE_TOL).any(axis=0).sum())
    n_naive = n_naive_l_c + int((np.abs(inf_block) > SPARSE_TOL).any(axis=0).sum())

    # --- drop shared columns that cannot move any reaction ------------------
    coord_cols = x_dense @ coord_sqrt if n_coord else np.zeros((n_rxn, 0))
    dropped: list[float] = []

    def _keep(block: Any) -> Any:
        if not block.size:
            return np.zeros(block.shape[1], dtype=bool)
        reach = np.abs(block).max(axis=0)
        dropped.extend(float(v) for v in reach[reach <= CC_NULL_COLUMN_TOL_KJ])
        return reach > CC_NULL_COLUMN_TOL_KJ

    keep_coord = _keep(coord_cols)
    keep_inf = _keep(inf_block)
    keep_res = _keep(residual_block)
    keep_tr = _keep(transform_block)

    coord_sqrt = coord_sqrt[:, keep_coord] if n_coord else coord_sqrt
    direct_names = (
        [f"inf:{m}" for m in np.flatnonzero(keep_inf)]
        + [f"res:{m}" for m in np.flatnonzero(keep_res)]
        + [f"tr:{m}" for m in np.flatnonzero(keep_tr)]
    )
    direct_block = np.hstack(
        [inf_block[:, keep_inf], residual_block[:, keep_res], transform_block[:, keep_tr]]
    )
    direct_rows = [
        {d: float(v) for d, v in enumerate(direct_block[row]) if v != 0.0}
        for row in range(n_rxn)
    ]

    factorization = SharedBlockFactorization(
        coord_ids=coord_ids,
        coord_sqrt=coord_sqrt,
        coord_rows=coord_rows,
        direct_columns=direct_names,
        direct_rows=direct_rows,
        n_inf_columns=int(keep_inf.sum()),
        n_residual_columns=int(keep_res.sum()),
        n_transform_columns=int(keep_tr.sum()),
    )
    u = factorization.dense_u()

    sigma_raw = np.linalg.norm(u, axis=1) if u.size else np.zeros(n_rxn)
    slack = np.sqrt(np.maximum(0.0, floor * floor - sigma_raw * sigma_raw))
    sigma = np.sqrt(sigma_raw * sigma_raw + slack * slack)

    k = factorization.k
    n_encoding = factorization.n_encoding_nonzeros()
    n_flat = (n_rxn + int((np.abs(u) > 0.0).sum())) if u.size else n_rxn
    # The construction the docstring warns about: one shared variable per
    # supported CC direction, written straight into the coupling rows.
    n_naive_nonzeros = (
        n_rxn
        + int((np.abs(fin_block) > SPARSE_TOL).sum())
        + int((np.abs(inf_block) > SPARSE_TOL).sum())
        + int((np.abs(residual_block) > 0.0).sum())
        + int((np.abs(transform_block) > 0.0).sum())
    )
    if n_encoding >= n_flat:
        # Nothing to gain from the auxiliary columns; hand the MILP layer the
        # flat rows instead so it never pays for a factorisation that is bigger
        # than the thing it factors. Small models land here.
        logger.info(
            "CC shared block: flat form is smaller (%d vs %d nonzeros); the "
            "MILP layer will write U out row by row.",
            n_flat,
            n_encoding,
        )
        factorization = None

    logger.info(
        "CC reaction uncertainty basis: %d reactions | naive (one variable per "
        "supported CC direction) = %d (%d of them L_c rows) | %d coordinates → "
        "%d coordinate directions + %d out-of-span + %d residual + %d transform "
        "= k %d | coupling nonzeros %d factored vs %d flat vs %d naive | %d "
        "null columns dropped (largest %.3g kJ/mol) | σ floor = %.6f kJ/mol "
        "applied to %d reactions",
        n_rxn,
        n_naive,
        n_naive_l_c,
        n_coord,
        int(keep_coord.sum()),
        int(keep_inf.sum()),
        int(keep_res.sum()),
        int(keep_tr.sum()),
        k,
        n_encoding,
        n_flat,
        n_naive_nonzeros,
        len(dropped),
        max(dropped) if dropped else 0.0,
        floor,
        int((slack > 0).sum()),
    )

    if require_rank_below_reaction_count and n_rxn > 0 and (
        min(n_encoding, n_flat) >= n_naive_nonzeros
    ):
        msg = (
            f"the shared block compressed nothing: {min(n_encoding, n_flat)} "
            f"coupling nonzeros against {n_naive_nonzeros} for one free "
            f"variable per supported CC direction (naive count {n_naive}, "
            f"{n_naive_l_c} of them L_c rows; k = {k}, {n_rxn} reactions). The "
            "shared block must be smaller than the construction it replaces or "
            "the MILP layer gains nothing from it."
        )
        raise AssertionError(msg)

    return ReactionUncertaintyBasis(
        reaction_ids=reaction_ids,
        U=u,
        floor_slack=slack,
        sigma=sigma,
        sigma_raw=sigma_raw,
        n_naive=n_naive,
        n_naive_l_c=n_naive_l_c,
        rmse_inf_kj=rmse_inf_kj,
        sigma_floor_kj=floor,
        n_residual_columns=int(keep_res.sum()),
        n_transform_columns=int(keep_tr.sum()),
        factorization=factorization,
        n_null_columns_dropped=len(dropped),
        max_dropped_column_kj=max(dropped) if dropped else 0.0,
    )
