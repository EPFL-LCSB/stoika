# src/stoika/analysis/topology.py
"""
Topology-informed preprocessing for the MIN reaction-activity scan.

Two kinds of information are extracted from the stoichiometric matrix *S* alone
(no LPs, no MILPs), both of which are safe — they hold in every subset of the
steady-state flux cone, including P-optimal parsimony slices:

1. **Structurally blocked reactions.** A reaction *j* whose column appears
   exclusively in the row-space of S (equivalently: whose row in a null-space
   basis *N* of S is zero) cannot carry any steady-state flux. Such reactions
   are classified as ``always_absent`` with zero MILPs.

2. **Enzyme subsets (fully coupled reactions).** Reactions *i*, *j* whose rows
   in *N* are scalar multiples of each other satisfy ``v_i = c · v_j`` in every
   steady-state flux distribution (c ≠ 0). Consequently the binary activity
   indicators ``NU_i`` and ``NU_j`` are equivalent in any downstream MILP. Only
   one representative per subset needs to be scanned; the classification
   propagates to every member.

These are well-known in the literature: Pfeiffer et al. (1999), Schuster &
Hilgetag (1994), Burgard et al. (2004).

The preprocessing is intentionally conservative — it only prunes what's
provable from the null space. Reactions that survive preprocessing still need
the MILP-based feasibility scan.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import logging
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel

logger = logging.getLogger(__name__)

# Defaults chosen for SVD null-space construction on metabolic-scale S matrices
# (iML1515: 1877 × 2712). The SVD tolerance scales with the largest singular
# value, so these absolute thresholds are conservative.
DEFAULT_NULLSPACE_RCOND = 1e-10
DEFAULT_ZERO_ROW_TOL = 1e-9
DEFAULT_PROPORTIONAL_COS_TOL = 1e-6

# Maximum permitted magnitude ratio between two null-space rows in the
# same proportional-row group. Rationale: floating-point SVD on a
# rank-deficient stoichiometric matrix produces "noise-level" rows
# (typical magnitude 1e-7 to 1e-9 = sqrt(eps)·||S||_F amplified through
# the basis) for reactions that are structurally close to blocked but
# happen to fall just above DEFAULT_ZERO_ROW_TOL. After normalisation
# to unit vectors, those noise rows can numerically align with the
# direction of *substantial* rows (||·|| ~ 0.01–1) and get spuriously
# grouped — the noise IS the direction. Once grouped, classification
# of the "real" representative propagates onto the noise members,
# which gives nonsense results when the propagated label conflicts
# with bound-imposed feasibility (e.g., the biomass reaction with
# lb > 0 getting labelled `always_absent`). The 1e4 ratio is
# conservative — a real proportional pair of metabolic reactions
# rarely differs by more than 100×; 4 orders of magnitude is well
# beyond any biologically defensible coupling ratio while still
# tolerating moderate magnitude differences from differing
# stoichiometric coefficients.
DEFAULT_PROPORTIONAL_MAG_RATIO_MAX = 1.0e4


@dataclass
class TopologyPreprocessResult:
    """
    Outcome of the topology preprocessing step.

    Attributes
    ----------
    blocked_reactions : list[str]
        Reaction IDs with zero rows in the null-space basis of S. Always-absent.
    subsets : list[list[str]]
        Enzyme subsets: lists of reaction IDs whose null-space rows are
        proportional. Each inner list has length ≥ 2. Singletons are not stored
        here (they appear directly in ``scan_pool_ids``).
    representative_of : dict[str, str]
        For every reaction in a multi-member subset, maps the reaction to the
        chosen representative. Representatives map to themselves.
    members_of : dict[str, list[str]]
        Inverse mapping: representative → list of all members (including
        itself). Reactions not in any multi-member subset are not keys here.
    coupling_ratios : dict[str, float]
        For every member of a multi-member subset, the scalar ``c_i`` such
        that ``v_member = c_i · v_representative`` holds in every steady-state
        flux distribution. Representatives map to ``1.0``. Computed as the
        projection coefficient of the member's null-space row onto the
        representative's row, so the sign is preserved (``c_i < 0`` for
        anti-correlated coupled reactions, e.g. a reaction reversed against
        its partner).
    scan_pool_ids : list[str]
        The reduced reaction list that the MILP scan actually needs to
        process: one representative per subset + all singletons, *excluding*
        blocked reactions.
    original_count : int
        Size of the input reaction list.

    Notes
    -----
    ``len(blocked_reactions) + len(scan_pool_ids) ≤ original_count`` because
    non-representative subset members are folded into their representative.
    The exact identity is::

        original_count
          = len(blocked_reactions)
          + len(scan_pool_ids)
          + sum(len(s) - 1 for s in subsets)

    """

    blocked_reactions: list[str] = field(default_factory=list)
    subsets: list[list[str]] = field(default_factory=list)
    representative_of: dict[str, str] = field(default_factory=dict)
    members_of: dict[str, list[str]] = field(default_factory=dict)
    coupling_ratios: dict[str, float] = field(default_factory=dict)
    scan_pool_ids: list[str] = field(default_factory=list)
    original_count: int = 0

    @property
    def reduction_ratio(self) -> float:
        """Fraction of reactions eliminated from the scan pool (0–1)."""
        if self.original_count == 0:
            return 0.0
        removed = self.original_count - len(self.scan_pool_ids)
        return removed / self.original_count

    def summary_string(self) -> str:
        return (
            f"TopologyPreprocess: "
            f"{self.original_count} reactions → {len(self.scan_pool_ids)} to scan "
            f"({self.reduction_ratio * 100:.1f}% reduction) | "
            f"blocked={len(self.blocked_reactions)} "
            f"enzyme_subsets={len(self.subsets)} "
            f"coupled_members={sum(len(s) for s in self.subsets)}"
        )


def _compute_nullspace_basis(
    S: np.ndarray,
    rcond: float = DEFAULT_NULLSPACE_RCOND,
) -> np.ndarray:
    """
    Right null space of S.

    Returns
    -------
    N : (n_reactions, nullity) array
        Columns of N span the kernel ``{v : S v = 0}``. The i-th row ``N[i, :]``
        is the coordinate vector of reaction *i* in the null-space basis.

    Notes
    -----
    Uses scipy's SVD-based null space (numerically stable for rank-deficient S).
    Fallbacks to ``numpy.linalg.svd`` if scipy is unavailable.

    """
    try:
        from scipy.linalg import null_space

        return null_space(S, rcond=rcond)
    except ImportError:
        # Manual SVD fallback
        U, sing, Vt = np.linalg.svd(S, full_matrices=True)
        tol = rcond * sing.max() if sing.size else 0.0
        nullity = int(np.sum(sing > tol))
        # V has shape (n, n); columns Vt[nullity:, :].T span the null space
        return Vt[nullity:, :].T


def _canonicalize_row(
    row: np.ndarray,
    norm_tol: float = DEFAULT_ZERO_ROW_TOL,
) -> tuple[np.ndarray | None, float]:
    """
    Normalize a null-space row to unit length with canonical sign.

    A row is canonicalized to unit L2-norm; the sign is flipped if the
    first entry whose absolute value exceeds ``norm_tol`` is negative.

    Returns
    -------
    unit : np.ndarray or None
        The canonical unit vector; None if the row is structurally zero.
    norm : float
        The L2 norm of the input row.

    """
    n = float(np.linalg.norm(row))
    if n < norm_tol:
        return None, n
    unit = row / n
    # Canonical sign: first significant component must be positive.
    # Robust to tiny numerical perturbations near zero.
    for val in unit:
        if abs(val) > norm_tol:
            if val < 0:
                unit = -unit
            break
    return unit, n


def _group_proportional_rows(
    N: np.ndarray,
    zero_tol: float = DEFAULT_ZERO_ROW_TOL,
    cos_tol: float = DEFAULT_PROPORTIONAL_COS_TOL,
    mag_ratio_max: float = DEFAULT_PROPORTIONAL_MAG_RATIO_MAX,
) -> tuple[list[int], dict[int, list[int]]]:
    """
    Partition reactions into (blocked, proportional-row groups).

    Two rows are grouped together iff their canonical unit vectors are equal
    to within ``cos_tol`` in L2 distance (equivalent to cosine-similarity 1
    under unit-length normalization).

    Parameters
    ----------
    N : (n, d) array
        Null-space basis; row i is reaction i's coordinate.
    zero_tol : float
        Rows with L2 norm below this are classified as blocked.
    cos_tol : float
        L2 distance tolerance between canonicalized unit vectors.

    Returns
    -------
    blocked_indices : list[int]
        Indices of reactions that are structurally blocked (zero rows).
    groups : dict[int, list[int]]
        Maps a chosen representative index to the sorted list of member
        indices (representative included). Groups of size 1 are omitted.

    """
    n = N.shape[0]

    # 1) canonicalize every non-zero row; remember the original L2 norm so
    #    we can guard against grouping noise-level rows with substantial
    #    rows later (see mag_ratio_max docstring).
    canon: list[tuple[int, np.ndarray, float]] = []
    blocked: list[int] = []
    for i in range(n):
        unit, row_norm = _canonicalize_row(N[i, :], norm_tol=zero_tol)
        if unit is None:
            blocked.append(i)
        else:
            canon.append((i, unit, row_norm))

    if not canon:
        return blocked, {}

    # 2) stack and sort lexicographically for fast adjacent-duplicate detection
    idxs = np.array([t[0] for t in canon], dtype=np.int64)
    mat = np.stack([t[1] for t in canon], axis=0)
    norms = np.array([t[2] for t in canon], dtype=np.float64)

    # Quantize for hash-based bucketing. Precision chosen so that two rows that
    # are proportional up to cos_tol fall in the same bucket with very high
    # probability; we verify exact proportionality inside each bucket.
    quant_decimals = max(4, int(-np.log10(cos_tol)) - 1)
    quant = np.round(mat, decimals=quant_decimals)
    # Normalize signed zero (-0.0 → +0.0) so tobytes() hashes consistently.
    # np.round preserves the sign of zero, but hash buckets treat the bytes
    # of ±0.0 as distinct. An explicit equality-based mask fixes that.
    quant = np.where(quant == 0.0, 0.0, quant)

    buckets: dict[bytes, list[int]] = {}
    for local_i, q in enumerate(quant):
        key = q.tobytes()
        buckets.setdefault(key, []).append(local_i)

    # 3) inside each bucket, verify pairwise within cos_tol (guards against
    #    quantization collisions; practical metabolic models have few) AND
    #    require row magnitudes to be within mag_ratio_max of each other
    #    (guards against noise-level rows aligning with the direction of
    #    substantial rows after unit-vector canonicalisation — the bug
    #    that propagated `always_absent` onto the biomass reaction in
    #    the Geobacter community case).
    groups: dict[int, list[int]] = {}

    def _verify_group(
        member_locals: list[int],
    ) -> tuple[list[int], list[int]]:
        """
        Return ``(confirmed, rejected)``. Confirmed members are
        proportional in direction (within ``cos_tol``) AND within
        ``mag_ratio_max`` in magnitude relative to the first member.
        """
        if len(member_locals) < 2:
            return list(member_locals), []
        ref_idx = member_locals[0]
        ref_unit = mat[ref_idx]
        ref_norm = norms[ref_idx]
        confirmed = [ref_idx]
        rejected = []
        for m in member_locals[1:]:
            # Direction check
            if float(np.linalg.norm(mat[m] - ref_unit)) > cos_tol:
                rejected.append(m)
                continue
            # Magnitude-ratio check (symmetric)
            n_m = norms[m]
            if n_m <= 0 or ref_norm <= 0:
                rejected.append(m)
                continue
            ratio = max(n_m / ref_norm, ref_norm / n_m)
            if ratio > mag_ratio_max:
                rejected.append(m)
                continue
            confirmed.append(m)
        return confirmed, rejected

    for members in buckets.values():
        if len(members) == 1:
            continue

        # Sort by descending norm so the representative is the
        # largest-norm row in the bucket. This makes the magnitude-
        # ratio guard apply consistently from the largest row outward
        # (otherwise a tiny representative would over-include large
        # neighbours that should be split off).
        members_sorted = sorted(members, key=lambda i: -norms[i])

        confirmed, remainder = _verify_group(members_sorted)
        if len(confirmed) >= 2:
            rep = int(idxs[confirmed[0]])
            groups[rep] = sorted(int(idxs[m]) for m in confirmed)

        # Leftovers (direction or magnitude mismatch) form their own
        # potential group — also sort by descending norm.
        while len(remainder) >= 2:
            remainder_sorted = sorted(remainder, key=lambda i: -norms[i])
            sub_confirmed, sub_remainder = _verify_group(remainder_sorted)
            if len(sub_confirmed) >= 2:
                rep2 = int(idxs[sub_confirmed[0]])
                groups[rep2] = sorted(int(idxs[m]) for m in sub_confirmed)
            remainder = sub_remainder

    return blocked, groups


def preprocess_topology(
    model: BaseMetabolicModel,
    objective_reaction_ids: list[str],
    *,
    zero_tol: float = DEFAULT_ZERO_ROW_TOL,
    cos_tol: float = DEFAULT_PROPORTIONAL_COS_TOL,
    nullspace_rcond: float = DEFAULT_NULLSPACE_RCOND,
) -> TopologyPreprocessResult:
    """
    Run topology preprocessing on a metabolic model.

    Computes the null-space basis of the stoichiometric matrix restricted to
    the metabolites in the model and reactions in ``objective_reaction_ids``,
    and partitions the reactions into blocked, coupled subsets, and
    singletons.

    Parameters
    ----------
    model : BaseMetabolicModel
        Any stoika model that exposes ``get_stoichiometric_matrix`` and
        has ``reactions`` accessible by ID.
    objective_reaction_ids : list[str]
        The reaction IDs the downstream scan would otherwise classify.
    zero_tol, cos_tol, nullspace_rcond : float
        Numerical tolerances; defaults are conservative for iML1515-scale
        models.

    Returns
    -------
    TopologyPreprocessResult

    Notes
    -----
    Reactions in ``objective_reaction_ids`` that are not present in the model
    are silently dropped. Reactions are processed in input order; the first
    member of each coupled subset (in input order) becomes the representative.

    """
    objective_reaction_ids = list(objective_reaction_ids)
    original_count = len(objective_reaction_ids)

    if original_count == 0:
        return TopologyPreprocessResult(original_count=0)

    # Bound-forced pre-exclusion: reactions whose flux bounds force a
    # non-zero flux (lb > eps or ub < -eps) are TRIVIALLY always-present
    # in any feasible distribution. They must NOT be subjected to null-
    # space proportional-row grouping, because grouping plus propagation
    # of an `always_absent` representative onto the bound-forced
    # reaction yields a logical contradiction (the LP would be
    # infeasible after blocking the bound-forced reaction). This is the
    # exact failure mode that surfaced when the Geobacter community
    # case classified the biomass reaction (lb=0.0079) as always_absent.
    # Excluded reactions are still added to scan_pool_ids — the MIN
    # scan correctly classifies them as always_present (the per-reaction
    # probe with NU=1 forces v=0 against a positive lb, infeasible) and
    # the result is consistent with their bound semantics.
    _bound_forced_eps = 1e-9
    bound_forced_ids: list[str] = []
    free_objective_ids: list[str] = []
    for rid in objective_reaction_ids:
        try:
            rxn = model.reactions.get_by_id(rid)
        except Exception:
            free_objective_ids.append(rid)
            continue
        if (
            float(rxn.lower_bound) > _bound_forced_eps
            or float(rxn.upper_bound) < -_bound_forced_eps
        ):
            bound_forced_ids.append(rid)
        else:
            free_objective_ids.append(rid)

    if bound_forced_ids:
        logger.info(
            "preprocess_topology: %d reaction(s) with bound-forced non-zero flux "
            "excluded from null-space grouping (e.g. %s); they will be scanned "
            "individually and classified always_present by the MIN probe.",
            len(bound_forced_ids),
            bound_forced_ids[:5],
        )

    # Pull the S matrix as a dense numpy array over ALL model reactions, then
    # slice to the objective subset. This is simpler and avoids subtle row-rank
    # mismatches when using dok; iML1515-scale densification is ~40MB (fine).
    S_array = model.get_stoichiometric_matrix(array_type="array")
    all_rxn_ids = [rxn.id for rxn in model.reactions]
    rxn_index = {rid: i for i, rid in enumerate(all_rxn_ids)}

    # Columns for the objective subset (in input order). Bound-forced
    # reactions are deliberately EXCLUDED here — see the pre-exclusion
    # block above. They re-join the result as scan-pool singletons at
    # the bottom of this function.
    obj_cols = []
    obj_rids_valid = []
    for rid in free_objective_ids:
        idx = rxn_index.get(rid)
        if idx is not None:
            obj_cols.append(idx)
            obj_rids_valid.append(rid)

    if not obj_cols:
        logger.warning(
            "preprocess_topology: no objective reactions matched model reactions; "
            "returning empty result."
        )
        return TopologyPreprocessResult(original_count=original_count)

    # Compute null space of the FULL S (not the subset — coupling among the
    # objective reactions depends on the global network structure). Then slice
    # the rows down to the objective set.
    logger.info(
        "preprocess_topology: computing null-space basis of S (%d × %d)...",
        S_array.shape[0],
        S_array.shape[1],
    )
    N_full = _compute_nullspace_basis(S_array, rcond=nullspace_rcond)
    N_obj = N_full[obj_cols, :]
    logger.info(
        "preprocess_topology: nullity=%d; slicing %d rows for objective set",
        N_full.shape[1],
        N_obj.shape[0],
    )

    blocked_local, groups_local = _group_proportional_rows(
        N_obj, zero_tol=zero_tol, cos_tol=cos_tol
    )

    # Translate local row indices back to reaction IDs.
    blocked_reactions = [obj_rids_valid[i] for i in blocked_local]

    subsets: list[list[str]] = []
    representative_of: dict[str, str] = {}
    members_of: dict[str, list[str]] = {}
    coupling_ratios: dict[str, float] = {}
    in_subset: set[int] = set()

    # ‖N[rep, :]‖² is reused across members of the same subset; compute it once.
    # Members are guaranteed to have non-zero rows (zero rows are blocked).
    for rep_local, member_locals in groups_local.items():
        member_rids = [obj_rids_valid[i] for i in member_locals]
        rep_rid = obj_rids_valid[rep_local]
        subsets.append(member_rids)
        members_of[rep_rid] = member_rids

        rep_row = N_obj[rep_local, :]
        rep_norm_sq = float(np.dot(rep_row, rep_row))

        for rid, local_idx in zip(member_rids, member_locals, strict=False):
            representative_of[rid] = rep_rid
            if local_idx == rep_local:
                coupling_ratios[rid] = 1.0
                continue
            # Projection coefficient: c_i = <N[i], N[rep]> / ‖N[rep]‖².
            # For truly proportional rows this is exact (with correct sign);
            # the cos_tol guard inside _group_proportional_rows ensures that.
            member_row = N_obj[local_idx, :]
            c = float(np.dot(member_row, rep_row)) / rep_norm_sq
            coupling_ratios[rid] = c

        in_subset.update(member_locals)

    # Scan pool: representatives + singletons (everything not blocked and not a
    # non-representative subset member). Bound-forced reactions are appended
    # after the null-space-derived scan pool — they were excluded from the
    # null-space analysis but still need a per-reaction MIN probe (which
    # will return always_present for any reaction with a bound-forced
    # non-zero flux range).
    blocked_set = set(blocked_local)
    scan_pool_ids: list[str] = []
    for local_i, rid in enumerate(obj_rids_valid):
        if local_i in blocked_set:
            continue
        if local_i in in_subset and representative_of.get(rid) != rid:
            continue
        scan_pool_ids.append(rid)
    # Bound-forced reactions: scan as singletons (no topology grouping).
    scan_pool_ids.extend(bound_forced_ids)

    result = TopologyPreprocessResult(
        blocked_reactions=blocked_reactions,
        subsets=subsets,
        representative_of=representative_of,
        members_of=members_of,
        coupling_ratios=coupling_ratios,
        scan_pool_ids=scan_pool_ids,
        original_count=original_count,
    )
    logger.info(result.summary_string())
    return result


@dataclass
class FVAEnvelopeClassification:
    """
    Per-reaction MIN classification derived from the FVA envelope alone.

    A reaction whose FVA envelope sits **strictly** on one side of zero
    (envelope min > +threshold or envelope max < -threshold) is *proven*
    `always_present` in every feasible flux pattern, with directionality
    fixed: forward-only or reverse-only respectively. Such reactions need
    no MILP-based MIN classification and no Phase-2 directionality scan;
    both answers are determined by FVA.

    A reaction whose FVA envelope is bracketed inside ``[-threshold,
    +threshold]`` is decisively `always_absent`. (This is also caught by
    the existing zero-flux-removal step, but we re-detect it here for
    completeness when the caller hasn't pruned it.)

    A reaction whose FVA envelope **straddles** zero (e.g. ``[-3, +5]``,
    ``[0, +5]``, ``[-5, 0]`` within tolerance) cannot be classified from
    FVA alone — it could be `optional`, or `always_present` with
    direction-flexible flow. Those go to the regular MILP scan.

    Attributes
    ----------
    forward_only_present : list[str]
        Reactions with FVA min > +threshold. Always-present, FU=1.
    reverse_only_present : list[str]
        Reactions with FVA max < −threshold. Always-present, BU=1.
    always_absent : list[str]
        Reactions with |min| ≤ threshold AND |max| ≤ threshold.
    undecided : list[str]
        Reactions whose envelope straddles zero — defer to MILP scan.
    no_fva_data : list[str]
        Reactions for which the model has no FVA bounds in
        ``rxn.thermo["fva_flux_min/max"]``. Treat as undecided.

    """

    forward_only_present: list[str] = field(default_factory=list)
    reverse_only_present: list[str] = field(default_factory=list)
    always_absent: list[str] = field(default_factory=list)
    undecided: list[str] = field(default_factory=list)
    no_fva_data: list[str] = field(default_factory=list)

    @property
    def num_pre_classified(self) -> int:
        return (
            len(self.forward_only_present)
            + len(self.reverse_only_present)
            + len(self.always_absent)
        )

    def summary_string(self) -> str:
        return (
            f"FVAEnvelopeClassification: "
            f"forward_only_present={len(self.forward_only_present)} | "
            f"reverse_only_present={len(self.reverse_only_present)} | "
            f"always_absent={len(self.always_absent)} | "
            f"undecided={len(self.undecided)} | "
            f"no_fva_data={len(self.no_fva_data)}"
        )


def classify_from_fva_envelope(
    model: BaseMetabolicModel,
    reaction_ids: list[str],
    *,
    threshold: float = 1e-8,
) -> FVAEnvelopeClassification:
    """
    Pre-classify reactions whose FVA envelope is strictly on one side of zero.

    Reads ``rxn.thermo["fva_flux_min"]`` and ``rxn.thermo["fva_flux_max"]``
    (populated by ``apply_variability_results`` after ``flux_variability_analysis``)
    for every reaction in ``reaction_ids`` and partitions them per the
    docstring of :class:`FVAEnvelopeClassification`.

    Parameters
    ----------
    model : BaseMetabolicModel
        Model whose reactions carry FVA-derived metadata in ``rxn.thermo``.
    reaction_ids : list[str]
        Reactions to consider.
    threshold : float
        Strict-sign cutoff. Default **1e-8** — aligned with the manuscript's
        biological activity threshold (``ACTIVITY_THRESHOLD`` in
        ``stoika.analysis.variability_analysis.application``), the
        FVA snap floor, and the validator's
        ``DEFAULT_VALIDATION_FEASIBILITY_TOLERANCE`` / ``DEFAULT_BINARY_VAR_TOLERANCE``
        / ``DEFAULT_FLUX_ACTIVITY_VALIDATION_THRESHOLD`` (all 1e-8).
        Previously 1e-9 (LP precision); the 2026-05-12 mismatch
        diagnostic showed reactions with ``fmin`` between 1e-9 and 1e-8
        (LP noise band but operationally inactive at the biological
        activity threshold) were entering the MIN scan pool and burning
        ~480 s of per-probe MILP budget each before defaulting to
        ``Undefined``. Tightening to 1e-8 routes them to
        ``always_absent`` upfront, dropping the Phase 1 scan pool by
        roughly the count of border-band reactions on iML1515-class
        TFBA — typically dozens to low hundreds.

        A reaction enters ``forward_only_present`` only if its FVA min is
        STRICTLY greater than ``+threshold``; symmetric for reverse.

    Returns
    -------
    FVAEnvelopeClassification

    Notes
    -----
    Reactions for which FVA data is unavailable end up in ``no_fva_data``;
    callers should treat those as undecided (defer to MILP scan).

    """
    out = FVAEnvelopeClassification()

    for rid in reaction_ids:
        try:
            rxn = model.reactions.get_by_id(rid)
        except KeyError:
            out.no_fva_data.append(rid)
            continue

        thermo = getattr(rxn, "thermo", {}) or {}
        fmin = thermo.get("fva_flux_min")
        fmax = thermo.get("fva_flux_max")

        if fmin is None or fmax is None:
            out.no_fva_data.append(rid)
            continue

        try:
            fmin = float(fmin)
            fmax = float(fmax)
        except (TypeError, ValueError):
            out.no_fva_data.append(rid)
            continue

        if fmin > threshold:
            out.forward_only_present.append(rid)
        elif fmax < -threshold:
            out.reverse_only_present.append(rid)
        elif abs(fmin) <= threshold and abs(fmax) <= threshold:
            out.always_absent.append(rid)
        else:
            out.undecided.append(rid)

    logger.info(out.summary_string())
    return out


def order_by_metabolite_jaccard(
    model: BaseMetabolicModel,
    reaction_ids: list[str],
    *,
    hub_metabolite_fraction: float = 0.05,
    hub_metabolite_overrides: list[str] | None = None,
    min_metabolites_per_reaction: int = 1,
) -> list[str]:
    """
    Reorder reactions so that adjacent IDs share substrate-specific machinery.

    Builds, for each reaction, a SET of metabolite IDs it touches with hub
    cofactors filtered out, then orders the reactions via single-linkage
    hierarchical clustering on Jaccard distance. The resulting order
    surfaces topologically coherent groups — pathway-shaped clusters of
    reactions sharing rare metabolites — to adjacent positions, so that
    when the caller chunks them into fixed-size groups (e.g. for
    Dorfman group testing), each group is biologically homogeneous and
    therefore much more likely to yield a decisive group-MILP verdict
    instead of recursing all the way to singletons.

    Hub-cofactor filtering
    ----------------------
    Metabolites participating in more than ``hub_metabolite_fraction``
    (default 5%) of the reactions in the input list are treated as hubs
    and removed from every reaction's signature. Without this filter,
    every reaction would be "similar" to every other reaction via shared
    ATP / H2O / H+ / NAD / NADH connections, and the clustering would
    produce one giant homogeneous blob.

    Override the auto-detected hub list with ``hub_metabolite_overrides``
    if you have curated knowledge of which compartmentalised cofactors to
    treat as hubs (e.g. ``['atp_c', 'adp_c', 'h_c', 'h2o_c', 'pi_c']``).
    Overrides ADD to the auto-detected list, they don't replace it.

    Parameters
    ----------
    model : BaseMetabolicModel
        Model exposing ``reactions.get_by_id`` and per-reaction
        ``metabolites`` mapping.
    reaction_ids : list[str]
        Reactions to order. Reactions not found in the model are silently
        dropped from the output.
    hub_metabolite_fraction : float
        Threshold above which a metabolite is treated as a connectivity hub
        (default 0.05 = 5%). Set to 1.0 to disable adaptive hub detection.
    hub_metabolite_overrides : list[str], optional
        Additional metabolite IDs to treat as hubs regardless of
        connectivity.
    min_metabolites_per_reaction : int
        Reactions whose hub-filtered metabolite set is smaller than this
        end up at the END of the output list, in their original order.
        These reactions can't be meaningfully clustered (e.g. a transport
        with only ATP+ADP and no specific substrate), so we don't try.

    Returns
    -------
    list[str]
        Reordered list of reaction IDs. Length equals
        ``len([rid for rid in reaction_ids if rid in model.reactions])``.

    Notes
    -----
    Cost: building per-reaction sets is O(|R| · k̄) where k̄ is the average
    metabolite count per reaction (~5). The hierarchical clustering is
    O(|R|² log |R|) for the linkage and O(|R|²) memory for the distance
    matrix. On iML1515 with |R| ≈ 1100 the entire pass runs in a few
    seconds and uses < 10 MB.

    The function is conservative: if SciPy isn't available or any error
    is raised during clustering, it falls back to the input order with a
    warning. A failed clustering pass should never block the workflow.

    """
    if len(reaction_ids) < 2:
        return list(reaction_ids)

    # ---- 1. Build metabolite sets per reaction ----
    rxn_metabolites: dict[str, set[str]] = {}
    for rid in reaction_ids:
        try:
            rxn = model.reactions.get_by_id(rid)
        except KeyError:
            continue
        try:
            rxn_metabolites[rid] = {met.id for met in rxn.metabolites}
        except Exception:
            rxn_metabolites[rid] = set()

    if len(rxn_metabolites) < 2:
        return list(rxn_metabolites.keys())

    # ---- 2. Detect hub metabolites adaptively ----
    n_rxns = len(rxn_metabolites)
    metabolite_freq: dict[str, int] = {}
    for s in rxn_metabolites.values():
        for m in s:
            metabolite_freq[m] = metabolite_freq.get(m, 0) + 1
    hub_threshold = max(2, int(hub_metabolite_fraction * n_rxns))
    hubs: set[str] = {m for m, c in metabolite_freq.items() if c > hub_threshold}
    if hub_metabolite_overrides:
        hubs |= set(hub_metabolite_overrides)

    if hubs:
        logger.info(
            "[Jaccard-Order] Filtering %d hub metabolites "
            "(participate in >%d/%d reactions): %s%s",
            len(hubs),
            hub_threshold,
            n_rxns,
            sorted(list(hubs))[:8],
            "..." if len(hubs) > 8 else "",
        )

    # ---- 3. Filter and split into clusterable / unclusterable ----
    filtered_sets: dict[str, set[str]] = {}
    unclusterable: list[str] = []
    for rid, mset in rxn_metabolites.items():
        signature = mset - hubs
        if len(signature) >= min_metabolites_per_reaction:
            filtered_sets[rid] = signature
        else:
            unclusterable.append(rid)

    if len(filtered_sets) < 2:
        # Nothing meaningful to cluster — preserve input order.
        return list(rxn_metabolites.keys())

    # ---- 4. Hierarchical clustering on Jaccard distance ----
    try:
        import numpy as _np
        from scipy.cluster.hierarchy import leaves_list, linkage
        from scipy.spatial.distance import squareform

        rids_sorted = sorted(filtered_sets.keys())
        n = len(rids_sorted)
        # Condensed distance vector (upper triangle, row-major)
        dvec = _np.empty(n * (n - 1) // 2, dtype=_np.float32)
        k = 0
        for i in range(n):
            si = filtered_sets[rids_sorted[i]]
            for j in range(i + 1, n):
                sj = filtered_sets[rids_sorted[j]]
                inter = len(si & sj)
                union = len(si | sj)
                # Jaccard distance = 1 - |A∩B|/|A∪B|. Empty union → distance 1
                dvec[k] = 1.0 - (inter / union) if union > 0 else 1.0
                k += 1

        # Single-linkage (also known as "nearest neighbour"): minimum
        # distance between clusters. Produces leaf orderings that put
        # similar reactions adjacent. Ward's would be more compact but
        # requires Euclidean distance; single-linkage works directly on
        # arbitrary distance matrices (Jaccard is non-Euclidean).
        Z = linkage(dvec, method="single")
        leaf_order_local = leaves_list(Z)
        ordered = [rids_sorted[i] for i in leaf_order_local]

        logger.info(
            "[Jaccard-Order] Reordered %d reactions by single-linkage "
            "clustering on Jaccard distance (hub-filtered metabolite sets). "
            "%d reactions appended at end (no clusterable signature).",
            len(ordered),
            len(unclusterable),
        )

        return ordered + unclusterable
    except ImportError:
        logger.warning(
            "[Jaccard-Order] scipy not available; falling back to input order."
        )
        return list(rxn_metabolites.keys())
    except Exception as e:
        logger.warning(
            "[Jaccard-Order] Clustering failed (%s); falling back to input order.",
            e,
        )
        return list(rxn_metabolites.keys())


@dataclass
class EnumerationPreprocessingResult:
    """
    Combined topology + FVA preprocessing for parsimony enumeration.

    Carved out from :func:`persistent_variable_scan` so the exhaustive
    enumeration path in :func:`identify_dimes_exhaustive` /
    :func:`identify_mins_exhaustive` can use the SAME speedups the scan
    already does. Without this, the enumeration MILP throws every reaction
    into its objective and routinely times out on MIN-scale problems
    (~1500 internal reactions on iML1515).

    Attributes
    ----------
    reduced_objective_ids : list[str]
        Reactions that genuinely need MILP enumeration (representatives +
        singletons, minus FVA-pre-classified). Pass this to
        :func:`find_alternative_activity_states` as the objective set.
    pre_classified_active_fwd : set[str]
        FVA proved these are always active in forward direction.
    pre_classified_active_rev : set[str]
        FVA proved these are always active in reverse direction.
    pre_classified_inactive : set[str]
        Always inactive: FVA strict-zero envelope OR null-space-blocked.
    topology_result : TopologyPreprocessResult or None
        Subset structure for post-enumeration expansion (subset members
        inherit their representative's classification).
    fva_classification : FVAEnvelopeClassification or None
    original_count : int
        Size of the input objective set, for diagnostics.

    """

    reduced_objective_ids: list[str] = field(default_factory=list)
    pre_classified_active_fwd: set[str] = field(default_factory=set)
    pre_classified_active_rev: set[str] = field(default_factory=set)
    pre_classified_inactive: set[str] = field(default_factory=set)
    topology_result: TopologyPreprocessResult | None = None
    fva_classification: FVAEnvelopeClassification | None = None
    original_count: int = 0

    @property
    def num_pre_classified_active(self) -> int:
        return len(self.pre_classified_active_fwd) + len(self.pre_classified_active_rev)

    @property
    def num_pre_classified_inactive(self) -> int:
        return len(self.pre_classified_inactive)

    @property
    def num_pre_classified(self) -> int:
        return self.num_pre_classified_active + self.num_pre_classified_inactive

    def summary_string(self) -> str:
        n_topo_subsets = (
            len(self.topology_result.subsets) if self.topology_result else 0
        )
        n_topo_blocked = (
            len(self.topology_result.blocked_reactions) if self.topology_result else 0
        )
        return (
            f"EnumerationPreprocessing: "
            f"{self.original_count} reactions → "
            f"{len(self.reduced_objective_ids)} need MILP "
            f"({(1 - len(self.reduced_objective_ids) / max(1, self.original_count)) * 100:.1f}%"
            f" reduction) | "
            f"FVA-pre: {self.num_pre_classified_active} always_active, "
            f"{self.num_pre_classified_inactive} always_inactive | "
            f"Topology: {n_topo_blocked} blocked, {n_topo_subsets} subsets"
        )


def preprocess_for_enumeration(
    thermo_model: BaseMetabolicModel,
    objective_reaction_ids: list[str],
    *,
    use_topology: bool = True,
    use_fva_pre: bool = True,
    fva_threshold: float = 1e-9,
) -> EnumerationPreprocessingResult:
    """
    Reduce a parsimony-enumeration objective set to reactions needing MILP.

    Mirrors the preprocessing already done by
    :func:`persistent_variable_scan` (topology preprocessing + FVA-envelope
    pre-classification) so the exhaustive-enumeration path can also benefit.

    The returned ``reduced_objective_ids`` is a STRICT subset of the input.
    Pre-classified and subset-folded reactions are excluded — they will be
    re-attached to each enumeration alternative downstream via
    :func:`expand_subset_classifications`-style expansion.

    Parameters
    ----------
    thermo_model : BaseMetabolicModel
        Model providing reaction metadata and (if FVA was run upstream)
        per-reaction ``thermo["fva_flux_min/max"]``.
    objective_reaction_ids : list[str]
        Reactions originally targeted by the parsimony enumeration (all
        exchanges for DIME, all internals for MIN).
    use_topology : bool, default True
        Run null-space topology preprocessing (blocked + enzyme subsets).
    use_fva_pre : bool, default True
        Run FVA-envelope pre-classification (strict-sign reactions get a
        free classification with no MILP). Does nothing when no FVA data is
        attached to the model.
    fva_threshold : float, default 1e-9
        Strict-sign cutoff for FVA pre-classification.

    Returns
    -------
    EnumerationPreprocessingResult
        Reduced objective set + pre-classified buckets for downstream
        re-attachment.

    """
    original_count = len(objective_reaction_ids)
    pool: list[str] = list(objective_reaction_ids)

    # 1) Topology preprocessing: blocked reactions + enzyme subsets.
    topology_result: TopologyPreprocessResult | None = None
    if use_topology:
        try:
            topology_result = preprocess_topology(thermo_model, pool)
            pool = list(topology_result.scan_pool_ids)
            logger.info(topology_result.summary_string())
        except Exception as e:
            logger.warning(
                "[ENUM-PREP] Topology preprocessing failed (%s); "
                "continuing without it.",
                e,
            )
            topology_result = None

    # 2) FVA-envelope pre-classification (uses fva_flux_min/max stored on
    #    rxn.thermo by the upstream FVA pass; does nothing when unavailable).
    fva_classification: FVAEnvelopeClassification | None = None
    pre_classified_active_fwd: set[str] = set()
    pre_classified_active_rev: set[str] = set()
    pre_classified_inactive: set[str] = set()

    if use_fva_pre:
        try:
            fva_classification = classify_from_fva_envelope(
                thermo_model, pool, threshold=fva_threshold
            )
            pre_classified_active_fwd = set(fva_classification.forward_only_present)
            pre_classified_active_rev = set(fva_classification.reverse_only_present)
            pre_classified_inactive = set(fva_classification.always_absent)
            logger.info(fva_classification.summary_string())

            if fva_classification.num_pre_classified > 0:
                excluded = (
                    pre_classified_active_fwd
                    | pre_classified_active_rev
                    | pre_classified_inactive
                )
                pool = [r for r in pool if r not in excluded]
        except Exception as e:
            logger.warning(
                "[ENUM-PREP] FVA-envelope pre-classification failed (%s); "
                "continuing without it.",
                e,
            )
            fva_classification = None

    # Topology-blocked reactions count as always-inactive too. They were
    # already excluded from the topology scan_pool, but we record them
    # explicitly so downstream knows to mark them inactive in every
    # enumeration alternative.
    if topology_result is not None:
        pre_classified_inactive |= set(topology_result.blocked_reactions)

    return EnumerationPreprocessingResult(
        reduced_objective_ids=pool,
        pre_classified_active_fwd=pre_classified_active_fwd,
        pre_classified_active_rev=pre_classified_active_rev,
        pre_classified_inactive=pre_classified_inactive,
        topology_result=topology_result,
        fva_classification=fva_classification,
        original_count=original_count,
    )


def expand_subset_classifications(
    rep_classification: dict[str, str],
    result: TopologyPreprocessResult,
) -> dict[str, str]:
    """
    Propagate a representative's classification to every subset member.

    Parameters
    ----------
    rep_classification : dict[str, str]
        Classification dict keyed by reaction ID (typically the output of the
        MILP scan, which only processed representatives and singletons).
        Values are one of {"always_present", "always_absent", "optional",
        "undefined"}.
    result : TopologyPreprocessResult
        The preprocessing result used to derive the reduced scan pool.

    Returns
    -------
    dict[str, str]
        Expanded classification covering every reaction in the original
        ``objective_reaction_ids``: blocked reactions are added as
        ``always_absent``, and each member of an enzyme subset inherits the
        representative's classification.

    """
    expanded = dict(rep_classification)

    # Blocked reactions: always_absent
    for rid in result.blocked_reactions:
        expanded[rid] = "always_absent"

    # Propagate representative → members
    for rep_rid, members in result.members_of.items():
        cls = expanded.get(rep_rid)
        if cls is None:
            logger.warning(
                "expand_subset_classifications: representative %s has no "
                "classification; leaving subset members unclassified.",
                rep_rid,
            )
            continue
        for member_rid in members:
            expanded[member_rid] = cls

    return expanded
