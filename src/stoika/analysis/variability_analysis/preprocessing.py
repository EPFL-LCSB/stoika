# File: src/stoika/analysis/variability_analysis/preprocessing.py
"""
Topology- and structure-driven preprocessing for Flux Variability Analysis.

Variability analysis on a TFBA-equipped genome-scale model is dominated by
the cost of solving 2N MILPs (one per direction per reaction) — for iML1515
that's ~5400 MILPs at ~1–10s each. Most of those LPs are predictable from
the network's stoichiometric structure alone, with no MILP work needed.

This module collects the safe, sound preprocessing steps applied *before*
the FVA worker pool spins up:

1. **Structurally blocked reactions** — null-space-blocked reactions have
   envelope ``[0, 0]``. (Also catches the rare ``lb == ub`` fixed-flux case.)
2. **Enzyme subsets (fully coupled)** — when ``v_i = c_i · v_rep`` holds in
   every steady-state flux, FVA on the representative determines the entire
   subset's envelopes via ``[c_i·min_rep, c_i·max_rep]`` (sign-flipped if
   ``c_i < 0``). This is the dominant win for genome-scale models — linear
   biosynthesis chains, transport relays, and central-carbon spurs all
   collapse to a single representative.
3. **Connected-component decomposition** — informational only; rare in
   genome-scale models because shared cofactors (ATP/H2O/NADH) glue almost
   everything into one component, but logged so the operator knows.
4. **Bound propagation through mass balance** — for each metabolite row of
   ``S``, ``Σ s_ij · v_j = 0`` plus current bounds gives a tighter
   interval on each ``v_j``. Iterated to fixed point, this can prove that
   some envelopes are strict-sign or zero without an LP.

Soundness
---------
All four steps are *exact*: they preserve every feasible flux distribution
of the underlying model. Steps (1) and (2) follow from the null space of
``S`` alone — they hold for any subset of the steady-state flux cone,
including the TFBA-feasible subset. Step (4) is interval arithmetic on the
mass-balance equality and so is also exact.

What this module does NOT do
----------------------------
- **F2C2 partial / directional coupling** (Larhlimi et al.) — needs
  per-pair LPs or the full set of FVA optimal flux vectors. The current
  worker contract returns scalars only. Marked as a future extension; the
  scaffold for ratio-based propagation already covers fully-coupled (the
  case that gives the biggest saving on metabolic-scale models).

References
----------
- Pfeiffer, Sánchez-Valdenebro, Nuño, Montero, Schuster (1999).
  *METATOOL: for studying metabolic networks.* Bioinformatics.
- Burgard, Nikolaev, Schilling, Maranas (2004). *Flux coupling analysis of
  genome-scale metabolic network reconstructions.* Genome Research.
- Schuster, Hilgetag (1994). *On elementary flux modes in biochemical
  reaction systems at steady state.* J. Biol. Syst.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import logging
import math
from typing import TYPE_CHECKING

import numpy as np

from stoika.analysis.topology import (
    TopologyPreprocessResult,
    preprocess_topology,
)

if TYPE_CHECKING:
    from stoika.core.base_metabolic_model import BaseMetabolicModel

logger = logging.getLogger(__name__)

# Tolerance for declaring a bound "effectively at zero". Matches the
# default FVA solver feasibility tolerance (1e-9).
DEFAULT_ZERO_BOUND_TOL = 1e-9
# Maximum number of bound-propagation sweeps. Each sweep is O(R · k̄)
# (k̄ ≈ 5 metabolites/reaction). On iML1515 this saturates well under 5.
DEFAULT_BOUND_PROP_MAX_SWEEPS = 8
# Minimum tightening per round (in absolute flux units) to count as
# progress. Below this, fixed point is declared.
DEFAULT_BOUND_PROP_PROGRESS_TOL = 1e-7


@dataclass
class FVAPreprocessingResult:
    """Outcome of FVA preprocessing on a flux-variable target list.

    Attributes
    ----------
    reduced_targets : list[str]
        Reactions that genuinely require a solver call. This is the input
        target list minus blocked, fixed-flux, and non-representative
        subset members.
    inferred_envelopes : dict[str, tuple[float, float]]
        Reactions whose ``[min, max]`` envelope is determined without a
        solver call: blocked → ``(0, 0)``, fixed-flux → ``(lb, ub)``.
    subset_propagation : dict[str, tuple[str, float]]
        For every non-representative subset member, the pair
        ``(representative_id, coupling_ratio)``. After the FVA worker pool
        returns, the representative's envelope is multiplied by the ratio
        (with sign-aware bound flip) to recover the member's envelope.
    topology_result : TopologyPreprocessResult | None
        Raw output of null-space topology preprocessing.
    n_components : int
        Number of weakly-connected components of the bipartite reaction–
        metabolite graph, restricted to non-blocked reactions. Mostly
        diagnostic — genome-scale models almost always have ``1``.
    propagated_bounds : dict[str, tuple[float, float]]
        Tighter ``(lb, ub)`` proven by mass-balance bound propagation,
        keyed by reaction id. May identify additional always-active or
        strict-sign reactions that weren't caught by topology alone.
        Empty when bound propagation is disabled.
    original_count : int
    """

    reduced_targets: list[str] = field(default_factory=list)
    inferred_envelopes: dict[str, tuple[float, float]] = field(default_factory=dict)
    subset_propagation: dict[str, tuple[str, float]] = field(default_factory=dict)
    topology_result: TopologyPreprocessResult | None = None
    n_components: int = 0
    propagated_bounds: dict[str, tuple[float, float]] = field(default_factory=dict)
    original_count: int = 0

    @property
    def n_inferred(self) -> int:
        return len(self.inferred_envelopes)

    @property
    def n_propagated(self) -> int:
        return len(self.subset_propagation)

    @property
    def reduction_ratio(self) -> float:
        if self.original_count == 0:
            return 0.0
        return 1.0 - len(self.reduced_targets) / self.original_count

    def summary_string(self) -> str:
        n_topo_subsets = (
            len(self.topology_result.subsets) if self.topology_result else 0
        )
        n_topo_blocked = (
            len(self.topology_result.blocked_reactions)
            if self.topology_result
            else 0
        )
        return (
            f"FVAPreprocessing: {self.original_count} reactions → "
            f"{len(self.reduced_targets)} need a solver call "
            f"({self.reduction_ratio * 100:.1f}% reduction) | "
            f"inferred={self.n_inferred} (blocked+fixed) | "
            f"subset_propagated={self.n_propagated} from {n_topo_subsets} subsets | "
            f"topo_blocked={n_topo_blocked} | components={self.n_components}"
        )


# ---------------------------------------------------------------------------
# Helpers — each one is independently testable.
# ---------------------------------------------------------------------------


def _classify_fixed_and_blocked(
    model: "BaseMetabolicModel",
    reaction_ids: list[str],
    *,
    zero_tol: float = DEFAULT_ZERO_BOUND_TOL,
) -> dict[str, tuple[float, float]]:
    """Catch reactions whose envelope is fully determined by their bounds.

    Two cases:
    - ``lb == ub`` (fixed-flux): envelope is ``(lb, ub)`` exactly, no LP.
    - ``|lb| < tol AND |ub| < tol``: envelope is ``(0, 0)``.

    Both are handled here uniformly and don't require any solver work.
    The null-space-blocked set is detected separately by
    :func:`preprocess_topology` and merged into the result by the caller.
    """
    inferred: dict[str, tuple[float, float]] = {}
    for rid in reaction_ids:
        try:
            rxn = model.reactions.get_by_id(rid)
        except KeyError:
            continue
        lb = float(rxn.lower_bound)
        ub = float(rxn.upper_bound)
        if not math.isfinite(lb) or not math.isfinite(ub):
            continue
        # Fixed flux (within tolerance): envelope is the singleton {lb}.
        if abs(ub - lb) < zero_tol:
            mid = 0.5 * (lb + ub)
            inferred[rid] = (mid, mid)
            continue
        # Both bounds at zero: envelope is {0}.
        if abs(lb) < zero_tol and abs(ub) < zero_tol:
            inferred[rid] = (0.0, 0.0)
    return inferred


def compute_subset_envelope(
    rep_envelope: tuple[float | None, float | None],
    coupling_ratio: float,
) -> tuple[float | None, float | None]:
    """Propagate a representative's envelope to a coupled member.

    For ``v_member = c · v_rep``:
    - ``c > 0`` preserves orientation: ``[c·min_rep, c·max_rep]``.
    - ``c < 0`` flips orientation: ``[c·max_rep, c·min_rep]``.

    ``None`` entries (worker timeouts, infeasibility) propagate to ``None``
    on the corresponding member endpoint.
    """
    rmin, rmax = rep_envelope
    if coupling_ratio >= 0:
        new_min = None if rmin is None else coupling_ratio * rmin
        new_max = None if rmax is None else coupling_ratio * rmax
        return new_min, new_max
    # Negative ratio flips the bounds.
    new_min = None if rmax is None else coupling_ratio * rmax
    new_max = None if rmin is None else coupling_ratio * rmin
    return new_min, new_max


def expand_subset_envelopes(
    rep_envelopes: dict[str, tuple[float | None, float | None]],
    subset_propagation: dict[str, tuple[str, float]],
) -> dict[str, tuple[float | None, float | None]]:
    """Inflate a representative-only envelope dict to cover every member."""
    expanded = dict(rep_envelopes)
    for member_id, (rep_id, ratio) in subset_propagation.items():
        rep_env = rep_envelopes.get(rep_id)
        if rep_env is None:
            # The representative wasn't in the result dict (perhaps the rep
            # itself was inferred via blocked/fixed). Fall through to None.
            expanded.setdefault(member_id, (None, None))
            continue
        expanded[member_id] = compute_subset_envelope(rep_env, ratio)
    return expanded


# ---------------------------------------------------------------------------
# Connected-component decomposition (rxn–met bipartite graph).
# ---------------------------------------------------------------------------


def compute_connected_components(
    model: "BaseMetabolicModel",
    reaction_ids: list[str] | None = None,
    *,
    exclude_reactions: set[str] | None = None,
) -> list[list[str]]:
    """Weakly-connected components on the bipartite reaction–metabolite graph.

    Two reactions are in the same component iff they share a metabolite (or
    are connected via a chain of shared metabolites). Reactions in
    ``exclude_reactions`` (typically blocked) are dropped before the BFS so
    they don't artificially merge components through dead-end metabolites.

    Returns a list of lists of reaction IDs, one per component, in
    descending size order. For genome-scale cell models there is almost
    always a single huge component (cofactor hubs glue everything together).
    """
    excluded = set(exclude_reactions or ())

    # Build adjacency: rxn → metabolite ids; metabolite → rxn ids.
    rxn_to_mets: dict[str, set[str]] = {}
    met_to_rxns: dict[str, set[str]] = {}

    target_ids = reaction_ids or [r.id for r in model.reactions]
    for rid in target_ids:
        if rid in excluded:
            continue
        try:
            rxn = model.reactions.get_by_id(rid)
        except KeyError:
            continue
        m_ids = {met.id for met in rxn.metabolites}
        if not m_ids:
            continue
        rxn_to_mets[rid] = m_ids
        for mid in m_ids:
            met_to_rxns.setdefault(mid, set()).add(rid)

    visited: set[str] = set()
    components: list[list[str]] = []
    for seed in rxn_to_mets:
        if seed in visited:
            continue
        # BFS from seed across the bipartite graph.
        frontier = [seed]
        component: list[str] = []
        while frontier:
            rid = frontier.pop()
            if rid in visited:
                continue
            visited.add(rid)
            component.append(rid)
            for mid in rxn_to_mets.get(rid, ()):
                for neighbour in met_to_rxns.get(mid, ()):
                    if neighbour not in visited:
                        frontier.append(neighbour)
        component.sort()
        components.append(component)

    components.sort(key=len, reverse=True)
    return components


# ---------------------------------------------------------------------------
# Mass-balance bound propagation (interval arithmetic on Sv = 0).
# ---------------------------------------------------------------------------


def propagate_bounds_via_mass_balance(
    model: "BaseMetabolicModel",
    *,
    initial_bounds: dict[str, tuple[float, float]] | None = None,
    max_sweeps: int = DEFAULT_BOUND_PROP_MAX_SWEEPS,
    progress_tol: float = DEFAULT_BOUND_PROP_PROGRESS_TOL,
) -> dict[str, tuple[float, float]]:
    """Tighten reaction bounds using mass-balance interval arithmetic.

    For every metabolite row ``Σ s_ij · v_j = 0``, fix all but one reaction
    at its current ``[lb, ub]`` interval and solve for the remaining
    reaction's interval. The new bound is the intersection of the original
    bound with the mass-balance-implied bound. Iterating to fixed point
    propagates tightening through chains.

    This is correct (every steady-state flux satisfies Sv=0) but
    intentionally weak — it never invents constraints, just enforces ones
    already implicit in the stoichiometry. On metabolic-scale networks it
    typically reduces by a few percent and proves a handful of additional
    ``[0, 0]`` envelopes; the value depends heavily on how loose the input
    ``rxn.lower_bound`` / ``rxn.upper_bound`` already are.

    Parameters
    ----------
    model : BaseMetabolicModel
    initial_bounds : dict, optional
        Override the model's per-reaction bounds. Keys not present fall
        back to ``rxn.lower_bound``/``rxn.upper_bound``.
    max_sweeps : int
        Hard cap on iterations. Default 8 is usually 2–3× what's needed.
    progress_tol : float
        If no bound moves by more than this in a sweep, declare fixed point.

    Returns
    -------
    dict[str, tuple[float, float]]
        ``{reaction_id: (lb, ub)}`` for reactions whose bound was actually
        tightened (relative to the input). Untouched reactions are absent.

    Notes
    -----
    Infinite bounds (``±inf``) participate correctly in the interval
    arithmetic — they simply contribute infinite endpoints, which the
    intersection later clips back to finite values where possible.
    """
    # Build a working bounds map for every reaction that participates in S.
    bounds: dict[str, list[float]] = {}
    rxn_objs: dict[str, "object"] = {}
    for rxn in model.reactions:
        rid = rxn.id
        rxn_objs[rid] = rxn
        if initial_bounds and rid in initial_bounds:
            lb, ub = initial_bounds[rid]
        else:
            lb = float(rxn.lower_bound)
            ub = float(rxn.upper_bound)
        bounds[rid] = [lb, ub]

    original_bounds = {rid: tuple(b) for rid, b in bounds.items()}

    # Build per-metabolite participation: list of (rid, stoich) tuples.
    met_to_terms: dict[str, list[tuple[str, float]]] = {}
    for rxn in model.reactions:
        for met, stoich in rxn.metabolites.items():
            if abs(stoich) < 1e-15:
                continue
            met_to_terms.setdefault(met.id, []).append((rxn.id, float(stoich)))

    def _scaled_bounds(lb: float, ub: float, factor: float) -> tuple[float, float]:
        # Bounds of factor * v where v ∈ [lb, ub].
        if factor >= 0:
            return factor * lb, factor * ub
        return factor * ub, factor * lb

    sweeps_done = 0
    for sweep in range(1, max_sweeps + 1):
        sweeps_done = sweep
        max_delta = 0.0

        for met_id, terms in met_to_terms.items():
            if len(terms) < 2:
                # Single-reaction metabolite is a dead-end — its only
                # consistent flux is zero. Tighten the lone reaction.
                rid, s = terms[0]
                lb, ub = bounds[rid]
                # s · v = 0 → v = 0 (assuming s ≠ 0).
                new_lb = max(lb, 0.0)
                new_ub = min(ub, 0.0)
                if new_lb > new_ub:
                    # Infeasible cone — leave bounds alone, downstream
                    # solver will catch it.
                    continue
                if abs(new_lb - lb) > progress_tol or abs(new_ub - ub) > progress_tol:
                    bounds[rid] = [new_lb, new_ub]
                    max_delta = max(max_delta, abs(new_lb - lb), abs(new_ub - ub))
                continue

            # General case: for each reaction j touching this met, the
            # remaining sum Σ_{k≠j} s_k v_k = -s_j v_j. Solve for v_j's
            # implied bounds, intersect with current bounds.
            # Sum the row's contributions ONCE, then recover each reaction's
            # "everything except me" by subtracting its own term. The
            # straightforward version re-summed the whole row for every
            # reaction in it, which is quadratic in the metabolite's degree and
            # was the single largest cost in FVA preprocessing -- 15.7 million
            # interval scalings on iJO1366 alone. Infinite endpoints cannot be
            # subtracted, so they are carried as COUNTS: a partial sum is finite
            # exactly when no infinite contribution remains once this reaction's
            # own is removed.
            row_lo = row_hi = 0.0
            n_lo_inf = n_hi_inf = 0
            contribs: list[tuple[float, float]] = []
            for rid_k, s_k in terms:
                lb_k, ub_k = bounds[rid_k]
                c_lo, c_hi = _scaled_bounds(lb_k, ub_k, s_k)
                contribs.append((c_lo, c_hi))
                if math.isinf(c_lo):
                    n_lo_inf += 1
                else:
                    row_lo += c_lo
                if math.isinf(c_hi):
                    n_hi_inf += 1
                else:
                    row_hi += c_hi

            for j, (rid_j, s_j) in enumerate(terms):
                if abs(s_j) < 1e-15:
                    continue
                c_lo_j, c_hi_j = contribs[j]
                if math.isinf(c_lo_j):
                    lo_sum, lo_finite = row_lo, n_lo_inf - 1 == 0
                else:
                    lo_sum, lo_finite = row_lo - c_lo_j, n_lo_inf == 0
                if math.isinf(c_hi_j):
                    hi_sum, hi_finite = row_hi, n_hi_inf - 1 == 0
                else:
                    hi_sum, hi_finite = row_hi - c_hi_j, n_hi_inf == 0
                # Σ_{k≠j} s_k v_k ∈ [lo_sum, hi_sum] (with finite-flag
                # caveats). The constraint Σ_k s_k v_k = 0 means
                # s_j v_j = -Σ_{k≠j} s_k v_k ∈ [-hi_sum, -lo_sum].
                if not lo_finite:
                    rhs_hi = math.inf
                else:
                    rhs_hi = -lo_sum
                if not hi_finite:
                    rhs_lo = -math.inf
                else:
                    rhs_lo = -hi_sum
                # Divide by s_j (sign-aware).
                implied_lo, implied_hi = _scaled_bounds(rhs_lo, rhs_hi, 1.0 / s_j)

                lb_j, ub_j = bounds[rid_j]
                new_lb = max(lb_j, implied_lo)
                new_ub = min(ub_j, implied_hi)
                if new_lb > new_ub:
                    continue
                d_lb = abs(new_lb - lb_j) if math.isfinite(new_lb) and math.isfinite(lb_j) else 0.0
                d_ub = abs(new_ub - ub_j) if math.isfinite(new_ub) and math.isfinite(ub_j) else 0.0
                if d_lb > progress_tol or d_ub > progress_tol:
                    bounds[rid_j] = [new_lb, new_ub]
                    max_delta = max(max_delta, d_lb, d_ub)

        if max_delta < progress_tol:
            break

    logger.info(
        "Bound propagation: %d sweeps, max final delta below tol after sweep %d.",
        sweeps_done,
        sweeps_done,
    )

    tightened: dict[str, tuple[float, float]] = {}
    for rid, (lb, ub) in bounds.items():
        olb, oub = original_bounds[rid]
        if abs(lb - olb) > progress_tol or abs(ub - oub) > progress_tol:
            tightened[rid] = (lb, ub)
    return tightened


# ---------------------------------------------------------------------------
# F2C2 partial / directional coupling — extension point.
# ---------------------------------------------------------------------------


def detect_partial_coupling_from_flux_vectors(
    flux_vectors: list[dict[str, float]],
    candidate_reactions: list[str],
    *,
    zero_tol: float = DEFAULT_ZERO_BOUND_TOL,
) -> dict[tuple[str, str], str]:
    """Empirically detect coupling relations from a bag of FVA optima.

    Given the *full flux vectors* of every FVA solve (one per direction per
    representative — typically 2N vectors), we can rule out many coupling
    candidates with no extra LPs:

    - If any vector has ``v_i ≠ 0`` while ``v_j = 0``, then ``i`` is NOT
      directionally coupled to ``j`` (``v_j = 0 ⇏ v_i = 0``).
    - If for every vector ``sign(v_i) = sign(v_j)`` (both zero, both +, or
      both −), they may be partially coupled — flag for a tiebreak LP.

    This implements the cheap part of F2C2 (Larhlimi et al. 2012). Without
    flux-vector returns from the worker pool, the function is unreachable;
    the worker contract currently returns scalar objectives. Wiring it up
    requires:

    1. Modify the worker (gurobi/cplex) to optionally return ``v_*`` along
       with the objective value — a few-line change once the ``minmax``
       worker exists.
    2. Extend ``_perform_variability_analysis_on_variables`` to collect
       these vectors when an opt-in flag is on.
    3. Call this function on the collected vectors and a candidate list
       of reaction pairs.

    Until then the function is exposed for tests and as a clearly-marked
    extension point. It does no LP work itself.

    Parameters
    ----------
    flux_vectors : list[dict[str, float]]
        Optimal flux vectors (rxn_id → flux value) from prior LPs.
    candidate_reactions : list[str]
        Reactions to consider; pairs are formed from this list.
    zero_tol : float
        Treat ``|v| < tol`` as zero.

    Returns
    -------
    dict[(rxn_a, rxn_b), str]
        For each pair where the relation can be DEFINITIVELY refuted from
        the witnesses, a label ``"not_directional_a_to_b"`` /
        ``"not_directional_b_to_a"`` / ``"sign_decoupled"``. Pairs that
        survive (no refutation found) are not present in the result —
        those are the candidates that still need an LP tiebreak.
    """
    out: dict[tuple[str, str], str] = {}
    if not flux_vectors or len(candidate_reactions) < 2:
        return out

    # Precompute per-reaction sign histories for fast pairwise checks.
    n = len(flux_vectors)
    sign_hist: dict[str, np.ndarray] = {}
    zero_hist: dict[str, np.ndarray] = {}
    for rid in candidate_reactions:
        s = np.zeros(n, dtype=np.int8)
        z = np.zeros(n, dtype=bool)
        for i, fv in enumerate(flux_vectors):
            v = float(fv.get(rid, 0.0))
            if abs(v) < zero_tol:
                z[i] = True
            elif v > 0:
                s[i] = 1
            else:
                s[i] = -1
        sign_hist[rid] = s
        zero_hist[rid] = z

    for i, ra in enumerate(candidate_reactions):
        sa, za = sign_hist[ra], zero_hist[ra]
        for rb in candidate_reactions[i + 1 :]:
            sb, zb = sign_hist[rb], zero_hist[rb]
            # Directional refutation: ra is NOT directionally coupled to rb
            # if there's some vector with v_a ≠ 0 and v_b = 0.
            a_ne_b_zero = (~za) & zb
            b_ne_a_zero = (~zb) & za
            if a_ne_b_zero.any():
                out[(rb, ra)] = "not_directional_a_to_b"  # b ⇏ a (b zero, a not)
            if b_ne_a_zero.any():
                out[(ra, rb)] = "not_directional_a_to_b"
            # Sign decoupling: opposite non-zero signs in some vector.
            sign_clash = ((sa == 1) & (sb == -1)) | ((sa == -1) & (sb == 1))
            if sign_clash.any():
                out[(ra, rb)] = "sign_decoupled"
    return out


# ---------------------------------------------------------------------------
# Top-level entry point.
# ---------------------------------------------------------------------------


def preprocess_for_fva(
    model: "BaseMetabolicModel",
    reaction_ids: list[str],
    *,
    use_topology: bool = True,
    use_bound_propagation: bool = True,
    use_components: bool = True,
    bound_propagation_max_sweeps: int = DEFAULT_BOUND_PROP_MAX_SWEEPS,
    zero_tol: float = DEFAULT_ZERO_BOUND_TOL,
) -> FVAPreprocessingResult:
    """Run all sound, structure-only preprocessing steps for an FVA target list.

    The output dictates how the orchestrator should build its task pool:
    1. ``reduced_targets`` go to the solver pool (one solve per direction,
       or one combined ``minmax`` solve per representative).
    2. ``inferred_envelopes`` are written straight to the result frame.
    3. After the pool returns, ``subset_propagation`` is used to fill in
       every non-representative member from its representative's envelope
       via :func:`expand_subset_envelopes`.

    All three steps are sound — the resulting envelopes are exactly what
    full FVA would produce on the same model, modulo solver tolerance.

    Parameters
    ----------
    model : BaseMetabolicModel
    reaction_ids : list[str]
        Reactions whose flux envelope the caller wants. Must be a subset of
        ``[r.id for r in model.reactions]``.
    use_topology : bool, default True
        Run null-space topology preprocessing (blocked + enzyme subsets).
    use_bound_propagation : bool, default True
        Run mass-balance bound propagation. Cheap; rarely a noticeable LP
        saving on its own but synergistic with the other steps.
    use_components : bool, default True
        Compute weakly-connected components for diagnostic logging. No
        effect on the reduced target list.
    bound_propagation_max_sweeps : int
        Iteration cap for bound propagation.
    zero_tol : float
        Strict-sign / strict-zero tolerance.
    """
    original_count = len(reaction_ids)

    # --- 1) Bounds-only inference (fixed flux + lb=ub=0 cases) -------------
    inferred = _classify_fixed_and_blocked(model, reaction_ids, zero_tol=zero_tol)

    # --- 2) Optional bound propagation on the full model -------------------
    propagated_bounds: dict[str, tuple[float, float]] = {}
    if use_bound_propagation:
        try:
            propagated_bounds = propagate_bounds_via_mass_balance(
                model, max_sweeps=bound_propagation_max_sweeps
            )
            # If propagation collapsed an envelope to {0} (within tol),
            # treat it as inferred.
            for rid, (lb, ub) in propagated_bounds.items():
                if rid not in inferred and abs(ub - lb) < zero_tol:
                    mid = 0.5 * (lb + ub)
                    inferred[rid] = (mid, mid)
        except Exception as e:
            logger.warning(
                "[FVA-PREP] Bound propagation failed (%s); continuing without it.",
                e,
            )
            propagated_bounds = {}

    # --- 3) Topology preprocessing (blocked + subsets) ---------------------
    topo: TopologyPreprocessResult | None = None
    if use_topology:
        try:
            topo = preprocess_topology(model, reaction_ids)
            for rid in topo.blocked_reactions:
                inferred.setdefault(rid, (0.0, 0.0))
        except Exception as e:
            logger.warning(
                "[FVA-PREP] Topology preprocessing failed (%s); continuing without it.",
                e,
            )
            topo = None

    # --- 4) Compute the reduced target list and the propagation map -------
    reduced_targets: list[str] = []
    subset_propagation: dict[str, tuple[str, float]] = {}

    blocked_set: set[str] = set(topo.blocked_reactions) if topo else set()
    representative_of = topo.representative_of if topo else {}
    coupling_ratios = topo.coupling_ratios if topo else {}

    seen_reps: set[str] = set()
    for rid in reaction_ids:
        if rid in inferred:
            # Already settled by inference — no LP needed.
            continue
        if rid in blocked_set:
            inferred.setdefault(rid, (0.0, 0.0))
            continue
        rep = representative_of.get(rid, rid)
        if rep == rid:
            if rep not in seen_reps:
                reduced_targets.append(rep)
                seen_reps.add(rep)
            continue
        # Non-rep subset member: defer to representative's envelope.
        subset_propagation[rid] = (rep, coupling_ratios.get(rid, 1.0))
        if rep not in seen_reps and rep not in inferred:
            # Make sure the representative gets solved even if the caller
            # only listed members in their target list.
            reduced_targets.append(rep)
            seen_reps.add(rep)

    # --- 5) Components (diagnostic only) -----------------------------------
    n_components = 0
    if use_components:
        try:
            comps = compute_connected_components(
                model, reaction_ids, exclude_reactions=blocked_set
            )
            n_components = len(comps)
        except Exception as e:
            logger.warning(
                "[FVA-PREP] Component decomposition failed (%s); skipping.", e
            )

    result = FVAPreprocessingResult(
        reduced_targets=reduced_targets,
        inferred_envelopes=inferred,
        subset_propagation=subset_propagation,
        topology_result=topo,
        n_components=n_components,
        propagated_bounds=propagated_bounds,
        original_count=original_count,
    )
    logger.info(result.summary_string())
    return result
