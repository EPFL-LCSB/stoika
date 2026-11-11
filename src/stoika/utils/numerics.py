# src/stoika/utils/numerics.py
"""
Numerical constants for stoika.

Two layers, two roles:

1. Modelling constants (this module). Set the scale of the LP/MILP that
   is built. They enter constraint matrices and variable bounds.
2. Solver tolerances (``stoika.solvers.config``). Set how strictly
   the solver enforces feasibility/integrality. They never enter the
   matrix.

Coupling rule the solver layer must respect:

    IntFeasTol · M_j ≤ structural_zero_used_at_callsite      (flux units)

per reaction ``j``, where ``M_j`` is the Big-M actually emitted in that
reaction's flux/use coupling row ``v_f ≤ M_j · FU``. The structural zero
is ``ACTIVITY_WITNESS_EPSILON`` below; it can be overridden per call via
``activity_witness_epsilon`` in
``stoika.analysis.parsimony.reaction_activity.alternative_states``.

Two corrections to the way this rule used to be written here, both of
which change what it asserts:

1. ``M_j`` is the reaction's OWN finite flux bound. ``BIGM`` substitutes
   only when that bound is ±inf (``problem_builder`` lines ~108/118/677/687
   and ``_resolve_effective_flux_bounds``). So ``BIGM`` is a ceiling on
   the fallback, not on ``M_j``, and using it in the rule understates the
   real leak whenever a model ships bounds wider than ``BIGM``.

2. ``BIGM_DG`` does not belong in this rule at all — it is a units error.
   ``BIGM_DG`` bounds ΔG' variables in kJ/mol; the structural zero is a
   flux threshold in mmol/gDW/h. The two are not comparable. The ΔG-side
   coupling (``TD_FEAS_F/B``) carries its own Big-M, and that one is the
   per-reaction FVA-tightened ``final_dg_ub`` / ``−final_dg_lb``, not
   ``BIGM_DG`` either. A ΔG-side integrality leak shows up as a ΔG'
   violation of ``M_F · IntFeasTol`` kJ/mol (measured max ≈ 4.3e-6 on
   e_coli_core, 1.3e-6 on iML1515) — negligible against ΔG' magnitudes in
   the tens-to-hundreds of kJ/mol, and unrelated to activity detection.

HOW BIG ``M_j`` ACTUALLY IS. Re-measured 2026-08-08 on the built TFBA
problem (flux/use rows ``V_FU_COUPLING``/``V_BU_COUPLING``, counting one
row per reaction-direction, medium applied, ``close=all_exchanges``,
``open=secretions_only``):

    model        arrangement     M_j = 1000        M_j = 100      leak
    e_coli_core  M9 glucose      114/137 (83.2 %)  23  (16.8 %)   1.001e-6
    iML1515      M9 glucose     3013/3353 (89.9 %) 340 (10.1 %)   1.001e-6
    e_coli_core  M9 + clamp      0                 137 (100 %)    1.01e-7
    iML1515      M9 + clamp      0                3353 (100 %)    1.01e-7
    iML1515      no medium       3373/3374 (~100 %)  0            1.001e-6

An earlier note here said ``M_j = 1000`` on **100 %** of rows in both
models. The row counts were right; the fractions were not. Under an applied
medium the exchange rows carry the medium's own ±100 bounds, so it is two
decades on ~90 % of rows and one decade on the rest — not "two decades
everywhere". The conclusion survives either way: at M_j = 100 the leak is
still 1.01e-7, ten times the old ε = 1e-8.

``leak`` above = ``M_j · IntFeasTol + FeasibilityTol`` = the largest flux a
reaction can carry while its use-binary reads OFF.

DECISION 2026-08-09 — ε_witness is 1e-8. This SUPERSEDES the 2026-08-08
decision that raised it to 1e-5; that raise was measured on e_coli_core alone
and is wrong on every genome-scale model. The reasoning below is the record of
both, because the 1e-5 argument is internally sound and still fails, and the
way it fails is the useful part.

The 1e-8 → 1e-5 argument was: the coupling rule ``IntFeasTol · M_j ≤ ε``
demands ε > 1.001e-6 on stock BiGG bounds, a 10× margin lands on 1e-5, and the
raise costs nothing because on e_coli_core the attainable-flux band is empty —
every reaction-direction attains exactly 0 or ≥ 1.34 at a 0.8·μ_max lock, five
decades of clear space above ε.

THE EMPTY BAND IS A PROPERTY OF e_coli_core's BIOMASS EQUATION, NOT OF THE
ENGINE. e_coli_core lumps biomass into 16 precursors whose smallest
stoichiometric coefficient is 0.0709. iJO1366 and iML1515 spend 66-68
precursors and reach down to ``btn_c`` at 2e-6 and ``mobd_c`` at 7e-6. A
precursor's pathway carries ``coefficient × μ`` of flux and nothing more, so
those coefficients put real, essential flux in the micromolar decade — exactly
where ε = 1e-5 sits.

Measured (biomass locked at 0.8·μ_max, then max and min v per reaction over
the full TFBA MILP, all solves proven optimal):

    model        directions   in (1e-9, 1e-5]   smallest genuine |v|
    e_coli_core     190              0            0.4442
    iSO783         1740              0            1.729e-5   (1.7× above ε)
    iJO1366        5166             28            2.086954e-6
    iML1515        5424             32            1.845308e-6

iML1515 — the model the manuscript uses and the one every other fix of the last
two days was validated on — was the last to be measured and is the WORST case:
32 directions in the band, every solve proven optimal, none time-limited, and a
floor of 1.845e-6 that is BELOW iJO1366's. Its 32 include four molybdopterin
reactions (MPTAT, MOCOS, CPMPS, MPTS) that iJO1366 does not put in the band.

The 28 on iJO1366 are not noise. They are biotin (BTNtex, BTNt2ipp, DBTS,
BTS5, AOXSr2, AMAOTr, EX_btn_e), lipoate (LIPOS, LIPOCT, OCTNLL),
molybdopterin (MOCDS, MOGDS), Fe-S clusters (I2FE2SR, S2FE2SR), ACP
methylation (EGMEACPR, OGMEACPR, PMEACPE, EPMEACPR, OPMEACPD/S/R, OGMEACPD/S,
MALCOAMT) and methanol (MEOHtrpp, MEOHtex, EX_meoh_e, DM_amob_c). At ε = 1e-5
every one of them reads INACTIVE — including the biotin transporter on a model
where biotin is a biomass precursor. iML1515 carries the same ``btn_c`` = 2e-6
and ``mobd_c`` = 7e-6 coefficients.

The ceiling does NOT slide away with the growth lock, which was the obvious
escape and is refuted: re-maximising the iJO1366 probe set with biomass FIXED
at μ = 2.736 / 0.684 / 0.171 gives smallest attainable 2.087e-6 / 6.17e-6 /
5.85e-6. Below μ_max the network has slack and these reactions can carry MORE
than their biomass demand, so ~2e-6 is a floor across the growth range rather
than a value that shrinks with μ.

So the window for any single global ε is

    ε > 1.001e-6     (leak, unclamped: M_j·IntFeasTol + FeasTol)
    ε < 1.845e-6     (smallest genuine attainable flux, iML1515)
    ε ≠ 1e-6         (measured landmine, below)

— 1.84× wide, with a measured numerical failure point at its lower edge. That
is not a margin. ε = 1e-8 is chosen against the upper constraint, which is the
one whose violation loses biology, and the leak is handled by the levers that
actually remove it rather than by moving the definition of "active" on top of
it.

ε WAS RE-EXAMINED ON 2026-08-09 AND STAYS AT 1e-8. The re-examination was
prompted by the presolve-aggregation hypothesis below: if aggregation had been
dropping the row, the constraint that forced 1e-8 would have been gone. Two
reasons it stays anyway. First, aggregation is not dropping the row — see the
withdrawal below. Second, and independent of it, the binding constraint on ε is
the UPPER one, the 1.845e-6 smallest genuine attainable flux, and no solver
parameter moves that: it is set by iML1515's biomass coefficients. Nothing
about presolve, aggregation or the Big-M leak can buy room above it.

AND THE LEAK IS NOT ACTUALLY AN ARGUMENT FOR A LARGER ε, because ε is not what
causes it.

THE PRESOLVE-AGGREGATION STORY IS WITHDRAWN — RE-MEASURED 2026-08-09, IT DOES
NOT REPRODUCE. An earlier revision of this note reported that Gurobi's presolve
aggregation substitutes the tiny ε coefficient away and drops the witness row,
that ``Aggregate = 0`` restores it at every ε, and that ``solvers/config.py``
should therefore ship ``Aggregate = 0`` on the witness-carrying MILP configs.
That recommendation is NOT taken, because the measurement behind it does not
survive a protocol that can tell "row absent" from "the solver took the other
branch".

The retracted table asked whether the row held *at whatever vertex the solver
happened to return*, with ``NU_r`` pinned to 0 and nothing pinning ``BU_r``. At
such a vertex ``FU_r = 0`` is entirely legal, and it satisfies
``F_r − ε·FU_r ≥ 0`` exactly (``0 ≥ 0``). Scoring those as "not honoured" turns
a branching difference into an apparent enforcement difference — and
``Aggregate`` does change branching.

Re-measured two ways (an unpublished measurement script):

1. ``min_f`` — pin ``NU_r = 0`` AND ``BU_r = 0``, so the partition row forces
   ``FU_r = 1``, then MINIMISE ``F_r``. Probes are screened to those whose
   minimum is 0 without the row, so the row always has something to say. With
   the row, a solver that kept it must report exactly ε and one that dropped it
   must report 0. No tolerance judgement and no vertex choice.
2. ``feasible_point`` — the retracted protocol, reproduced, with ``FU_r = 0``
   outcomes reported separately rather than scored as failures.

    protocol         Aggregate    ε=1e-8   ε=1e-6   ε=1e-5   model
    min_f            1 (default)   20/20    20/20    20/20   e_coli_core
    min_f            0             20/20    20/20    20/20   e_coli_core
    min_f            1 (default)    8/8      8/8      8/8    iML1515
    min_f            0              8/8      8/8      8/8    iML1515
    feasible_point   either        0 dropped in every arm; the whole shortfall
                                   is FU_r = 0, which satisfies the row

ZERO rows dropped, in any arm, on either model, at any ε, with aggregation on
or off. ``min F_r`` returns exactly ε wherever the row is present and exactly 0
wherever it is not, so the row is in the problem the solver actually answers.

The other plausible explanation was checked and refuted too. The production call
site passes ``update_problem=False`` on the forward row (it batch-commits on the
reverse one), which would leave the row uncommitted if Gurobi needed an explicit
``update()``. It does not — ``optimize()`` updates implicitly. Measured on five
e_coli_core probes across ``Aggregate`` ∈ {1, 0} × ``update_problem`` ∈
{True, False}: ``min F_r`` = 1e-8 in all twenty cells.

AND ``Aggregate = 0`` IS NOT FREE. Medians over repeated solves of the built
TFBA problem, shipped config otherwise:

    solve               e_coli_core (7 reps)       iML1515 (3 reps)
    MILP max biomass    0.142 → 0.132 s (0.93x)    3.683 →  9.873 s (2.68x)
    MILP max Σ NU       0.245 → 0.234 s (0.96x)   15.785 → 20.671 s (1.31x)
    LP   max biomass    0.014 → 0.015 s (1.07x)    1.198 →  1.397 s (1.17x)

Noise on the toy model, 1.3x–2.7x on the genome-scale one. And
``SolverConfig.get_solver_params`` applies ``solver_specific_params``
regardless of ``is_milp``, so the cost would not even have been confined to the
witness-carrying problems. A 2.7x tax on every genome-scale MILP, to fix
something measurement says is not broken, is not a trade worth making. If the
phenomenon is ever reproduced under a protocol that pins ``FU``, this is the
paragraph to reopen.

The 1e-6 landmine below thereby loses its proposed explanation. It had been
attributed to ε sitting exactly where the coefficient is marginal for
aggregation; with aggregation not dropping the row at 1e-6 either, that story
has no support. The landmine itself is unchanged — it was measured
independently — it is simply still unexplained.

ε = 1e-6 is a MEASURED LANDMINE regardless. At exactly 1e-6, and nowhere else
on a 12-point grid from 1e-8 to 1e-4, the shipped config returns a wrong z*
labelled "optimal" for ``max Σ NU`` on e_coli_core: 36/37/36 unclamped and
29/34/29 clamped across three Gurobi seeds, versus a true 38 and 35 that
``Presolve=0``, ``NumericFocus=3`` and ``FeasibilityTol=1e-7`` each recover and
that a direct ``Σ NU ≥ 38`` / ``≥ 35`` feasibility test confirms is attainable.
The same ε in a ``formulation="indicator"`` build is fine, so it is an
interaction between ε at 1e-6 as a Big-M matrix coefficient and ``Presolve=2``
+ ``FeasibilityTol=1e-9``. Worth its own investigation; it is not specific to
the witness.

A PER-MODEL ε — ``ε = k · max_j(M_j) · IntFeasTol`` computed from the built
problem — was evaluated and REJECTED. It is well defined and it does adapt,
but not along the axis that binds. Measured ``max_j(M_j)`` on the built TFBA
problem, medium applied, no clamp:

    e_coli_core 1000   iSO783 1000   iJO1366 1000
    iML1515     1000   yeast9 1000   iJN1462 999999

Two distinct values across six models, because 1000 is the BiGG file
convention rather than a property of the organism — so on five of six the
formula is a global constant with extra steps, returning k·1e-6, and k would
have to land inside the same 2.08× window as before. On the sixth it returns
k·1e-3, which is two decades above iSO783's smallest genuine flux and ~50×
above iJN1462's own smallest biomass coefficient (1.8e-5): it would classify
that model's entire trace metabolism inactive. The formula tracks the leak,
which is set by the flux bounds; the constraint that binds is the smallest
genuine flux, which is set by the BIOMASS EQUATION. It has no way to see that,
so where the two conflict it silently picks the wrong side. Its correct role is
the one it already has — the emission-time diagnostic in
``_warn_if_leak_exceeds_epsilon``, which names the widest-M_j reactions and
tells the caller to clamp.

WHAT THE LEAK ACTUALLY COSTS AT ε = 1e-8, measured against the leak-free
``formulation="indicator"`` build — the only available ground truth, since it
emits no Big-M coupling at all. On e_coli_core the Big-M classification
disagrees with it on:

    ε = 1e-8, stock bounds     7 of 74 reactions
    ε = 1e-8, clamped          0 of 74
    ε = 1e-5, stock bounds     1 of 74   (NADTRHD, inside seed noise)
    ε = 1e-5, clamped          0 of 74

That 7-of-74 is the honest, bounded size of the residual defect, and CLAMPING
REMOVES IT ENTIRELY — ``clamp_loaded_bounds`` is already the default in
the reduction workflow (``use_bound_clamp``) and in the dynamic workflow
(``auto_clamp_loaded_bounds``), and it takes M_j to 100 and the leak to 1.01e-7.
Raising ε removes the same 7 by redefining them away, and takes 28 real
reactions with it. The seed reproducibility of the cardinality-locked
classification is genuinely better at 1e-5 (optional = 21/20/21 vs 18/12/15 at
1e-8), which is a real cost of this decision and is the argument for clamping,
not for a higher ε.

Lowering ``IntFeasTol`` remains unavailable: 1e-9 is Gurobi's hard minimum
(``setParam("IntFeasTol", 1e-10)`` raises).

The witness also PINS a use variable to 0 when the direction's bound is ≤ ε, so
ε could silently declare reactions dead. Measured on the built problems of all
six models: ZERO directional bounds lie in ``(1e-9, 1e-5]``, so no ε in that
range pins anything extra. The pinning that does happen is at bound exactly 0
and is correct. Note that ``use_tva_prepass`` writes attainable capacity back
into bounds (blocked below ``tva_prepass_blocked_threshold = 1e-9``), so a
TVA-tightened iJO1366/iML1515 WOULD carry the 28/38 in-band capacities as
bounds — one more reason ε must stay below them.

Matrix conditioning is NOT an argument against raising ε — measured on the
built e_coli_core problem, |coefficient| range:

    whole matrix, big-M build      1.78e-15 … 6.39e3   18.6 decades, ε-independent
    whole matrix, + CC_DGSTD rows  9.86e-27 … 6.39e3   29.8 decades, ε-independent
    flux/use + witness block only  ε … M_max           11 decades at ε=1e-8,
                                                        8 decades at (no clamp, 1e-5),
                                                        7 decades at (clamp, 1e-5)

ε is nowhere near the extremes of the shipped Big-M matrix; the ΔG-side
``TD_FEAS`` rows and the correlated-uncertainty ``CC_DGSTD`` rows are
orders of magnitude worse. Within the coupling block, raising ε NARROWS the
span by one decade per decade.

RESIDUAL EXPOSURE, stated plainly. At ε = 1e-8 the coupling rule is VIOLATED on
stock bounds: a use-binary reading OFF can hold up to 1e-6 mmol/gDW/h of flux,
so "inactive" and "active" overlap on the interval [1e-8, 1.001e-6] and a
reaction sitting there is classified by whichever way the branch-and-bound
search happened to go. That is a real defect and it is not being fixed by the
choice of ε — no ε fixes it, because raising ε above the leak only moves the
overlap onto genuine trace fluxes instead (28 reaction-directions on iJO1366).
What removes it:

  * ``clamp_loaded_bounds`` — leak 1.001e-6 → 1.01e-7, and measured to take the
    e_coli_core disagreement against the indicator build from 7/74 to 0/74;
  * ``formulation="indicator"`` — removes the Big-M coupling entirely, the only
    complete fix;
  * ``IntegralityFocus = 1`` in ``DEFAULT_MILP_CONFIG`` — discourages solutions
    that exploit the tolerance;
  * ``_warn_if_leak_exceeds_epsilon`` — fires at emission time naming the
    widest-M_j reactions. With ε back at 1e-8 this warning now fires on every
    unclamped model. That is correct: the condition it reports is true.
"""

# Effective "infinity" for explicit per-reaction flux caps. BIGM acts only
# as a fallback for reactions whose bounds are explicitly ±inf.
#
# The comment here used to say "the default convention in this codebase is
# |v| ≤ 100 mmol/gDW/h". That is the convention for media definitions, not
# for the models: e_coli_core and iML1515 both ship reactions at the BiGG
# ±1000 default, and measurement found the emitted coupling M_j = 1000 on
# 83.2 % of flux/use rows in e_coli_core and 89.9 % in iML1515 under an
# applied medium (an earlier revision of this comment said 100 %, which is
# only true with no medium applied — the medium's own ±100 exchange bounds
# account for the rest). BIGM therefore does not bound the Big-M that
# actually appears in the matrix — do not reason about integrality leaks
# from this constant. What DOES put every row at BIGM is
# ``utils.model_bounds.clamp_loaded_bounds``. See the coupling rule in the
# module docstring.
BIGM: float = 1.0e2

# Effective "infinity" for ΔG' bounds in kJ/mol. Set wide because
# eQuilibrator-derived data routinely produces reaction ΔG'° magnitudes
# in the hundreds-to-thousands range for lumped polymer / polysaccharide
# / lipopolysaccharide reactions (e.g. GLCP, GLCS1, LIPAHTex, MPTG,
# UDCPDPS), driven by the very negative absolute Δ_f G'° of macromolecular
# substrates. A tight BIGM_DG silently makes the DG variable for those
# reactions infeasible, knocking out otherwise-legitimate flux. See
# docs/legacy_comparison/iML1515_biomass_zero_resolved.md for context.
BIGM_DG: float = 3.0e3

# Larger fallback for reactions whose metabolite count exceeds
# BIGM_DG_LARGE_THRESHOLD (pseudo / polymer / macromolecule reactions
# whose natural ΔG' span scales with the number of metabolites). Used
# by ``_select_bigm_dg`` in problem_builder. Threshold dropped from
# 20→5 because the actual signal is "reaction involves a polymer" not
# "reaction has many metabolites" — small (3–5 met) glycogen / LPS
# reactions can have |Δ_r G'°| > 1000 kJ/mol.
BIGM_DG_LARGE: float = 1.0e4
BIGM_DG_LARGE_THRESHOLD: int = 5  # |reaction.metabolites| above which BIGM_DG_LARGE applies

# Comparison / float-equality tolerance. Used only in ``if a > b + EPSILON``
# style guards. Never enters the constraint matrix as a coefficient.
EPSILON: float = 1.0e-9

# Structural zero for the activity-witness rows ``v_f ≥ ε · FU`` — the
# operational definition of "this reaction is active". It DOES enter the
# constraint matrix as a coefficient, which is why it lives here and not in
# ``solvers.config``.
#
# 1e-8. Raised to 1e-5 on 2026-08-08 and REVERTED on 2026-08-09; the raise was
# measured on e_coli_core only and is wrong on every genome-scale model. Two
# constraints bracket the value, and they do not leave room for a third:
#
#   UPPER (binding). ε must sit below the smallest flux a reaction can
#   genuinely attain, or the witness declares live biology dead. Measured with
#   biomass locked at 0.8·μ_max and max/min v taken per reaction over the full
#   TFBA MILP, the smallest genuine |v| is 2.086954e-6 on iJO1366 — the biotin,
#   lipoate, molybdopterin, Fe-S and ACP-methylation pathways, carrying exactly
#   their biomass demand (btn_c enters biomass at 2e-6). At ε = 1e-5, 28 of
#   iJO1366's 5166 reaction-directions read INACTIVE, the biotin transporter
#   among them. iSO783 clears 1e-5 by only 1.7×. e_coli_core clears it by five
#   decades and is the reason the raise looked free: its lumped 16-precursor
#   biomass equation bottoms out at 0.0709 and has no trace cofactors at all.
#
#   LOWER (not satisfiable). The coupling rule wants ε > M_j·IntFeasTol +
#   FeasTol = 1.001e-6 on stock BiGG bounds. Together with the upper constraint
#   that leaves the interval (1.001e-6, 2.087e-6), 2.08× wide, with a measured
#   numerical failure point at exactly 1e-6 sitting on its lower edge. No
#   constant in that interval is defensible, and a per-model
#   ``k · max_j(M_j) · IntFeasTol`` does not escape it — measured, max_j(M_j) is
#   1000 on five of six shipped models and 999999 on iJN1462, so the formula
#   returns a constant on five and a catastrophe on the sixth. See the module
#   docstring for both measurements.
#
# So ε is set against the constraint whose violation loses biology, and the
# leak is dealt with where it can actually be removed: clamp flux bounds
# (``utils.model_bounds.clamp_loaded_bounds``, default-on in the reduction
# and dynamic workflows) takes M_j to 100 and the leak to 1.01e-7, and it
# is what closes the measured 7-of-74 disagreement against the leak-free
# ``formulation="indicator"`` build on e_coli_core — 0 of 74 once clamped.
#
# Known cost of this choice, stated rather than argued away: below the leak the
# cardinality-locked classification is less reproducible across Gurobi seeds
# (optional = 18/12/15 at ε = 1e-8 vs 21/20/21 at 1e-5). Clamping is the answer
# to that; redefining "active" upward is not.
#
# This is the ONE definition. Before 2026-08-08 the value was written out
# four times — ``alternative_states``, ``persistent_scan_worker`` (twice,
# once as a module default and once as a local ``EPSILON`` inside the deep
# solve) and a literal 1e-6 in ``mt_lumper.superset_scan`` — so which flux
# counted as "active" depended on which scan you ran. They all import this
# now. ``variability_analysis.application.ACTIVITY_THRESHOLD`` and
# ``reaction_activity.validation``'s tolerances are still separate 1e-8
# literals that claim to be "kept in sync" with this one; they are not, and
# reconciling them is a separate change with its own callers to check.
ACTIVITY_WITNESS_EPSILON: float = 1.0e-8

# Representing a very large (effectively infinite) thermodynamic value
# (e.g. dG_transformed, dG_error). Used as a cap on raw inputs only;
# does not enter any emitted constraint.
INF_THERMO: float = 1.0e7

# Unit conversion: 1 calorie = 4.184 Joules
JOULES_PER_CAL: float = 4.184

# 95 % confidence-interval factor for Gaussian uncertainty. Applied to the
# raw 1σ uncertainty that eQuilibrator (and the legacy SEED group-
# contribution method) report when constructing the DGSTD variable
# bounds in ``problem_builder._build_thermo_reaction_constraints``:
#
#     DGSTD ∈ [Δ_r G'° − DG_UNC_CI_FACTOR · σ, Δ_r G'° + DG_UNC_CI_FACTOR · σ]
#
# The 1.96 value gives a ±95 % CI envelope around the central Δ_r G'°
# estimate, matching the convention in Henry et al. 2007 *Biophys. J.*
# §"Treatment of uncertainty" and the modern multiTFA implementation
# (Mahamkali et al. 2021 *Bioinformatics*). stoika previously used
# a 1σ envelope (~68 % CI) which over-constrains uncertain reactions —
# bumping to 1.96σ widens the feasible DGSTD region and pushes some of
# the reactions that previously needed slack-variable relaxation back
# into native feasibility.
DG_UNC_CI_FACTOR: float = 1.96

# Maximum tolerated raw σ on a reaction's Δ_r G'° (in kJ/mol). When σ
# exceeds this threshold *and* the resulting DGSTD bracket straddles zero
# (i.e., the constraint can't pin direction), the engine drops the
# reaction's thermodynamic constraint entirely — sets
# ``rxn.thermo["is_thermo_calculated"] = False`` and does NOT emit
# DGSTD / DG / TD_FEAS / GIBBS rows. See
# ``core/thermo_model.py`` for the dual-condition check.
#
# Why the dual condition: huge σ on its own does NOT mean the constraint
# is uninformative. A reaction with mean = +3500 kJ/mol and σ = 1250 has
# DGSTD ∈ [+1050, +5950] after the 1.96 CI factor — the bracket lies
# entirely above zero, so thermo *forces* reverse-only flux. That
# constraint is informative and should be kept. Only when the bracket
# spans zero (so neither forward nor backward flux is forbidden by
# thermo) and σ is huge does the constraint become genuinely
# non-restrictive (FU=1 ⇒ DG ≤ 0 trivially satisfiable).
#
# Motivation. eQuilibrator (and the legacy SEED group-contribution method)
# emit very-large σ values for two distinct failure modes:
#
#   (1) "No formation estimate available" placeholder: σ ≈ 10⁵ kJ/mol
#       sentinel. Reaction is uncurated; we don't know its Δ_r G'°.
#   (2) Resolved but very poorly characterised: σ in the 10³–10⁴ range.
#       Reaction has a central estimate but the uncertainty band is so
#       wide it makes the TD_FEAS constraint trivially satisfiable.
#
# In either case, when the bracket also straddles zero, the resulting
# Big-M in TD_FEAS spans ~±2 × 10⁵ kJ/mol, inflates κ to ~10¹⁶, and is
# functionally equivalent to having no thermo constraint at all.
# Dropping is the honest representation.
#
# Default chosen at 1000 kJ/mol: sits ~5× above the largest physically-
# meaningful uncertainty band reported by eQuilibrator (~200 kJ/mol for
# lipid-A / lipopolysaccharide intermediates), well below the placeholder
# sentinel and the engine's old Big-M cap.
MAX_THERMO_UNC: float = 1.0e3
