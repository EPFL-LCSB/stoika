"""Maximum in-subsystem reaction coverage — a BINARY parsimony objective.

This sub-package owns the objective that maximises the number of *active*
reactions belonging to a target subsystem, subject to the cardinality lock
``Σ NU = z*``. Formally it maximises ``S_max`` subject to
``Σ_{r ∈ subsystem} NU_r ≤ |subsystem| − S_max`` — a count over the **NU
use-binaries** (``NU_r = 0`` ⇔ reaction *r* active), Stage 2 of the superset
solve.

This is a *binary/cardinality* objective on the use-variables — kin to
``reaction_activity``'s minimum-cardinality activity, **not** to ``flux_sum``
(which reasons about continuous flux magnitudes). It is collected here as a
coordinate parsimony analysis so it can be reused independently of the superset
machinery.

The Stage-2 objective (:func:`~.coverage.solve_subsystem_coverage`) was
extracted from ``reaction_activity.strategy_runners`` as a pure call-through:
``build_superset_context`` now calls it for Stage 2 and threads in the
cardinality witness/lock, the warm-start callback, and the solver config, so
this module imports nothing from ``reaction_activity`` (the parsimony layer
stays acyclic). Behaviour-preserving — validated against the pre-extraction
z*/S_max/p_floor on three genome-scale tasks.
"""
from __future__ import annotations

from .coverage import solve_subsystem_coverage

__all__ = ["solve_subsystem_coverage"]
