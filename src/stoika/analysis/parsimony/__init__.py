"""Parsimony analyses for constraint-based models.

This package groups the parsimony-family analyses that the reduction and
other workflows build on:

- :mod:`~stoika.analysis.parsimony.reaction_activity` — minimum-cardinality
  reaction-activity and the four superset-identification strategies
  (exhaustive enumeration, expansion, maxflip, per-reaction scan).
- ``flux_sum`` *(planned)* — minimum sum-of-fluxes (parsimonious FBA).
- ``subsystem_coverage`` *(planned)* — maximum in-subsystem active-reaction count.

Layering: ``parsimony`` depends only on the core/optim/solver layers; the
model-reduction and workflow packages depend on it, never the reverse.
"""
