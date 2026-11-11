"""Supplementary Figure S8: a change in which pyTFA yeast reactions receive thermodynamic
  constraints.

Inputs (under --data-root): results/strata/benchmark/solve_and_extraction/ (bench_PUB_*.json,
  construction_summary.json), results/strata/benchmark/publication_panel/,
  results/strata/cohort/confirmation/, results/strata/yeast_*/ and the other records listed in
  results/strata/figure_manifests/print/figure_manifest.json (input_sha256);
  results/strata/yeast_discrepancy_v1/.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/benchmark_figures.py --arch v2
  scripts/strata/figures/_lib/yeast_figures.py
Output: figS8_yeast_interventions.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/benchmark_figures.py', ['--arch', 'v2']),
    ('scripts/strata/figures/_lib/yeast_figures.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/editorial/figS8_yeast_interventions.png":
  "figS8_yeast_interventions.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
