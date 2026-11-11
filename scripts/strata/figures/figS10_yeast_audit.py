"""Supplementary Figure S10: changes in STRATA's standard transformed reaction energies (yeast
  audit).

Inputs (under --data-root): results/strata/benchmark/solve_and_extraction/ (bench_PUB_*.json,
  construction_summary.json), results/strata/benchmark/publication_panel/,
  results/strata/cohort/confirmation/, results/strata/yeast_*/ and the other records listed in
  results/strata/figure_manifests/print/figure_manifest.json (input_sha256);
  results/strata/yeast_discrepancy_v1/.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/benchmark_figures.py --arch v2
  scripts/strata/figures/_lib/yeast_figures.py
Output: figS10_yeast_audit.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/benchmark_figures.py', ['--arch', 'v2']),
    ('scripts/strata/figures/_lib/yeast_figures.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/editorial/fig4_yeast_audit.png": "figS10_yeast_audit.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
