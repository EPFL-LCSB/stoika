"""Supplementary Figure S1: alternative mathematical representations of fluxes.

Inputs (under --data-root): results/strata/benchmark/solve_and_extraction/ (bench_PUB_*.json,
  construction_summary.json), results/strata/benchmark/publication_panel/,
  results/strata/cohort/confirmation/, results/strata/yeast_*/ and the other records listed in
  results/strata/figure_manifests/print/figure_manifest.json (input_sha256).
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/benchmark_figures.py --arch v2
Output: figS1_formulations.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/benchmark_figures.py', ['--arch', 'v2']),
]
PRODUCTS = {"figures/strata/figure_manifests/print/figS1_formulations.png": "figS1_formulations.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
