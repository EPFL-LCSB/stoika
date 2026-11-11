"""Supplementary Figure S11: four construction routes for identical problems (panels A-B from the
  v4 construction re-run).

Inputs (under --data-root): results/strata/benchmark/construction/ (construction), results/strata/benchmark/solve_and_extraction/
  (solve-time ratios and retrieval, panels C-D), results/strata/figure_manifests/construction/ (figure manifest).
Producer chain (run in a private work tree; nothing outside it is written):
  private results/strata/benchmark/construction (copied; the producer resolves its files)
  private results/strata/figure_manifests/construction (copied; the producer resolves its manifest path)
  scripts/strata/figures/_lib/benchmark_figures.py --only-construction --construction-arch-dir
  results/strata/benchmark/construction --out-dir figures/strata/figure_manifests/construction --stem
  figS11_direct_controls_v4 --manifest
  results/strata/figure_manifests/construction/manifest_figS11_direct_controls_v4.json
Output: figS11_direct_controls.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('private', ['results/strata/benchmark/construction']),
    ('private', ['results/strata/figure_manifests/construction']),
    ('scripts/strata/figures/_lib/benchmark_figures.py', ['--only-construction', '--construction-arch-dir', 'results/strata/benchmark/construction', '--out-dir', 'figures/strata/figure_manifests/construction', '--stem', 'figS11_direct_controls_v4', '--manifest', 'results/strata/figure_manifests/construction/manifest_figS11_direct_controls_v4.json']),
]
PRODUCTS = {"figures/strata/figure_manifests/construction/figS11_direct_controls_v4.png":
  "figS11_direct_controls.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
