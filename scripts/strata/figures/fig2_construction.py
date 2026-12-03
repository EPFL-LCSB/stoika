"""Figure 2: joint interface preparation and solver model construction from identical inputs
  (construction benchmark, eleven timed repetitions).

Inputs (under --data-root): results/strata/benchmark/construction/ (bench_*_construction.json, measured by
  scripts/strata/benchmark/arch_campaign.py);
  results/strata/figure_manifests/complete/figure_manifest_complete.json.
Producer chain (run in a private work tree; nothing outside it is written):
  own results/strata/figure_manifests/construction (private copy; the producer resolves this path)
  scripts/strata/figures/_lib/construction_figure.py --arch-dir results/strata/benchmark/construction
  --out-dir figures/strata/figure_manifests/construction --results-dir results/strata/figure_manifests/construction --stem
  fig2_construction_v4
Output: fig2_construction.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('own', ['results/strata/figure_manifests/construction']),
    ('scripts/strata/figures/_lib/construction_figure.py', ['--arch-dir', 'results/strata/benchmark/construction', '--out-dir', 'figures/strata/figure_manifests/construction', '--results-dir', 'results/strata/figure_manifests/construction', '--stem', 'fig2_construction_v4']),
]
PRODUCTS = {"figures/strata/figure_manifests/construction/fig2_construction_v4.png": "fig2_construction.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
