"""Supplementary Figure S12: how STRATA stores modeling information (architecture diagram; label-
  only revision of the earlier drawing).

Inputs (under --data-root): results/strata/benchmark/solve_and_extraction/ (bench_PUB_*.json,
  construction_summary.json), results/strata/benchmark/publication_panel/,
  results/strata/cohort/confirmation/, results/strata/yeast_*/ and the other records listed in
  results/strata/figure_manifests/print/figure_manifest.json (input_sha256);
  results/strata/figure_manifests/workload/paper_payload.json.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/benchmark_figures.py --arch v2
  scripts/strata/figures/_lib/yeast_figures.py
  scripts/strata/figures/_lib/architecture_figure.py
Output: figS12_architecture.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/benchmark_figures.py', ['--arch', 'v2']),
    ('scripts/strata/figures/_lib/yeast_figures.py', []),
    ('scripts/strata/figures/_lib/architecture_figure.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/workload/fig1_architecture.png": "figS12_architecture.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
