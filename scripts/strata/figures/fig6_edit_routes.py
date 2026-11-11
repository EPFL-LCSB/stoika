"""Figure 6: editing routes preserve different records.

Inputs (under --data-root): results/strata/edit_routes/edit_routes/edit_routes_report.json
  (measured by scripts/strata/benchmark/run_edit_routes.py).
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/edit_routes_figure.py
Output: fig6_edit_routes.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/edit_routes_figure.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/workflow/fig6_edit_routes.png": "fig6_edit_routes.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
