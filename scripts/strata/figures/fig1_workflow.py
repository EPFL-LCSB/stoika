"""Figure 1: from a metabolic reconstruction to a checked flux solution (schematic).

Inputs (under --data-root): results/strata/figure_manifests/complete/figure_manifest_complete.json (figure
  text); no measured data.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/workflow_figure.py
Output: fig1_workflow.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/workflow_figure.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/workflow/fig1_workflow.png": "fig1_workflow.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
