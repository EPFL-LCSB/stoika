"""Figure 3: complete cohort analysis across requested objective counts.

Inputs (under --data-root): results/strata/cohort/numeric_payload.json and the cohort
  records it names.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/cohort_figures.py
Output: fig3_query_budget.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/cohort_figures.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/workflow/fig4_query_budget.png": "fig3_query_budget.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
