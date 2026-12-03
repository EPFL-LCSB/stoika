"""Supplementary Figure S18: cohort questions and the four construction/reuse strategies.

Inputs (under --data-root): results/strata/cohort/ (cohort records of
  scripts/strata/cohort/run_cohort.py, analyze_cohort.py; _lib/cohort_numbers.py).
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/cohort_figures.py
Output: figS18_cohort_design.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/cohort_figures.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/workflow/fig3_cohort_design.png": "figS18_cohort_design.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
