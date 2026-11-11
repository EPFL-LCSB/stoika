"""Supplementary Figure S17: a respiratory-capacity constraint changes the glucose response (drawn
  as fig7_physiology).

Inputs (under --data-root): results/strata/cohort/ (records of
  scripts/strata/cohort/run_respiratory.py).
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/respiratory_figure.py
Output: figS17_respiratory.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/respiratory_figure.py', []),
]
PRODUCTS = {"figures/strata/cohort/fig7_physiology.png": "figS17_respiratory.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
