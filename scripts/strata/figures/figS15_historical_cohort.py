"""Supplementary Figure S15: historical cohort comparison (preparation-inclusive first use).

Inputs (under --data-root): results/strata/cohort/, results/strata/guardrails/,
  results/strata/cohort/confirmation/, results/strata/benchmark/solve_and_extraction/.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/cohort_history_figures.py --only historical
Output: figS15_historical_cohort.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/cohort_history_figures.py', ['--only', 'historical']),
]
PRODUCTS = {"figures/strata/cohort/figS15_historical_cohort.png":
  "figS15_historical_cohort.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
