"""Supplementary Figure S16: historical query-budget comparison.

Inputs (under --data-root): results/strata/guardrails/ (guardrail checks),
  results/strata/edit_routes/ and results/strata/cohort/ (PPP projection, historical
  cohort records); results/strata/cohort/query_budget/.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/guardrails_figure.py
  scripts/strata/figures/_lib/ppp_figure.py
  scripts/strata/figures/_lib/cohort_history_figures.py --only historical
  copy figures/strata/guardrails/figS13_guardrails.svg ->
  figures/strata/cohort/figS13_guardrails.svg
  copy figures/strata/guardrails/figS13_guardrails.pdf ->
  figures/strata/cohort/figS13_guardrails.pdf
  copy figures/strata/guardrails/figS13_guardrails.png ->
  figures/strata/cohort/figS13_guardrails.png
  scripts/strata/figures/_lib/svg_trim.py
Output: figS16_historical_query_budget.png in --out-dir (default figures/strata/paper).
"""
from _common import main

CHAIN = [
    ('scripts/strata/figures/_lib/guardrails_figure.py', []),
    ('scripts/strata/figures/_lib/ppp_figure.py', []),
    ('scripts/strata/figures/_lib/cohort_history_figures.py', ['--only', 'historical']),
    ('copy', ['figures/strata/guardrails/figS13_guardrails.svg', 'figures/strata/cohort/figS13_guardrails.svg']),
    ('copy', ['figures/strata/guardrails/figS13_guardrails.pdf', 'figures/strata/cohort/figS13_guardrails.pdf']),
    ('copy', ['figures/strata/guardrails/figS13_guardrails.png', 'figures/strata/cohort/figS13_guardrails.png']),
    ('scripts/strata/figures/_lib/svg_trim.py', []),
]
PRODUCTS = {"figures/strata/figure_manifests/workflow/figS16_historical_query_budget.png":
  "figS16_historical_query_budget.png"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
