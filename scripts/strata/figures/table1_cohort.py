"""Table 1 (four-strategy cohort medians at three objectives) and Supplementary Tables S4, S5,
  S11 and S12.
Inputs (under --data-root): results/strata/cohort/ (cohort records of
  scripts/strata/cohort/run_cohort.py and analyze_cohort.py, listed with
  their SHA-256 in the payload's source_sha256), configs/strata/ (cohort protocol).
Producer: scripts/strata/figures/_lib/cohort_numbers.py
Output: table1_cohort_numeric_payload.json in --out-dir (default results/strata/paper_tables).
"""
from _common import main

CHAIN = [('scripts/strata/figures/_lib/cohort_numbers.py', [])]
PRODUCTS = {"results/strata/cohort/numeric_payload.json":
            "table1_cohort_numeric_payload.json"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS, default_out="results/strata/paper_tables")
