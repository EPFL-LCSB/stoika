"""Supplementary text: the extraction ratio (retrieving all variable values is
1.72-2.06 times faster through STRATA than optlang).

Inputs (under --data-root): results/strata/benchmark/solve_and_extraction/construction_summary.json.
Producer: scripts/strata/figures/_lib/extraction_numbers.py --out-dir (writes
  extraction_ratio.json inside the private work tree; nothing is written under thesis/).
Output: extraction_ratio.json in --out-dir (default results/strata/paper_tables).
"""
from _common import main

_DIR = "figures/strata/paper_tables/"
CHAIN = [('scripts/strata/figures/_lib/extraction_numbers.py', ['--out-dir', _DIR])]
PRODUCTS = {_DIR + "extraction_ratio.json": "extraction_ratio.json"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS, default_out="results/strata/paper_tables")
