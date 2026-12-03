"""Supplementary Table S2: dimensions of the six exported problems used by all four
construction routes.
Inputs (under --data-root): results/strata/benchmark/construction/registry_{PUB_EC,PUB_SC,PUB_HS}{_lp,}.json
  (the exported problems, written by scripts/strata/benchmark/arch_registry.py) and
  registry_copies.sha256.v1 (their checksums).
Producer: scripts/strata/figures/_lib/exported_problems_table.py --out-dir (writes inside the
  private work tree).
Output: TableS2_exported_problems.tsv and TableS2_exported_problems.json in --out-dir
  (default results/strata/paper_tables).
"""
from _common import main

_DIR = "figures/strata/paper_tables/"
CHAIN = [('scripts/strata/figures/_lib/exported_problems_table.py', ['--out-dir', _DIR])]
PRODUCTS = {_DIR + "TableS2_exported_problems.tsv": "TableS2_exported_problems.tsv",
            _DIR + "TableS2_exported_problems.json": "TableS2_exported_problems.json"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS, default_out="results/strata/paper_tables")
