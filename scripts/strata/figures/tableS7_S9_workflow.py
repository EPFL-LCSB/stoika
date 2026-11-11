"""Tables S7-S9: LP workflow times, next-answer operation times and parallel LP FVA.

Inputs (under --data-root): the records listed in
  results/strata/figure_manifests/print/figure_manifest.json (input_sha256), chiefly
  results/strata/benchmark/publication_panel/ and results/strata/benchmark/solve_and_extraction/.
Producer: scripts/strata/figures/_lib/benchmark_figures.py --arch v2; the tables are the
  ``tables_data`` block of the figure manifest it writes.
Output: tableS7_S9_figure_manifest.json in --out-dir (default results/strata/paper_tables).
"""
from _common import main

CHAIN = [('scripts/strata/figures/_lib/benchmark_figures.py', ['--arch', 'v2'])]
PRODUCTS = {"results/strata/figure_manifests/print/figure_manifest.json":
            "tableS7_S9_figure_manifest.json"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS, default_out="results/strata/paper_tables")
