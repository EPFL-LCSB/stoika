"""Table 3 (complete construction time, median of 11 repetitions) and Table S10.

Inputs (under --data-root): results/strata/benchmark/construction/ (bench_*_construction.json,
  measured by scripts/strata/benchmark/arch_campaign.py); results/strata/figure_manifests/complete/.
Producer: scripts/strata/figures/_lib/construction_figure.py with the v4 arguments.
  Its manifest records the per-route construction medians plotted in Figure 2, from
  which Table 3 (optlang / STRATA / saved / ratio) and Table S10 are read.
Output: table3_construction_values.json in --out-dir (default results/strata/paper_tables).
"""
from _common import main

CHAIN = [
    ('private', ['results/strata/benchmark/construction']),
    ('own', ['results/strata/figure_manifests/construction']),
    ('scripts/strata/figures/_lib/construction_figure.py', ['--arch-dir', 'results/strata/benchmark/construction', '--out-dir', 'figures/strata/figure_manifests/construction', '--results-dir', 'results/strata/figure_manifests/construction', '--stem', 'fig2_construction_v4']),
]
PRODUCTS = {"results/strata/figure_manifests/construction/manifest_construction_fig2_construction_v4.json":
            "table3_construction_values.json"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS, default_out="results/strata/paper_tables")
