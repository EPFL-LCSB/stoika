"""Figure 1 of the article: CENSUS identifies combined reaction sets without enumerating every subnetwork.

Registry key ``fig1`` in ``_lib/figures.yaml``; drawing code ``_lib/counted_object.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``first_figures/`` <- run_method_pilot.py, run_exact_controls.py; ``fig1_inputs/`` <- (frozen evidence, no rerun)
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/fig1_counted_object.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig1", "Fig1")
