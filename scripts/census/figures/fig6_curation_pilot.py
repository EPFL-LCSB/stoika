"""Figure 6 of the article: Exact certificates confirm model corrections and expose bypasses that partial fixes leave.

Registry key ``fig21`` in ``_lib/figures.yaml``; drawing code ``_lib/curation_pilot.py``
(composed by ``_lib/kit.py``). Recorded inputs under ``results/census/``:
``curation_pilot/`` <- run_curation_pilot_pipeline.sh, heldout_curation_pilot.py
(entry points in ``scripts/census/``; see the harness READMEs one folder up).

    python scripts/census/figures/fig6_curation_pilot.py [--data-root DIR] [--out-dir DIR] [--reference PNG]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import figure_main  # noqa: E402

if __name__ == "__main__":
    figure_main(__doc__, "fig21", "Fig6")
