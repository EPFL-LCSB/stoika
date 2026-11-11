"""Table A of Additional file 1: maintenance unions in the predeclared P. putida family.

Builder ``_lib/tables.py:maintenance_unions``; recorded input
``results/census/maintenance_summary/summary.json`` <- run_maintenance_application.py,
analyze_maintenance_summary.py (entry points in ``scripts/census/``; see ../method/README.md).
Writes ``TableA.tsv``; ``--reference`` compares it with a TSV of the published cells.

    python scripts/census/figures/tableA_maintenance_unions.py [--data-root DIR] [--out-dir DIR]
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import table_main  # noqa: E402
from _lib.tables import maintenance_unions  # noqa: E402

if __name__ == "__main__":
    table_main(__doc__, "TableA", maintenance_unions)
