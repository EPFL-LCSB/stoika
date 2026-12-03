"""Figure 4: editing routes preserve different records (schematic).
Inputs (under --data-root): results/strata/edit_routes/edit_routes/edit_routes_report.json
  (measured by scripts/strata/benchmark/run_edit_routes.py); the producer checks the facts
  the schematic draws against it and records its SHA-256. Font: Nimbus Sans (fonts-urw-base35),
  as printed; see the producer's docstring for the fallbacks.
Producer chain (run in a private work tree; nothing outside it is written):
  scripts/strata/figures/_lib/editing_routes_schematic.py --out-dir figures/strata/editing_routes
Output: fig4_editing_routes.png, .pdf, .svg and fig4_style_audit.json in --out-dir (default
  figures/strata/paper).
"""
from _common import main

_DIR = "figures/strata/editing_routes/"
CHAIN = [
    ('scripts/strata/figures/_lib/editing_routes_schematic.py', ['--out-dir', _DIR]),
]
PRODUCTS = {_DIR + "Figure_4_editing_routes.png": "fig4_editing_routes.png",
            _DIR + "Figure_4_editing_routes.pdf": "fig4_editing_routes.pdf",
            _DIR + "Figure_4_editing_routes.svg": "fig4_editing_routes.svg",
            _DIR + "figure4_style_audit.json": "fig4_style_audit.json"}

if __name__ == "__main__":
    main(__doc__, CHAIN, PRODUCTS)
