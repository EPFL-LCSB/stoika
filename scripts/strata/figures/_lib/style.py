"""Deterministic font selection for the STRATA paper figures.

Two Liberation Sans releases are commonly installed side by side on Linux
(``fonts-liberation`` in ``.../liberation/`` and ``fonts-liberation2`` in
``.../liberation2/``). matplotlib scores both equally and draws whichever comes
first in its font cache, and that order depends on how the cache was built.
Glyph outlines differ slightly between the releases, so the drawn pixels depend
on the cache unless the choice is made explicitly.

:func:`pin_fonts` removes that freedom: for each Liberation Sans face
(regular, bold, italic, bold italic) it keeps exactly one release, named by the
folder that holds the font file, and drops the other from matplotlib's font
list before anything is drawn. The choice no longer depends on the font cache or
on ``PYTHONHASHSEED``.

``PUBLISHED`` records, for every figure module, which release each face used
when the published images were drawn; with those choices the scripts reproduce
the published PNG files byte for byte. ``UNIFORM`` (``liberation2`` for every
face) is the choice for new figures.
"""
from __future__ import annotations

import warnings
from pathlib import Path

FACES = ("regular", "bold", "italic", "bold_italic")
_KEY = {("normal", 400): "regular", ("normal", 700): "bold",
        ("italic", 400): "italic", ("italic", 700): "bold_italic"}

UNIFORM = dict.fromkeys(FACES, "liberation2")


def _choice(regular: str, bold: str, italic: str, bold_italic: str) -> dict[str, str]:
    return {"regular": regular, "bold": bold, "italic": italic, "bold_italic": bold_italic}


L1, L2 = "liberation", "liberation2"
#: Release per face used for the published images, by figure module (file stem).
PUBLISHED = {
    "benchmark_figures": _choice(L2, L2, L2, L2),
    "yeast_figures": _choice(L1, L2, L2, L1),
    "architecture_figure": _choice(L1, L2, L2, L1),
    "edit_routes_figure": _choice(L2, L2, L2, L1),
    "workflow_figure": _choice(L2, L2, L1, L2),
    "construction_figure": _choice(L2, L1, L2, L2),
    "cohort_figures": _choice(L2, L1, L1, L2),
    "cohort_history_figures": _choice(L2, L1, L1, L1),
    "guardrails_figure": _choice(L1, L1, L2, L2),
    "respiratory_figure": _choice(L1, L2, L2, L2),
}


def _release(fname: str) -> str:
    return Path(fname).parent.name


def pin_fonts(choice: dict[str, str] | None = None, family: str = "Liberation Sans") -> dict[str, str]:
    """Keep one release of each ``family`` face in matplotlib's font list.

    ``choice`` maps a face (see ``FACES``) to the folder name of the release to
    keep (default ``UNIFORM``). A face whose chosen release is not installed is
    left as found, with a warning: the drawing then cannot match the published
    pixels. Returns the release actually kept for each face.
    """
    from matplotlib import font_manager as fm

    choice = {**UNIFORM, **(choice or {})}
    entries = [f for f in fm.fontManager.ttflist if f.name == family]
    installed: dict[str, set[str]] = {}
    for f in entries:
        face = _KEY.get((f.style, int(f.weight) if str(f.weight).isdigit() else f.weight))
        if face:
            installed.setdefault(face, set()).add(_release(f.fname))
    kept = {}
    drop = set()
    for face, releases in installed.items():
        want = choice[face]
        if want not in releases:
            warnings.warn(f"{family} {face}: release {want!r} is not installed "
                          f"(found {sorted(releases)}); drawing with the first found")
            kept[face] = sorted(releases)[0]
        else:
            kept[face] = want
    for f in entries:
        face = _KEY.get((f.style, int(f.weight) if str(f.weight).isdigit() else f.weight))
        if face and _release(f.fname) != kept[face]:
            drop.add(id(f))
    fm.fontManager.ttflist = [f for f in fm.fontManager.ttflist if id(f) not in drop]
    fm.fontManager._findfont_cached.cache_clear()
    return kept


def pin_for(module: str, uniform: bool = False) -> dict[str, str]:
    """Pin the fonts for one figure module (its file stem)."""
    return pin_fonts(UNIFORM if uniform else PUBLISHED.get(module, UNIFORM))
