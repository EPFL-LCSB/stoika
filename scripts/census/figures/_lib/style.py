"""Deterministic font selection for the CENSUS paper figures.

Two Liberation Sans releases are commonly installed side by side on Linux
(``fonts-liberation`` in ``.../liberation/`` and ``fonts-liberation2`` in
``.../liberation2/``). matplotlib scores both equally and draws whichever comes
first in its font cache, and that order depends on how the cache was built.
Glyph outlines differ slightly between the releases, so the drawn pixels depend
on the cache unless the choice is made explicitly.

:func:`pin_fonts` removes that freedom: for each Liberation Sans face
(regular, bold, italic, bold italic) it keeps exactly one release, named by the
folder that holds the font file, and drops the other from matplotlib's font
list before anything is drawn.

``PUBLISHED`` records, for every figure (by registry key), the release of each
face that reproduces the published PNG byte for byte. Two choices occur: the
CENSUS figures were drawn in two sessions whose font caches ordered the bold
release differently. ``UNIFORM`` (``liberation2`` for every face) is the choice
for new figures.
"""

from __future__ import annotations

from pathlib import Path
import warnings

FACES = ("regular", "bold", "italic", "bold_italic")
_KEY = {("normal", 400): "regular", ("normal", 700): "bold",
        ("italic", 400): "italic", ("italic", 700): "bold_italic"}
L1, L2 = "liberation", "liberation2"
UNIFORM = dict.fromkeys(FACES, L2)


def _choice(regular: str, bold: str, italic: str, bold_italic: str) -> dict[str, str]:
    return {"regular": regular, "bold": bold, "italic": italic, "bold_italic": bold_italic}


_BOLD_2 = _choice(L1, L2, L2, L1)
_ALL_1 = _choice(L1, L1, L1, L1)
#: S1 Fig I (fig10) was redrawn on 4 December 2026 for its relabelled panel a;
#: that session's cache drew the bold face (the panel letters) from liberation2.
_BOLD_ONLY_2 = _choice(L1, L2, L1, L1)

#: Release per face used for the published images, by registry key.
PUBLISHED = {
    **{f"fig{i}": _BOLD_2 for i in (1, 2, 3, 4, 5, 8, 14, 15, 16, 17, 18, 19, 20, 21)},
    **{f"fig{i}": _ALL_1 for i in (6, 7, 9, 11, 12, 13)},
    "fig10": _BOLD_ONLY_2,
}


def _face(entry) -> str | None:
    weight = entry.weight
    if not isinstance(weight, int):
        weight = int(weight) if str(weight).isdigit() else weight
    return _KEY.get((entry.style, weight))


def pin_fonts(choice: dict[str, str] | None = None,
              family: str = "Liberation Sans") -> dict[str, str]:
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
        face = _face(f)
        if face:
            installed.setdefault(face, set()).add(Path(f.fname).parent.name)
    kept = {}
    for face, releases in installed.items():
        want = choice[face]
        if want in releases:
            kept[face] = want
        else:
            kept[face] = sorted(releases)[0]
            warnings.warn(f"{family} {face}: release {want!r} is not installed "
                          f"(found {sorted(releases)}); the drawing cannot match "
                          "the published pixels", stacklevel=2)
    drop = {id(f) for f in entries
            if _face(f) and Path(f.fname).parent.name != kept[_face(f)]}
    fm.fontManager.ttflist = [f for f in fm.fontManager.ttflist if id(f) not in drop]
    fm.fontManager._findfont_cached.cache_clear()
    return kept


def pin_for(figure_key: str, uniform: bool = False) -> dict[str, str]:
    """Pin the fonts for one figure (its registry key)."""
    return pin_fonts(UNIFORM if uniform else PUBLISHED.get(figure_key, UNIFORM))
