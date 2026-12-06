#!/usr/bin/env python
"""Shared machinery for the CENSUS figure builders.

The number lives in the layout table
------------------------------------
``_lib/figures.yaml`` is the single place a figure's registry key, its panel
letters and its layout are written.  A drawing module knows only its own
panels, by key (``"case_inventory"``, ``"bracket"``, ...), and never which
figure they land in or in what order.

Why the panels are not montaged
-------------------------------
Every composite is one vector PDF with ``pdf.fonttype=42`` and one
``plt.figure``/one ``savefig`` at final size: a panel function draws into an
Axes the COMPOSER created, and the composer -- not the panel -- stamps the
letter the layout assigned.  Panels are letter-free by construction.

Why ``save_publication_figure`` is not used for the composite
-------------------------------------------------------------
It saves with ``bbox_inches="tight"``, which re-sizes the canvas to the drawn
content.  That is exactly how the four previously committed CENSUS composites
left the 180 x 170 mm cap without anything saying so.  Measured on them:

    figures/census/first_figures/fig01…pdf              168.2 x 172.8 mm
    figures/census/first_figures/fig03…pdf              195.6 x 214.3 mm
    figures/census/soundness_replay/fig01…pdf  167.4 x 185.5 mm
    figures/census/soundness_replay/fig03…pdf  195.6 x 214.3 mm

All four miss the height cap and two miss the width cap as well.  A tight
bounding box is worse than a violated one, because a composite that comes out
167 mm wide will be scaled UP to 180 mm at typesetting and every "7 pt" label
in it becomes 7.5 pt -- the font sizes the guidelines specify are only true of a
figure saved at the size it will be printed.  So :func:`save_composite` names the
full canvas explicitly -- ``bbox_inches=None`` would only defer to the same
rcParam -- and :func:`assert_is_the_canvas` reads the ``/MediaBox`` back out of
the PDF that was actually written, refusing a composite that is not exactly
``FIGURE_SIZE_NMETH_FULL`` in EITHER direction.  Everything else in ``publication_style`` -- the rcParams, the
axis styling, the panel letter, the palettes -- is reused unchanged.
"""

from __future__ import annotations

from contextlib import contextmanager, nullcontext
from dataclasses import dataclass, field
import datetime as _dt
import hashlib
import json
import os
from pathlib import Path
import re
import sys
from typing import Any, Callable, Iterator, Mapping, Sequence
import zlib

#: the code checkout (holds ``src/``)
CODE_ROOT = Path(__file__).resolve().parents[4]
#: the folder holding ``results/census/`` (``--data-root`` of the runner)
REPO = Path(os.environ.get("CENSUS_DATA_ROOT") or CODE_ROOT).absolute()
if str(CODE_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(CODE_ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from stoika.visualization.publication_style import (  # noqa: E402
    FIGURE_SIZE_NMETH_FULL,
    FONT_SIZE_ANNOTATION,
    FONT_SIZE_AXIS_LABEL,
    FONT_SIZE_PANEL_LETTER,
    OKABE_ITO,
    PUBLICATION_COLORS,
    add_panel_letter,
    apply_publication_style,
    categorical_palette,
    setup_axes,
)

__all__ = [
    "CENSUS_COLORS",
    "CENSUS_STATES",
    "PT",
    "EVIDENCE",
    "FIGURE_SIZE_NMETH_FULL",
    "FINAL",
    "FONT_SIZE_ANNOTATION",
    "FONT_SIZE_AXIS_LABEL",
    "OKABE_ITO",
    "PUBLICATION_COLORS",
    "REPO",
    "RESULTS",
    "FigureSizeViolation",
    "PanelContext",
    "SourceMap",
    "add_panel_letter",
    "apply_publication_style",
    "assert_is_the_canvas",
    "assert_within_cap",
    "bound_legend_handles",
    "categorical_palette",
    "census_style",
    "compose",
    "draw_bound",
    "evidence",
    "load_json",
    "load_tsv",
    "mm_axes",
    "pdf_text_sizes",
    "setup_axes",
    "sha256",
    "state_cell",
    "state_legend_handles",
    "style_axes",
]

# ---------------------------------------------------------------------------
# where things live
# ---------------------------------------------------------------------------
#: recorded evidence: tracked, so a fresh clone can verify a composite
EVIDENCE = REPO / "results" / "census"
#: phase results: compact evidence is tracked, large traces are ignored
RESULTS = REPO / "results" / "census"
#: where the composer writes (the runner points it at a private work folder)
FINAL = Path(os.environ.get("CENSUS_FIGURE_WORK") or (CODE_ROOT / "figures" / "census"))

#: The hard canvas.  180 x 170 mm; a composite is written at exactly this and
#: checked afterwards against the bytes on disk.
MAX_W_IN, MAX_H_IN = FIGURE_SIZE_NMETH_FULL
MM_PER_IN = 25.4
PT_PER_IN = 72.0


# ---------------------------------------------------------------------------
# the CENSUS journal style
# ---------------------------------------------------------------------------
# Everything in this section is CENSUS-local.  The shared
# ``stoika.visualization.publication_style`` (shared with the other figure sets)
# is NOT modified: a figure opts in with ``style: census_journal`` in its
# manifest layout, and the overrides below are applied inside an rc_context
# that is restored after the composite is written.
#
# Journal limits (2026-10): figures are at most 19.05 x 22.23 cm with
# 8-12 pt text, and full-width figures are 170 mm wide.  A composite that
# declares ``canvas_mm`` is written at exactly that size, and must fit the
# maximum box.  170 mm satisfies both limits.
JOURNAL_MAX_W_MM, JOURNAL_MAX_H_MM = 190.5, 222.25

#: Arial is the journals' preferred face but is not installed on the build
#: host; Liberation Sans is metric-compatible with Arial (identical advance
#: widths), so line breaks and box sizes are what Arial would produce.
CENSUS_FONT = "Liberation Sans"


class PT:
    """Font sizes in points AT FINAL SIZE for ``style: census_journal``.

    Every glyph must print at >= 8 pt, including super- and subscripts.
    Mathtext sets scripts at ``SHRINK`` x the base size, so any string that
    contains a script is set at ``MATH`` (10 pt -> 8 pt scripts).  The PDF
    that is written is read back and refused if any text object is smaller
    than ``MIN`` (see :func:`pdf_text_sizes`).
    """

    MIN = 8.0
    TICK = 8.0
    BODY = 8.0          # annotations, legends, cell words
    LABEL = 8.5         # axis labels
    TITLE = 9.0         # one-line panel message
    MATH = 10.0         # any text that carries a super- or subscript
    LETTER = 11.0       # bold panel letter
    SHRINK = 0.8        # mathtext script scale (matplotlib default 0.7)


#: ONE colour mapping for every CENSUS main figure.  A hue means the same
#: thing wherever it appears; a factor that is not varied in a panel is not
#: coloured.  Okabe-Ito hues throughout (colour-vision-deficiency safe).
CENSUS_COLORS: dict[str, str] = {
    # model layer: which constraints define the network family
    "fba": "#0072B2",               # blue            flux balance analysis
    "loopless": "#009E73",          # bluish green    loopless FBA
    "tfa": "#D55E00",               # vermillion      thermodynamics-based FA
    # reaction-availability context in the E. coli ATP study
    "glcd_available": "#56B4E9",    # sky blue        GLCDpp available
    "glcd_unavailable": "#E69F00",  # orange          GLCDpp unavailable
    # union method
    "census_expansion": "#000000",  # black           CENSUS expansion
    "brave_reasoning": "#CC79A7",   # reddish purple  brave-reasoning adaptation
}

#: Evidence states are neutral (grey ramp) plus ONE hue, Okabe-Ito yellow,
#: which means "unresolved" and nothing else.  Yellow is used only as an
#: area fill with a grey outline, never as a line or marker colour, because
#: it has too little contrast on white.  "Closed / qualified" is a SHAPE
#: (filled square), not a colour.
CENSUS_STATES: dict[str, dict[str, str]] = {
    "required":   {"fc": "#262626", "tc": "#FFFFFF", "word": "required"},
    "witnessed":  {"fc": "#6E6E6E", "tc": "#FFFFFF", "word": "witnessed"},
    "optional":   {"fc": "#6E6E6E", "tc": "#FFFFFF", "word": "optional"},
    "excluded":   {"fc": "#E3E3E3", "tc": "#1F1F1F", "word": "excluded"},
    "empty":      {"fc": "#FFFFFF", "tc": "#1F1F1F", "word": "empty"},
    "unresolved": {"fc": "#F0E442", "tc": "#1F1F1F", "word": "open"},
}
UNRESOLVED_FILL = CENSUS_STATES["unresolved"]["fc"]
OUTLINE = "#8C8C8C"
INK = "#1F1F1F"
#: secondary quantities (qualification time, proof checking) in bar charts
QUALIFICATION_GREY = "#BDBDBD"


@contextmanager
def census_style() -> Iterator[None]:
    """rcParams + mathtext script scale for ``style: census_journal``.

    The shared style is applied first by :func:`compose`; this only overrides
    the typeface (Liberation Sans, also inside mathtext) and the sizes, and
    restores everything on exit.  The mathtext script scale is a module
    constant in matplotlib (``_mathtext.SHRINK_FACTOR``, 0.7); it is raised to
    ``PT.SHRINK`` for the duration so a 10 pt symbol carries 8 pt scripts, and
    the mathtext/text-metric caches are cleared on entry and exit so no layout
    computed under one scale is reused under the other.
    """
    import matplotlib as mpl
    from matplotlib import _mathtext, mathtext
    import matplotlib.text as mtext

    def _clear_caches() -> None:
        for fn in (getattr(mathtext.MathTextParser, "_parse_cached", None),
                   getattr(mtext, "_get_text_metrics_with_cache_impl", None)):
            if fn is not None and hasattr(fn, "cache_clear"):
                fn.cache_clear()

    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": [CENSUS_FONT, "Arial", "DejaVu Sans"],
        "font.size": PT.BODY,
        "axes.labelsize": PT.LABEL,
        "axes.titlesize": PT.TITLE,
        "xtick.labelsize": PT.TICK,
        "ytick.labelsize": PT.TICK,
        "legend.fontsize": PT.BODY,
        "legend.title_fontsize": PT.BODY,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.8,
        "ytick.minor.size": 1.8,
        "mathtext.fontset": "custom",
        "mathtext.rm": CENSUS_FONT,
        "mathtext.sf": CENSUS_FONT,
        "mathtext.it": f"{CENSUS_FONT}:italic",
        "mathtext.bf": f"{CENSUS_FONT}:bold",
        "mathtext.fallback": "stixsans",
        "mathtext.default": "it",
        "hatch.linewidth": 0.5,
    }
    old_shrink = _mathtext.SHRINK_FACTOR
    with mpl.rc_context(rc):
        _clear_caches()
        _mathtext.SHRINK_FACTOR = PT.SHRINK
        try:
            yield
        finally:
            _mathtext.SHRINK_FACTOR = old_shrink
            _clear_caches()


def style_axes(ax, *, grid_x: bool = False, grid_y: bool = False) -> None:
    """Shared-style spines plus census sizes; optional light reference grid."""
    setup_axes(ax)
    ax.tick_params(labelsize=PT.TICK, width=0.6, length=3.0, color=INK)
    ax.xaxis.label.set_fontsize(PT.LABEL)
    ax.yaxis.label.set_fontsize(PT.LABEL)
    for flag, axis in ((grid_x, "x"), (grid_y, "y")):
        if flag:
            ax.grid(True, axis=axis, color="#E6E6E6", lw=0.5, zorder=0)
            ax.set_axisbelow(True)


def mm_axes(ax) -> tuple[float, float]:
    """Turn an Axes into a millimetre canvas for schematics.

    Data coordinates become millimetres at final size (origin bottom-left), so
    a box drawn 20 units wide prints 20 mm wide.  Returns ``(w_mm, h_mm)``.
    """
    fig = ax.figure
    fw, fh = fig.get_size_inches()
    pos = ax.get_position()
    w = pos.width * fw * MM_PER_IN
    h = pos.height * fh * MM_PER_IN
    ax.set_xlim(0, w)
    ax.set_ylim(0, h)
    ax.axis("off")
    return w, h


def draw_bound(ax, pos: float, lo: float | None, hi: float | None, *,
               color: str, closed: bool, horizontal: bool = True,
               band: float = 0.34, lo_marker: str = "o", hi_marker: str = "|",
               ms: float = 5.5, zorder: float = 3.0) -> None:
    """One bracket ``[lo, hi]`` in the CENSUS grammar.

    closed      filled square in ``color`` (lower = upper; qualified)
    open        yellow band from lo to hi with a grey outline; ``lo_marker``
                at lo in ``color``, ``hi_marker`` at hi in ink

    For a union the inner bound (witnessed) is the circle and the outer
    bound the tick; for a minimum the checked lower bound is the tick and
    the feasible network the circle -- pass the markers accordingly.
    """
    import matplotlib.patches as mpatches

    def xy(v):
        return (v, pos) if horizontal else (pos, v)

    if closed and lo is not None:
        ax.plot(*xy(lo), "s", ms=ms, color=color, mec=INK, mew=0.5,
                zorder=zorder + 1, clip_on=False)
        return
    if lo is not None and hi is not None and hi != lo:
        if horizontal:
            rect = mpatches.Rectangle((lo, pos - band / 2), hi - lo, band)
        else:
            rect = mpatches.Rectangle((pos - band / 2, lo), band, hi - lo)
        rect.set(fc=UNRESOLVED_FILL, ec=OUTLINE, lw=0.5, zorder=zorder - 1)
        ax.add_patch(rect)
    if lo is not None:
        ax.plot(*xy(lo), lo_marker, ms=ms, color=color if lo_marker != "|" else INK,
                mec=INK if lo_marker != "|" else INK, mew=0.5 if lo_marker != "|" else 1.2,
                zorder=zorder + 1, clip_on=False)
    if hi is not None:
        hm = hi_marker if horizontal or hi_marker != "|" else "_"
        ax.plot(*xy(hi), hm, ms=ms + 2 if hm in "|_" else ms,
                color=INK if hm in "|_" else color,
                mec=INK, mew=1.2 if hm in "|_" else 0.5,
                zorder=zorder + 1, clip_on=False)


def bound_legend_handles(color: str = "#6E6E6E", *, inner: str = "inner bound",
                         outer: str = "outer bound", closed: str = "closed",
                         unresolved: str = "unresolved") -> list:
    """Legend entries matching :func:`draw_bound` (union reading)."""
    from matplotlib.lines import Line2D
    import matplotlib.patches as mpatches

    return [
        Line2D([], [], ls="none", marker="s", ms=5.5, color=color, mec=INK,
               mew=0.5, label=closed),
        Line2D([], [], ls="none", marker="o", ms=5.5, color=color, mec=INK,
               mew=0.5, label=inner),
        Line2D([], [], ls="none", marker="|", ms=7.5, color=INK, mew=1.2,
               label=outer),
        mpatches.Patch(fc=UNRESOLVED_FILL, ec=OUTLINE, lw=0.5, label=unresolved),
    ]


def state_cell(ax, x: float, y: float, state: str, *, w: float = 0.94,
               h: float = 0.86, text: str | None = None,
               fontsize: float = PT.BODY, weight: str = "normal") -> None:
    """One evidence-state cell centred at (x, y), with its word inside."""
    import matplotlib.patches as mpatches

    st = CENSUS_STATES[state]
    rect = mpatches.Rectangle((x - w / 2, y - h / 2), w, h, fc=st["fc"],
                              ec=OUTLINE if state in ("empty", "unresolved", "excluded")
                              else st["fc"], lw=0.5,
                              hatch="////" if state == "empty" else None)
    if state == "empty":
        rect.set_edgecolor("#B5B5B5")
    ax.add_patch(rect)
    label = st["word"] if text is None else text
    if label:
        kw = {}
        if state == "empty":
            kw["bbox"] = dict(fc="#FFFFFF", ec="none", pad=0.6)
        ax.text(x, y, label, ha="center", va="center", fontsize=fontsize,
                color=st["tc"], fontweight=weight, **kw)


def state_legend_handles(states: Sequence[str], labels: Mapping[str, str] | None = None) -> list:
    import matplotlib.patches as mpatches

    out = []
    for s in states:
        st = CENSUS_STATES[s]
        out.append(mpatches.Patch(
            fc=st["fc"], ec="#B5B5B5" if s == "empty" else OUTLINE, lw=0.5,
            hatch="////" if s == "empty" else None,
            label=(labels or {}).get(s, st["word"])))
    return out


# ---------------------------------------------------------------------------
# the text-size check, on the bytes
# ---------------------------------------------------------------------------
_STREAM = re.compile(rb"stream\r?\n(.*?)\r?\nendstream", re.S)
_TF = re.compile(rb"/[A-Za-z0-9_.+-]+\s+([\d.]+)\s+Tf")


def pdf_text_sizes(path: Path) -> list[float]:
    """Every font size set by a ``Tf`` operator in the PDF's content streams.

    Matplotlib writes one text object per string (and per mathtext glyph run)
    and compresses the streams with zlib, so decompressing and reading the
    ``Tf`` operands gives the printed size of every glyph, scripts included,
    at the canvas size -- which is the final size, because the canvas is.
    """
    raw = Path(path).read_bytes()
    sizes: list[float] = []
    for m in _STREAM.finditer(raw):
        body = m.group(1)
        try:
            body = zlib.decompress(body)
        except zlib.error:
            pass
        sizes.extend(float(s) for s in _TF.findall(body))
    return sizes


# ---------------------------------------------------------------------------
# reading recorded evidence
# ---------------------------------------------------------------------------
def evidence(*parts: str) -> Path:
    """A path under the tracked evidence tree."""
    return EVIDENCE.joinpath(*parts)


def recorded_rel(path: Path) -> str:
    """``rel(path)`` with its results/census/ folder named as the records name it
    (scripts/census/recorded_names.json): for comparing with a recorded path."""
    spec = Path(__file__).resolve().parents[2] / "recorded_names.json"
    back = {new: old for old, new in
            json.loads(spec.read_text(encoding="utf-8"))["folders"].items()}
    parts = rel(path).split("/")
    if parts[:2] == ["results", "census"] and len(parts) > 2 and parts[2] in back:
        parts[2] = back[parts[2]]
    return "/".join(parts)


def load_json(path: Path) -> Any:
    return json.loads(Path(path).read_text())


def load_tsv(path: Path) -> list[dict[str, str]]:
    import csv

    with Path(path).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


#: The data archive's scrub map (a member of census_records.tar.gz): the text
#: members changed for publication (author paths replaced, Gurobi licence lines
#: removed), each with the SHA-256 of the deposited bytes and the one the records pin.
SCRUB_MAP = RESULTS / "path_scrub_map.json"
_SCRUBBED: dict[str, dict] | None = None


def published_copy_of(path: Path) -> str | None:
    """The SHA-256 the records pin for ``path`` when ``path`` is the deposited copy
    that the archive's path_scrub_map.json links to it; otherwise None."""
    global _SCRUBBED
    if _SCRUBBED is None:
        try:
            _SCRUBBED = {m["path"]: m for m in json.loads(SCRUB_MAP.read_bytes()).get("members", [])}
        except FileNotFoundError:
            _SCRUBBED = {}
    entry = _SCRUBBED.get(rel(path))
    if entry and sha256(path) == entry["deposited_sha256"]:
        return entry["original_sha256"]
    return None


def matches_pin(path: Path, pinned: str) -> bool:
    """True when ``path`` has the pinned SHA-256, or is the deposited copy of the
    pinned file (path_scrub_map.json); prints one line in the second case."""
    if sha256(path) == pinned:
        return True
    if published_copy_of(path) == pinned:
        print(f"{rel(path)}: published copy of the pinned file sha256={pinned} "
              "(results/census/path_scrub_map.json)", flush=True)
        return True
    return False


def rel(path: Path) -> str:
    """Data-root-relative, for anything that goes into a record.

    Links are NOT resolved, so a data root assembled from linked folders
    records the same paths as the checkout it stands in for.
    """
    p = Path(os.path.abspath(path))
    for root in (REPO, CODE_ROOT, FINAL.absolute()):
        try:
            return str(p.relative_to(root))
        except ValueError:
            continue
    return str(p)


# ---------------------------------------------------------------------------
# the source map
# ---------------------------------------------------------------------------
@dataclass
class SourceMap:
    """Every plotted value, with the file it came from.

    The 2026-09-11 and -09-14 builds carried a module-global list and a ``src``
    function that recorded ``A-`` rows only; ``p1c`` plotted an outer bound it
    never wrote down, so a reader could not check the open markers against
    anything.  ``A+`` is a first-class field here, and :meth:`bracket` records
    both ends of a bracket in one call so one cannot be added without the other.
    """

    rows: list[dict[str, Any]] = field(default_factory=list)

    def src(
        self,
        panel: str,
        series: str,
        x: Any,
        y: Any,
        field_name: str,
        origin: str,
        **extra: Any,
    ) -> None:
        self.rows.append(
            {
                "figure_panel": panel,
                "series": series,
                "x": x,
                "y": y,
                "field": field_name,
                "source_file": origin,
                **extra,
            }
        )

    def bracket(
        self,
        panel: str,
        series: str,
        x: Any,
        *,
        a_minus: int,
        a_plus: int,
        origin: str,
        **extra: Any,
    ) -> None:
        """Record ``|A-|`` and ``|A+|`` together -- a bound has two ends."""
        self.src(panel, series, x, a_minus, "|A-|", origin, **extra)
        self.src(panel, series, x, a_plus, "|A+|", origin, **extra)
        self.src(
            panel, series, x, int(a_plus) - int(a_minus), "|D|", origin, **extra
        )

    #: Columns that always carry a value, in the order a reader wants them.
    #: ``source_file`` is LAST on purpose: the per-panel ``**extra`` columns are
    #: sparse, and a row whose trailing fields are empty ends in a tab -- which
    #: the repository's ``trailing-whitespace`` pre-commit hook strips, silently
    #: editing an artefact after its digest was recorded.  That bit this project
    #: on 2026-09-14 (a hashed evidence diff) and again on 2026-09-25 (these
    #: very files).  Putting an always-populated column last means the hook has
    #: nothing to do.
    LEADING = ("figure_panel", "series", "x", "y", "field")
    TRAILING = ("source_file",)

    def write_tsv(self, path: Path) -> Path:
        import csv

        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        extras: list[str] = []
        for r in self.rows:
            for k in r:
                if k not in self.LEADING and k not in self.TRAILING \
                        and k not in extras:
                    extras.append(k)
        cols = [*self.LEADING, *extras, *self.TRAILING]
        with path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore", restval="")
            w.writeheader()
            for r in self.rows:
                w.writerow(r)
        # belt and braces: normalise anyway, so the digest recorded here is the
        # one the hook would leave behind even if a value itself ends in space.
        text = "\n".join(ln.rstrip() for ln in path.read_text().splitlines())
        path.write_text(text + "\n")
        return path


@dataclass
class PanelContext:
    """What a panel function is handed besides its Axes."""

    data: Mapping[str, Any]
    src: SourceMap
    panel: str            # the panel's own key, NOT its letter in any figure
    letter: str           # the letter the manifest assigned, for the record only
    twin: Any = None      # a twinx Axes when the layout asked for one
    #: ``style: census_journal`` only: a one-line panel message.  The composer
    #: sets it on the letter's baseline, immediately after the letter, so
    #: titles align with letters regardless of how wide the tick labels are.
    title: str = ""


#: A panel draws into the Axes the composer made and returns nothing.
PanelFn = Callable[[Any, PanelContext], None]


# ---------------------------------------------------------------------------
# the size cap, checked on the bytes
# ---------------------------------------------------------------------------
class FigureSizeViolation(AssertionError):
    """A written composite is larger than the journal's canvas."""


_MEDIABOX = re.compile(rb"MediaBox\s*\[\s*([\d.+-]+)\s+([\d.+-]+)\s+"
                       rb"([\d.+-]+)\s+([\d.+-]+)\s*\]")


def pdf_size_inches(path: Path) -> tuple[float, float]:
    """``(width, height)`` in inches, read out of the PDF's first ``/MediaBox``.

    Matplotlib's PDF backend writes page objects uncompressed, so the box is
    plain bytes in the file.  Reading it back is the only check that survives
    a ``bbox_inches="tight"`` save, a later crop, or a hand edit -- the figure's
    in-memory ``get_size_inches()`` is a statement of intent, not of fact.
    """
    m = _MEDIABOX.search(Path(path).read_bytes())
    if not m:
        raise FigureSizeViolation(f"{path}: no /MediaBox found; cannot verify size")
    x0, y0, x1, y1 = (float(g) for g in m.groups())
    return (abs(x1 - x0) / PT_PER_IN, abs(y1 - y0) / PT_PER_IN)


def assert_within_cap(path: Path, *, tol_in: float = 0.01) -> tuple[float, float]:
    """Refuse a composite that leaves the 180 x 170 mm canvas.

    All four previously committed CENSUS composites fail this, which is why it
    is an assertion and not a warning.
    """
    w, h = pdf_size_inches(path)
    if w > MAX_W_IN + tol_in or h > MAX_H_IN + tol_in:
        raise FigureSizeViolation(
            f"{Path(path).name} is {w * MM_PER_IN:.1f} x {h * MM_PER_IN:.1f} mm; "
            f"the cap is {MAX_W_IN * MM_PER_IN:.0f} x {MAX_H_IN * MM_PER_IN:.0f} mm"
        )
    return (w, h)


def declared_canvas_in(path: Path) -> tuple[float, float] | None:
    """The ``canvas_mm`` the manifest declares for a deliverable, in inches.

    Only for composites in the canonical directory; ``None`` means the figure
    declares no canvas and the historical 180 x 170 mm one applies.
    """
    path = Path(path)
    if path.parent.resolve() != FINAL.resolve():
        return None
    try:
        import yaml

        man = yaml.safe_load((FINAL / "manifest.yaml").read_text())
    except (OSError, ImportError):
        return None
    stem = path.stem[:-len("_partial")] if path.stem.endswith("_partial") else path.stem
    entry = ((man or {}).get("main") or {}).get(stem) or {}
    canvas = (entry.get("layout") or {}).get("canvas_mm")
    if canvas is None:
        return None
    return (float(canvas[0]) / MM_PER_IN, float(canvas[1]) / MM_PER_IN)


def assert_is_the_canvas(
    path: Path,
    *,
    tol_in: float = 0.02,
    canvas_in: tuple[float, float] | None = None,
) -> tuple[float, float]:
    """Refuse a composite that is not EXACTLY the canvas, in either direction.

    Under-size is a real defect and not a safe one.  A composite that comes out
    167 mm wide is scaled UP to 180 mm at typesetting, so every "7 pt" label in
    it prints at 7.5 pt and the whole point of specifying the sizes is lost.
    That is what ``savefig.bbox = "tight"`` in the shared rcParams does, and it
    is why :func:`save_composite` overrides it with an explicit full-canvas
    bounding box rather than passing ``bbox_inches=None`` -- which does NOT mean
    "the whole figure", it means "whatever rcParams says".

    ``canvas_in`` is a manifest-declared canvas (``canvas_mm``); it must fit the
    maximum box and the PDF must match it exactly.  Without it the historical
    180 x 170 mm canvas applies unchanged.
    """
    if canvas_in is None:
        canvas_in = declared_canvas_in(path)
    if canvas_in is None:
        w, h = assert_within_cap(path, tol_in=tol_in)
        want_w, want_h = MAX_W_IN, MAX_H_IN
    else:
        want_w, want_h = canvas_in
        if (want_w * MM_PER_IN > JOURNAL_MAX_W_MM + 0.05
                or want_h * MM_PER_IN > JOURNAL_MAX_H_MM + 0.05):
            raise FigureSizeViolation(
                f"{Path(path).name}: declared canvas {want_w * MM_PER_IN:.1f} x "
                f"{want_h * MM_PER_IN:.1f} mm exceeds the journal maximum "
                f"{JOURNAL_MAX_W_MM} x {JOURNAL_MAX_H_MM} mm")
        w, h = pdf_size_inches(path)
    if abs(w - want_w) > tol_in or abs(h - want_h) > tol_in:
        raise FigureSizeViolation(
            f"{Path(path).name} is {w * MM_PER_IN:.1f} x {h * MM_PER_IN:.1f} mm "
            f"but must be exactly {want_w * MM_PER_IN:.0f} x "
            f"{want_h * MM_PER_IN:.0f} mm; a composite that is not the canvas "
            f"is rescaled at typesetting and its declared font sizes stop being "
            f"true"
        )
    return (w, h)


# ---------------------------------------------------------------------------
# the composer
# ---------------------------------------------------------------------------
_SUPPRESS_ENV = ("CENSUS_SUPPRESS_PANEL_LETTER",)


def _make_axes(fig, gs, cell: Mapping[str, Any]):
    if "rect_mm" in cell:
        # [left, top, width, height] in mm, measured from the canvas's
        # top-left corner: the axes box (spines), not counting tick labels.
        x, top, w, h = (float(v) for v in cell["rect_mm"])
        fw, fh = fig.get_size_inches()
        W, H = fw * MM_PER_IN, fh * MM_PER_IN
        ax = fig.add_axes((x / W, (H - top - h) / H, w / W, h / H))
        twin = ax.twinx() if cell.get("twinx") else None
        return ax, twin
    r0 = int(cell.get("row", 0))
    c0 = int(cell.get("col", 0))
    r1 = r0 + int(cell.get("rowspan", 1))
    c1 = c0 + int(cell.get("colspan", 1))
    ax = fig.add_subplot(gs[r0:r1, c0:c1])
    twin = ax.twinx() if cell.get("twinx") else None
    return ax, twin


def compose(
    *,
    out_stem: Path,
    panels: Mapping[str, PanelFn],
    layout: Mapping[str, Any],
    data: Mapping[str, Any],
    sources: Sequence[Path],
    builder: str,
    figure_key: str,
    claim: str = "",
    formats: Sequence[str] = ("pdf", "png"),
    dpi: int = 600,
    source_map: SourceMap | None = None,
) -> dict[str, Any]:
    """Draw one composite at exactly the final size and record what made it.

    ``layout`` is the manifest's, not the builder's::

        grid:  {rows, cols, height_ratios, width_ratios,
                hspace, wspace, left, right, top, bottom}
        cells: [{letter, panel, row, col, rowspan, colspan, twinx,
                 letter_x, letter_y}, ...]

    Optional, CENSUS journal figures only::

        canvas_mm: [w, h]      write at exactly this size (must fit the journal maximum)
        style: census_journal     Liberation Sans, >= 8 pt text (checked on the
                               written PDF), PT sizes, titles from ctx.title
        cells[i].letter_x_mm   absolute letter position from the left edge
        cells[i].letter_dy_mm  letter/title baseline above the axes top

    Returns the provenance record for this composite.
    """
    apply_publication_style()
    smap = source_map if source_map is not None else SourceMap()

    grid = dict(layout.get("grid") or {})
    cells = list(layout.get("cells") or [])
    if not cells:
        raise ValueError(f"{figure_key}: the layout declares no cells")

    canvas_mm = layout.get("canvas_mm")
    canvas_in = None if canvas_mm is None else (
        float(canvas_mm[0]) / MM_PER_IN, float(canvas_mm[1]) / MM_PER_IN)
    style = str(layout.get("style") or "")
    if style not in ("", "census_journal"):
        raise ValueError(f"{figure_key}: unknown style {style!r}")
    journal = style == "census_journal"

    with census_style() if journal else nullcontext():
        return _compose_inner(
            out_stem=out_stem, panels=panels, grid=grid, cells=cells,
            data=data, sources=sources, builder=builder,
            figure_key=figure_key, claim=claim, formats=formats, dpi=dpi,
            smap=smap, canvas_in=canvas_in, journal=journal)


def _place_letter_and_title(fig, ax, cell: Mapping[str, Any], letter: str,
                            title: str) -> None:
    """Letter at an absolute x (mm); the panel message on the same baseline."""
    fw, fh = fig.get_size_inches()
    pos = ax.get_position()
    if "letter_x_mm" in cell:
        x_fig = float(cell["letter_x_mm"]) / (fw * MM_PER_IN)
    else:
        x_fig = pos.x0 + float(cell.get("letter_dx_mm", -10.0)) / (fw * MM_PER_IN)
    y_fig = pos.y1 + float(cell.get("letter_dy_mm", 3.5)) / (fh * MM_PER_IN)
    if letter:
        fig.text(x_fig, y_fig, letter, fontsize=PT.LETTER, fontweight="bold",
                 ha="left", va="baseline", color=INK)
    if title:
        gap = (PT.LETTER * 0.62 + 4.5) / PT_PER_IN / fw   # letter width + gap
        fig.text(x_fig + (gap if letter else 0.0), y_fig, title,
                 fontsize=PT.TITLE, ha="left", va="baseline", color=INK)


def _compose_inner(*, out_stem, panels, grid, cells, data, sources, builder,
                   figure_key, claim, formats, dpi, smap, canvas_in,
                   journal) -> dict[str, Any]:
    fig = plt.figure(figsize=canvas_in or (MAX_W_IN, MAX_H_IN))
    gs = fig.add_gridspec(
        int(grid.get("rows", 1)),
        int(grid.get("cols", 1)),
        height_ratios=grid.get("height_ratios"),
        width_ratios=grid.get("width_ratios"),
        hspace=float(grid.get("hspace", 0.5)),
        wspace=float(grid.get("wspace", 0.4)),
        left=float(grid.get("left", 0.09)),
        right=float(grid.get("right", 0.95)),
        top=float(grid.get("top", 0.95)),
        bottom=float(grid.get("bottom", 0.07)),
    )

    drawn: list[dict[str, Any]] = []
    for cell in cells:
        key = str(cell["panel"])
        letter = str(cell.get("letter", ""))
        if key not in panels:
            raise KeyError(
                f"{figure_key}: the manifest asks for panel {key!r}, which "
                f"{builder} does not define (it has {sorted(panels)})"
            )
        ax, twin = _make_axes(fig, gs, cell)
        ctx = PanelContext(data=data, src=smap, panel=key, letter=letter,
                           twin=twin)
        panels[key](ax, ctx)
        if journal:
            _place_letter_and_title(fig, ax, cell, letter, ctx.title)
            drawn.append({"panel": key, "letter": letter,
                          "row": cell.get("row", 0), "col": cell.get("col", 0)})
            continue
        # The letter is the manifest's, stamped here so the panel function
        # never learns which figure it is in.  A panel-letter suppression flag is
        # cleared for the stamp: these panels carry no letter of their own, so
        # honouring it would produce a lettered layout with no letters.
        saved = {k: os.environ.pop(k, None) for k in _SUPPRESS_ENV}
        try:
            if letter:
                add_panel_letter(
                    ax,
                    letter,
                    x_offset=float(cell.get("letter_x", -0.16)),
                    y_offset=float(cell.get("letter_y", 1.02)),
                    fontsize=FONT_SIZE_PANEL_LETTER,
                )
        finally:
            for k, v in saved.items():
                if v is not None:
                    os.environ[k] = v
        drawn.append({"panel": key, "letter": letter,
                      "row": cell.get("row", 0), "col": cell.get("col", 0)})

    out_stem = Path(out_stem)
    written = save_composite(fig, out_stem, formats=formats, dpi=dpi)
    plt.close(fig)

    pdf = next((p for p in written if p.suffix == ".pdf"), None)
    if pdf is None:
        raise ValueError(f"{figure_key}: no PDF written, so the size is unverified")
    w_in, h_in = assert_is_the_canvas(pdf, canvas_in=canvas_in)

    text_pt = pdf_text_sizes(pdf)
    if journal:
        if not text_pt:
            raise FigureSizeViolation(f"{figure_key}: no text found in {pdf.name}")
        if min(text_pt) < PT.MIN - 1e-3:
            raise FigureSizeViolation(
                f"{figure_key}: smallest text in {pdf.name} is "
                f"{min(text_pt):.2f} pt; every glyph must be >= {PT.MIN} pt")

    smap.write_tsv(out_stem.with_name(out_stem.name + "_source_map.tsv"))

    cap = (JOURNAL_MAX_W_MM, JOURNAL_MAX_H_MM) if canvas_in else (
        round(MAX_W_IN * MM_PER_IN), round(MAX_H_IN * MM_PER_IN))
    record = {
        "figure_key": figure_key,
        "builder": builder,
        "claim": claim,
        "built_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(
            timespec="seconds"),
        "panels": drawn,
        "size_mm": [round(w_in * MM_PER_IN, 2), round(h_in * MM_PER_IN, 2)],
        "size_cap_mm": list(cap),
        "text_pt_min": round(min(text_pt), 2) if text_pt else None,
        "text_pt_max": round(max(text_pt), 2) if text_pt else None,
        "style": "census_journal" if journal else "shared",
        "written": [rel(p) for p in written],
        "source_map_rows": len(smap.rows),
        "sources": {
            rel(p): sha256(p) for p in sorted(set(Path(s) for s in sources))
            if Path(p).exists()
        },
        "sources_missing": [
            rel(p) for p in sorted(set(Path(s) for s in sources))
            if not Path(p).exists()
        ],
    }
    out_stem.with_name(out_stem.name + "_provenance.json").write_text(
        json.dumps(record, indent=2, sort_keys=True) + "\n")
    return record


def save_composite(
    fig,
    out_stem: Path,
    *,
    formats: Sequence[str] = ("pdf", "png"),
    dpi: int = 600,
) -> list[Path]:
    """Write at exactly the figure's own size -- no tight bounding box.

    See the module docstring: the tight box is what let both existing figures
    leave the cap, and it also changes the printed font size, because a canvas
    that comes out narrower than 180 mm is scaled up at typesetting.
    """
    from matplotlib.transforms import Bbox

    out_stem = Path(out_stem)
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    # `bbox_inches=None` does not mean "the whole figure" -- it means "defer to
    # rcParams", and the shared style sets `savefig.bbox = "tight"`.  The full
    # canvas has to be named.
    full = Bbox.from_bounds(0.0, 0.0, *fig.get_size_inches())
    written: list[Path] = []
    for fmt in formats:
        p = out_stem.with_suffix(f".{fmt}")
        fig.savefig(p, dpi=dpi, bbox_inches=full, pad_inches=0.0,
                    transparent=False)
        written.append(p)
    return written
