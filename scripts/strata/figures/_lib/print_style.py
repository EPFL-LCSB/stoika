"""Single figure style for the STRATA BMC print figure set.

Every figure in ``render_figures.py`` is drawn through these helpers so that
fonts, semantic colours, panel letters, log ticks, margins and legends are
identical across the set, and so that the quality checks (minimum type size,
text overlap, panel-letter alignment, page size) run on every figure.
"""
from __future__ import annotations

import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/strata_bmc_print_v3_mpl")
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from matplotlib.transforms import Bbox
import matplotlib.ticker
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator
import numpy as np

MM = 1 / 25.4
WIDTH_MM = 170.0
MAX_ARTWORK_MM = 200.0  # 225 mm page allowance minus ~25 mm caption
FONT = "Liberation Sans"

# Type scale (points at final 170 mm width).
LETTER_PT = 10.0
TITLE_PT = 8.5
LABEL_PT = 8.5
TICK_PT = 8.0
ANNOT_PT = 8.0
LEGEND_PT = 8.0
MIN_PT = 8.0

# Semantic colours (Okabe-Ito based), fixed across every figure.
STRATA = "#0072B2"
PYTHON = "#E69F00"  # COBRApy / optlang / pyTFA baseline
GUROBI_ROW = "#606060"  # direct gurobipy, per-row addLConstr
GUROBI_MATRIX = "#9E9E9E"  # direct gurobipy matrix API
NATIVE = "#606060"  # native prepared artifacts
INK = "#222222"
BIO = "#444444"  # neutral edge for the biological layer (white fill)
MUTED = "#555555"
GRID = "#E8E8E8"
# Model colours: used ONLY when a line plot must separate models.
MODEL = {"PUB_EC": "#009E73", "PUB_SC": "#CC79A7", "PUB_HS": "#56B4E9"}
# One sequential blue-grey family for component stacks (dark -> light).
COMPONENTS = ["#17324D", "#3F6787", "#7397B5", "#AFC4D6", "#E8EDF2"]
# ONE component mapping for every stacked figure (Fig 3B, S3).
COMPONENT_STYLE = {
    "Construction": {"facecolor": "#17324D", "edgecolor": "white", "hatch": None},
    "Setup": {"facecolor": "#3F6787", "edgecolor": "white", "hatch": None},
    "Switching": {"facecolor": "#7397B5", "edgecolor": "white", "hatch": None},
    "Solve": {"facecolor": "#AFC4D6", "edgecolor": "white", "hatch": None},
    "Extract + check": {"facecolor": "#AFC4D6", "edgecolor": "#3F6787", "hatch": "////"},
    "Remainder": {"facecolor": "#E8EDF2", "edgecolor": "#8A99A8", "hatch": None},
}

ROUTE_COLOR = {"P": PYTHON, "S": STRATA, "G": GUROBI_ROW, "M": GUROBI_MATRIX}
ROUTE_NAME = {"P": "optlang", "S": "STRATA", "G": "Gurobi per-row",
              "M": "Gurobi matrix API"}
ROUTE_ORDER = ["P", "S", "G", "M"]
CASES = ["PUB_EC", "PUB_SC", "PUB_HS"]
NAMES = {"PUB_EC": "iJO1366", "PUB_SC": "Yeast8.3.4", "PUB_HS": "Recon3D"}

# Use the shared publication style of the package, with the BMC
# 8 pt floor and a fixed 170 mm canvas. Import only this solver-free module.
import importlib.util
from pathlib import Path
_style_path = Path(__file__).resolve().parents[4] / "src/stoika/visualization/publication_style.py"
_spec = importlib.util.spec_from_file_location("strata_print_publication_style", _style_path)
_publication = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_publication)
_publication.apply_publication_style(font_family=FONT, extra_rc={
    "font.family": [FONT, "DejaVu Sans"], "font.size": LABEL_PT, "axes.labelsize": LABEL_PT, "axes.titlesize": TITLE_PT,
    "xtick.labelsize": TICK_PT, "ytick.labelsize": TICK_PT,
    "legend.fontsize": LEGEND_PT, "pdf.fonttype": 42, "ps.fonttype": 42,
    "svg.fonttype": "none", "svg.hashsalt": "strata-bmc-print-v3", "savefig.facecolor": "white", "figure.facecolor": "white",
    "savefig.bbox": None, "axes.linewidth": 0.65, "lines.linewidth": 1.15,
    "xtick.major.width": 0.65, "ytick.major.width": 0.65,
    "xtick.major.size": 3.0, "ytick.major.size": 3.0,
    "hatch.linewidth": 0.5, "mathtext.fontset": "dejavusans", "axes.unicode_minus": True,
})



class Layout:
    """A figure whose geometry is specified in millimetres.

    Axes are placed with :meth:`axes` from absolute millimetre boxes so that
    panel widths and y-axis margins are identical within a column.
    """

    def __init__(self, height_mm: float):
        if height_mm > MAX_ARTWORK_MM:
            raise ValueError(f"Artwork {height_mm} mm exceeds {MAX_ARTWORK_MM} mm")
        self.height = height_mm
        self.fig = plt.figure(figsize=(WIDTH_MM * MM, height_mm * MM))
        self.letters: list[dict] = []

    def fx(self, mm):
        return mm / WIDTH_MM

    def fy(self, mm_from_top):
        return 1 - mm_from_top / self.height

    def axes(self, left, top, width, height, **kwargs):
        """Axes box in mm: ``left`` from the page left, ``top`` from the page top."""
        return self.fig.add_axes([self.fx(left), self.fy(top + height), self.fx(width),
                                  height / self.height], **kwargs)

    def panel(self, ax, letter, title, letter_x_mm, column=0, gap_mm=4.5):
        """Letter at a fixed column x; title immediately after; both above the axes."""
        top = ax.get_position().y1
        y = top + 2.4 / self.height
        self.fig.text(self.fx(letter_x_mm), y, letter, fontsize=LETTER_PT, fontweight="bold",
                      ha="left", va="baseline")
        self.fig.text(self.fx(letter_x_mm + gap_mm), y, title, fontsize=TITLE_PT,
                      fontweight="normal", color=MUTED, ha="left", va="baseline")
        if len(title) > 40:
            raise ValueError(f"Panel title too long: {title!r}")
        self.letters.append({"letter": letter, "x_mm": letter_x_mm, "column": column,
                             "title": title})

    def legend(self, handles, labels, ncol=None, top_mm=1.5, x_mm=None, **kwargs):
        if self.fig.legends:
            raise ValueError("Exactly one legend per figure")
        x = 0.5 if x_mm is None else self.fx(x_mm)
        return self.fig.legend(handles, labels, loc="upper center",
                               bbox_to_anchor=(x, self.fy(top_mm)), ncol=ncol or len(labels),
                               frameon=False, fontsize=LEGEND_PT, handlelength=1.6,
                               handletextpad=0.5, columnspacing=1.4, borderaxespad=0)


def clean(ax, grid_axis="y"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, linewidth=0.4)
    ax.tick_params(labelsize=TICK_PT)
    for axis, scale in ((ax.xaxis, ax.get_xscale()), (ax.yaxis, ax.get_yscale())):
        if scale == "linear" and type(axis.get_major_formatter()) is matplotlib.ticker.ScalarFormatter:
            axis.set_major_formatter(FuncFormatter(plain))


def plain(value, _pos=None):
    """Linear tick label: thousands separators, no float noise."""
    if abs(value - round(value)) < 1e-9:
        return f"{round(value):,d}"
    return f"{value:.6g}"


def component_patch(name):
    st = COMPONENT_STYLE[name]
    return Patch(facecolor=st["facecolor"], edgecolor=st["edgecolor"], hatch=st["hatch"], linewidth=0.5)


def component_barh(ax, y, width, left, name, height=0.62):
    st = COMPONENT_STYLE[name]
    if width > 0:
        ax.barh(y, width, left=left, height=height, color=st["facecolor"], edgecolor=st["edgecolor"],
                hatch=st["hatch"], linewidth=0.5)


def blank(ax):
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")


def decimal(value: float) -> str:
    if value >= 1 and float(value).is_integer():
        return f"{value:,.0f}"
    return f"{value:.10f}".rstrip("0").rstrip(".")


def log_axis(ax, axis="y", lo=None, hi=None, ticks=None, floor_decade=True):
    """Log axis with decade ticks labelled as plain decimals (>= 3 labels).

    ``ticks`` overrides the decades (used only for ratio axes centred on 1).
    """
    getter = ax.get_ylim if axis == "y" else ax.get_xlim
    setter = ax.set_ylim if axis == "y" else ax.set_xlim
    scale = ax.set_yscale if axis == "y" else ax.set_xscale
    scale("log")
    a, b = getter()
    lo = lo if lo is not None else a
    hi = hi if hi is not None else b
    if ticks is None and floor_decade:
        lo = 10.0 ** np.floor(np.log10(lo) + 1e-9)
    if ticks is None:
        # Decades inside the data limits; widen to the nearest decade only
        # until at least three labelled decades are visible.
        d0, d1 = int(np.ceil(np.log10(lo) - 1e-9)), int(np.floor(np.log10(hi) + 1e-9))
        while d1 - d0 < 2:
            if np.log10(lo) - (d0 - 1) <= (d1 + 1) - np.log10(hi):
                d0 -= 1
                lo = min(lo, 10.0 ** d0)
            else:
                d1 += 1
                hi = max(hi, 10.0 ** d1)
        ticks = [10.0 ** k for k in range(d0, d1 + 1)]
    setter(lo, hi)
    target = ax.yaxis if axis == "y" else ax.xaxis
    target.set_major_locator(FixedLocator(ticks))
    target.set_major_formatter(FuncFormatter(lambda v, _: decimal(v)))
    target.set_minor_locator(NullLocator())
    target.set_minor_formatter(NullFormatter())
    shown = [t for t in ticks if lo * 0.999 <= t <= hi * 1.001]
    if len(shown) < 3:
        raise ValueError("Log axis shows fewer than three labelled ticks")
    return ticks


def range_bar(ax, x, cell, color, width, hatch=None, horizontal=False, label=None,
              face=None):
    """Median point with observed min–max interval (dot-plot grammar).

    The public helper name is retained so numerical loaders and grouping are
    unchanged. A formerly hatched/white median bar becomes an open square;
    filled median bars become filled points. Whiskers retain both endpoints.
    """
    med, lo, hi = cell["median"], cell["min"], cell["max"]
    open_marker = bool(hatch) or face == "white"
    marker = "s" if open_marker else "o"
    # Direct native routes use shapes as well as grey levels.
    if not open_marker and color == GUROBI_ROW:
        marker = "D"
    elif not open_marker and color == GUROBI_MATRIX:
        marker = "s"
    kw = dict(fmt=marker, color=color, ecolor=color, elinewidth=0.9,
              markersize=4.3, markeredgewidth=0.8,
              markerfacecolor="white" if open_marker else color,
              capsize=1.6, capthick=0.8, label=label, zorder=3)
    if horizontal:
        ax.errorbar(med, x, xerr=[[med - lo], [hi - med]], **kw)
    else:
        ax.errorbar(x, med, yerr=[[med - lo], [hi - med]], **kw)


def box(ax, x, y, w, h, text, color=STRATA, fontsize=LABEL_PT, fill_alpha="14", weight=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.015",
                                facecolor=color + fill_alpha, edgecolor="#777777", linewidth=0.65,
                                clip_on=False))
    return ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fontsize,
                   linespacing=1.35, fontweight=weight)


def arrow(ax, start, end, color=MUTED, lw=0.9):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=9,
                                 linewidth=lw, color=color, shrinkA=0, shrinkB=0))


# --------------------------------------------------------------------------- QA

def visible_texts(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    out = []
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        # Skip tick labels that the axis does not draw (outside the view limits).
        ext = t.get_window_extent(renderer)
        if ext.width == 0 or ext.height == 0:
            continue
        out.append((t, ext))
    # Deduplicate (findobj can yield the same artist twice through containers).
    seen, unique = set(), []
    for t, e in out:
        if id(t) not in seen:
            seen.add(id(t))
            unique.append((t, e))
    return unique, renderer


def _drawn_ticklabels(fig):
    drawn = set()
    for ax in fig.axes:
        if not ax.axison:
            continue
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                loc = tick.get_loc()
                if loc is None:
                    continue
                inside = lo - 1e-12 * max(1, abs(lo)) <= loc <= hi + 1e-12 * max(1, abs(hi))
                if inside:
                    drawn.add(id(tick.label1))
                    drawn.add(id(tick.label2))
    return drawn


def audit(layout: Layout):
    """Minimum type size, overlaps, canvas containment, letter alignment, size."""
    fig = layout.fig
    texts, renderer = visible_texts(fig)
    drawn = _drawn_ticklabels(fig)
    ticklabels = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                ticklabels.add(id(tick.label1))
                ticklabels.add(id(tick.label2))
    texts = [(t, e) for t, e in texts if id(t) not in ticklabels or id(t) in drawn]
    # Also exclude labels of axes that are switched off.
    off = set()
    for ax in fig.axes:
        if not ax.axison:
            off.update(id(x) for x in [ax.xaxis.label, ax.yaxis.label])
            for axis in (ax.xaxis, ax.yaxis):
                for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                    off.update([id(tick.label1), id(tick.label2)])
    texts = [(t, e) for t, e in texts if id(t) not in off]
    sizes = [t.get_fontsize() for t, _ in texts]
    small = [(t.get_text(), t.get_fontsize()) for t, _ in texts if t.get_fontsize() < MIN_PT - 1e-9]
    overlaps = []
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            a, b = texts[i][1], texts[j][1]
            if a.overlaps(b):
                inter_w = min(a.x1, b.x1) - max(a.x0, b.x0)
                inter_h = min(a.y1, b.y1) - max(a.y0, b.y0)
                if inter_w > 0.5 and inter_h > 0.5:
                    overlaps.append([texts[i][0].get_text(), texts[j][0].get_text()])
    W, H = fig.bbox.width, fig.bbox.height
    outside = [t.get_text() for t, e in texts
               if e.x0 < -1 or e.y0 < -1 or e.x1 > W + 1 or e.y1 > H + 1]
    outside += artists_outside(fig, renderer)
    columns = {}
    for item in layout.letters:
        columns.setdefault(item["column"], set()).add(round(item["x_mm"], 3))
    misaligned = {c: sorted(xs) for c, xs in columns.items() if len(xs) > 1}
    fonts = sorted({t.get_fontname() for t, _ in texts})
    result = {
        "size_mm": [round(v / MM, 3) for v in fig.get_size_inches()],
        "minimum_font_pt": min(sizes) if sizes else None,
        "text_objects_checked": len(texts),
        "below_minimum": small, "overlapping_text_pairs": overlaps,
        "outside_canvas": outside, "panel_letters": layout.letters,
        "misaligned_letter_columns": misaligned, "font_names": fonts,
        "legend_count": len(fig.legends) + sum(ax.get_legend() is not None for ax in fig.axes),
    }
    result["passed"] = (not small and not overlaps and not outside and not misaligned
                        and result["size_mm"][1] <= MAX_ARTWORK_MM
                        and result["legend_count"] <= 1)
    return result


def artists_outside(fig, renderer, tol=1.0):
    """Every drawn patch, line and collection must lie inside the canvas.

    Clipping is honoured (a bar clipped by its axes counts only its visible
    part). In schematic (axis-off) panels a patch clipped by the axes box would
    be cut visually, so there the UNclipped extent must lie inside the axes.
    """
    from matplotlib.collections import Collection
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch as _P
    W, H = fig.bbox.width, fig.bbox.height
    bad = []
    canvas = Bbox([[-tol, -tol], [W + tol, H + tol]])
    # Tick marks and grid lines are drawn by their axis only when inside the
    # view interval (the axis does its own culling), so they are not audited.
    tick_parts = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                tick_parts.update(id(x) for x in (tick.tick1line, tick.tick2line, tick.gridline))
    for art in fig.findobj(lambda a: isinstance(a, (_P, Line2D, Collection))):
        if not art.get_visible() or art is fig.patch or id(art) in tick_parts:
            continue
        if any(art is ax.patch for ax in fig.axes):
            continue
        try:
            ext = art.get_window_extent(renderer)
        except Exception:  # noqa: BLE001
            continue
        if ext.width == 0 and ext.height == 0:
            continue
        if not np.isfinite(ext.bounds).all():
            continue
        ax = getattr(art, "axes", None)
        if art.get_clip_on() and art.get_clip_box() is not None:
            clipped = Bbox.intersection(ext, art.get_clip_box())
            if ax is not None and not ax.axison and clipped is not None:
                if (ext.x0 < clipped.x0 - tol or ext.x1 > clipped.x1 + tol or ext.y0 < clipped.y0 - tol
                        or ext.y1 > clipped.y1 + tol):
                    bad.append(f"clipped schematic {type(art).__name__} {[round(v) for v in ext.bounds]}")
            ext = clipped
            if ext is None:
                continue
        if ext.x0 < canvas.x0 or ext.y0 < canvas.y0 or ext.x1 > canvas.x1 or ext.y1 > canvas.y1:
            bad.append(f"{type(art).__name__} {[round(v) for v in ext.bounds]}")
    return bad
