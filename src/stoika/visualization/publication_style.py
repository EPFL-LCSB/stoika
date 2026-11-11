# File: src/stoika/visualization/publication_style.py
"""Publication-quality matplotlib styling for stoika outputs.

Purpose
-------
One import, one call, no Illustrator. Use this module to make figures produced
by notebooks under ``scripts/`` or ``notebooks/`` land on the page already in
camera-ready form: consistent fonts, clean spines, outward ticks, legends
outside the plot area, and a colorblind-safe paper-friendly palette.

The style targets Nature / Cell / PLOS-family conventions but is generic
enough for any high-impact journal. See ``docs/figure_style_guide.md`` for the
full specification.

Usage
-----

    from stoika.visualization.publication_style import (
        apply_publication_style,
        setup_axes,
        add_panel_letter,
        save_publication_figure,
        PUBLICATION_COLORS,
    )

    apply_publication_style()  # call once at notebook start

    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    ax.scatter(x, y, color=PUBLICATION_COLORS["substrate"])
    ax.set_xlabel("model yield γᵢ = |αᵢ|")
    ax.set_ylabel("dTFA mean yield γᵢ = |vᵢ|/μ")
    setup_axes(ax)
    add_panel_letter(ax, "d")
    save_publication_figure(fig, "figures/panel_d", formats=("pdf", "png"))

Rationale
---------
- Helvetica → Arial fallback because most journals require Helvetica/Arial.
- ``pdf.fonttype = 42`` (TrueType) so the PDF remains editable in Illustrator
  as an escape hatch, and so text remains searchable.
- ``svg.fonttype = "none"`` so SVG output preserves text as text (not paths).
- Outward ticks and hidden top/right spines match modern Nature style.
"""
from __future__ import annotations

import logging
import os
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import matplotlib as mpl
import matplotlib.pyplot as plt

__all__ = [
    "PUBLICATION_COLORS",
    "OKABE_ITO",
    "categorical_palette",
    "FIGURE_SIZE_SINGLE",
    "FIGURE_SIZE_DOUBLE",
    "FIGURE_SIZE_PANEL",
    "FIGURE_SIZE_SQUARE_LARGE",
    "FIGURE_SIZE_NMETH_DOUBLE",
    "FIGURE_SIZE_NMETH_FULL",
    "FONT_SIZE_AXIS_LABEL",
    "FONT_SIZE_TICK_LABEL",
    "FONT_SIZE_LEGEND",
    "FONT_SIZE_ANNOTATION",
    "FONT_SIZE_PANEL_LETTER",
    "apply_publication_style",
    "setup_axes",
    "add_panel_letter",
    "place_legend_outside",
    "color_secondary_axis",
    "add_identity_line_with_band",
    "label_points",
    "save_publication_figure",
    "publication_style_context",
]

logger = logging.getLogger(__name__)

# ============================================================================
# Palette — Okabe-Ito colorblind-safe, print-friendly, legible in grayscale.
# ============================================================================
# Convention used throughout stoika manuscripts (Okabe-Ito colorblind-safe
# palette; only the grays are bespoke):
#   substrate / uptake      → blue       #0072B2
#   product / secretion     → orange     #E69F00
#   biomass / reference     → near-black #1F1F1F (softer than #000)
#   accent / growth rate    → vermillion #D55E00 (dual-axis; kept distinct from
#                             the orange secretion hue now that product = orange)
#   neutral / grouped minor → medium gray #9E9E9E
#   reference line (y=x)    → dark gray   #606060
#   confidence band         → light gray  #CCCCCC (use alpha≈0.3)
# Migrated from the muted v5 set to Okabe-Ito for rigorous CVD safety and to
# agree with the Fig. 1 brief (§8). NOTE: the key names "accent_orange" and
# "secondary_teal" are now historical — they hold vermillion and sky blue
# respectively; left un-renamed to avoid breaking existing call sites.

PUBLICATION_COLORS: dict[str, str] = {
    "substrate": "#0072B2",
    "product": "#E69F00",
    "biomass": "#1F1F1F",
    "accent_orange": "#D55E00",
    "neutral": "#9E9E9E",
    "reference_line": "#606060",
    "confidence_band": "#CCCCCC",
    # Extended palette for categorical data beyond the primary three
    "secondary_green": "#009E73",
    "secondary_purple": "#CC79A7",
    "secondary_teal": "#56B4E9",
}

# ----------------------------------------------------------------------------
# Concept-figure (Fig. 1) semantic aliases.
# ----------------------------------------------------------------------------
# A framework schematic needs names for uptake, secretion, the
# constitutive core, the optional pool, and the Chebyshev representative. Map
# them onto EXISTING hexes so the concept figure stays coherent with the data
# figures (Figs 2-6). This block is purely additive — it introduces no new hex
# and changes no existing key, so figures already rendered do not drift.
#
# Mapping rationale:
#   uptake / secretion reuse the substrate / product hues so the inward/outward
#   exchange grammar in Fig. 1 matches the substrate/product curves elsewhere
#   (uptake is the substrate blue, secretion the product orange).
#   core/optional/representative borrow the categorical extras
#   (green / sky-blue / purple). accent_orange (#D55E00 vermillion) is
#   deliberately NOT reused here: it carries the dual-axis growth-rate meaning
#   in Fig. 4, and reusing it would create a cross-figure color clash.
# In Fig. 1, optional pool must also carry hollow + dashed encoding so it never
# rests on the sky-blue hue alone (optional sky-blue vs the uptake blue is the
# fragile pair).
PUBLICATION_COLORS.update(
    {
        "uptake": PUBLICATION_COLORS["substrate"],                # #0072B2 blue     — inward exchange + substrate curve
        "secretion": PUBLICATION_COLORS["product"],               # #E69F00 orange   — outward exchange
        "core": PUBLICATION_COLORS["secondary_green"],            # #009E73 green    — constitutive core (solid fill, solid edge)
        "optional": PUBLICATION_COLORS["secondary_teal"],         # #56B4E9 sky blue — optional pool (hollow node, dashed edge)
        "representative": PUBLICATION_COLORS["secondary_purple"],  # #CC79A7 purple   — Chebyshev representative (accent dot)
    }
)

# ----------------------------------------------------------------------------
# The Okabe-Ito source list.
# ----------------------------------------------------------------------------
# PUBLICATION_COLORS above is *drawn from* this palette (that is what the v5 ->
# Okabe-Ito migration did); this exposes the ordered list itself, for callers
# that index a categorical series rather than name a semantic role.
#
# Added 2026-08-03 so the two bee supplementary builders can stop importing a
# machine-local style module outside the repository, which made Supplementary Figs S11-S15
# unregenerable from a fresh clone. Values are copied verbatim from that module,
# so the switch is byte-neutral for those figures.
#
# NOTE: unlike the skills copy, `apply_publication_style` here deliberately does
# NOT set `axes.prop_cycle` to this palette. Every figure in this repo already
# renders against matplotlib's default cycle; changing it would silently redraw
# Figs 2-6. Index OKABE_ITO explicitly instead of relying on a cycle.
OKABE_ITO: list[str] = [
    "#000000",  # 0 black
    "#E69F00",  # 1 orange       — PUBLICATION_COLORS["product"]
    "#56B4E9",  # 2 sky blue     — PUBLICATION_COLORS["secondary_teal"]
    "#009E73",  # 3 bluish green — PUBLICATION_COLORS["secondary_green"]
    "#F0E442",  # 4 yellow       — poor contrast on white; see categorical_palette
    "#0072B2",  # 5 blue         — PUBLICATION_COLORS["substrate"]
    "#D55E00",  # 6 vermillion   — PUBLICATION_COLORS["accent_orange"]
    "#CC79A7",  # 7 reddish purple — PUBLICATION_COLORS["secondary_purple"]
]


def categorical_palette(n: int, *, drop_yellow_on_white: bool = True) -> list[str]:
    """Return *n* colorblind-safe categorical colors in Okabe-Ito order.

    For *unordered* groups (strain, species, treatment). Ordered data wants a
    sequential scale and centered data a diverging one — never a rainbow.

    Parameters
    ----------
    n
        Number of distinct categories. Past ~6-8 the hues stop being
        distinguishable; prefer small multiples or grouping over more colors.
    drop_yellow_on_white
        Skip Okabe-Ito yellow (#F0E442), which has too little contrast on a
        white background. Default True.
    """
    base = [c for c in OKABE_ITO if not (drop_yellow_on_white and c == "#F0E442")]
    if n <= len(base):
        return base[:n]
    warnings.warn(
        f"Requested {n} categorical colors but only {len(base)} are reliably "
        "distinguishable; colors will repeat. Consider small multiples or "
        "grouping instead of more colors.",
        stacklevel=2,
    )
    return [base[i % len(base)] for i in range(n)]


# ============================================================================
# Standard figure dimensions (inches)
# Column widths:
#   single 89 mm, double 183 mm, or double 180 mm
#   Maximum canvas height across the portfolio: 170 mm (room for legend below)
# The *_NMETH_* sizes are the 180 mm double-column variant.
# ============================================================================

FIGURE_SIZE_SINGLE: tuple[float, float] = (3.5, 3.0)        # ~89 mm × 76 mm
FIGURE_SIZE_DOUBLE: tuple[float, float] = (7.2, 3.5)        # ~183 mm × 89 mm  (Nature general)
FIGURE_SIZE_PANEL: tuple[float, float] = (3.5, 3.5)         # square panel, ~89 × 89 mm
FIGURE_SIZE_SQUARE_LARGE: tuple[float, float] = (5.0, 5.0)  # ~127 × 127 mm
FIGURE_SIZE_NMETH_DOUBLE: tuple[float, float] = (7.087, 3.5)  # 180 mm × 89 mm
FIGURE_SIZE_NMETH_FULL: tuple[float, float] = (7.087, 6.7)    # 180 mm × 170 mm — max canvas
                                                              # for multi-row composites; leaves
                                                              # room below for the legend block.


# ============================================================================
# Font sizes — Nature portfolio caps standard text at 7 pt and panel letters
# at 8 pt bold. Hard floor everywhere is 5 pt; do not go below it.
# Reference: https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/
# ============================================================================

FONT_SIZE_AXIS_LABEL: int = 7        # Nature ceiling for "all other text"
FONT_SIZE_TICK_LABEL: int = 7
FONT_SIZE_LEGEND: int = 7
FONT_SIZE_ANNOTATION: int = 6
FONT_SIZE_PANEL_LETTER: int = 8      # Nature spec: 8 pt bold, lowercase a, b, c


# ============================================================================
# Line / tick / spine geometry
# ============================================================================

SPINE_WIDTH: float = 0.75
TICK_WIDTH: float = 0.75
TICK_LENGTH: float = 3.0
MINOR_TICK_LENGTH: float = 1.75
DATA_LINE_WIDTH: float = 1.0
DEFAULT_MARKER_SIZE: float = 5.0

# ============================================================================
# Main entry point
# ============================================================================


def apply_publication_style(
    *,
    font_family: str | Sequence[str] | None = None,
    extra_rc: Mapping[str, Any] | None = None,
) -> None:
    """Apply global matplotlib rcParams for publication-quality figures.

    Call once at notebook start (ideally immediately after ``import matplotlib``).
    Idempotent — safe to call multiple times.

    Parameters
    ----------
    font_family
        Override the sans-serif font chain. Accepts either a single name
        (``"Helvetica"``) or a list of fallbacks. Defaults to a chain that
        works on macOS, Linux and Windows without manual font installs.
    extra_rc
        Extra rcParams to merge on top (e.g. ``{"figure.dpi": 200}``).

    Notes
    -----
    If Helvetica is unavailable, matplotlib silently falls back to the next
    entry in the list. You can verify what's actually being used with::

        import matplotlib.font_manager as fm
        print(fm.findfont("Helvetica"))

    On Linux, install ``fonts-liberation`` (apt) or ``liberation-fonts-common``
    (dnf) — Liberation Sans is a metric-compatible Helvetica substitute.
    """
    if font_family is None:
        font_chain: list[str] = [
            "Helvetica",
            "Helvetica Neue",
            "Arial",
            "Liberation Sans",
            "DejaVu Sans",
        ]
    elif isinstance(font_family, str):
        font_chain = [font_family, "Arial", "Liberation Sans", "DejaVu Sans"]
    else:
        font_chain = list(font_family)

    rc: dict[str, Any] = {
        # ----- typography -----
        "font.family": "sans-serif",
        "font.sans-serif": font_chain,
        "font.size": FONT_SIZE_TICK_LABEL,
        "axes.labelsize": FONT_SIZE_AXIS_LABEL,
        "axes.titlesize": FONT_SIZE_AXIS_LABEL,
        "axes.labelweight": "normal",
        "axes.titleweight": "normal",
        "xtick.labelsize": FONT_SIZE_TICK_LABEL,
        "ytick.labelsize": FONT_SIZE_TICK_LABEL,
        "legend.fontsize": FONT_SIZE_LEGEND,
        "legend.title_fontsize": FONT_SIZE_LEGEND,
        # ----- axes / spines -----
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.bottom": True,
        "axes.spines.left": True,
        "axes.linewidth": SPINE_WIDTH,
        "axes.edgecolor": "#1F1F1F",
        "axes.labelcolor": "#1F1F1F",
        "axes.axisbelow": True,  # gridlines behind data if ever enabled
        # ----- ticks -----
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": TICK_LENGTH,
        "ytick.major.size": TICK_LENGTH,
        "xtick.minor.size": MINOR_TICK_LENGTH,
        "ytick.minor.size": MINOR_TICK_LENGTH,
        "xtick.major.width": TICK_WIDTH,
        "ytick.major.width": TICK_WIDTH,
        "xtick.minor.width": TICK_WIDTH * 0.75,
        "ytick.minor.width": TICK_WIDTH * 0.75,
        "xtick.color": "#1F1F1F",
        "ytick.color": "#1F1F1F",
        "xtick.major.pad": 3.0,
        "ytick.major.pad": 3.0,
        # ----- lines / markers -----
        "lines.linewidth": DATA_LINE_WIDTH,
        "lines.markersize": DEFAULT_MARKER_SIZE,
        "lines.markeredgewidth": 0.6,
        # ----- error bars (Nature style: capless, thin) -----
        "errorbar.capsize": 0.0,
        # ----- grid (off by default) -----
        "axes.grid": False,
        "grid.linewidth": 0.4,
        "grid.color": "#E5E5E5",
        # ----- legend -----
        "legend.frameon": False,
        "legend.handlelength": 1.5,
        "legend.handletextpad": 0.5,
        "legend.borderaxespad": 0.3,
        "legend.columnspacing": 1.0,
        # ----- figure / saving -----
        "figure.dpi": 150,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
        "savefig.transparent": False,
        # ----- Illustrator-friendly PDF output -----
        # See docs/figure_style_guide.md §4. The defaults below give a PDF
        # that opens in Illustrator with editable text and a manageable
        # layer count (vs. the matplotlib default which produces hundreds
        # of nested clip groups for dense plots). Per-artist rasterization
        # of dense data layers (heatmaps, dense scatter) is opt-in via
        # rasterized=True at the call site, NOT global — see _panels.py.
        "pdf.fonttype": 42,         # TrueType — text stays text in PDF
        "ps.fonttype": 42,
        "svg.fonttype": "none",     # text stays text in SVG too
        "pdf.compression": 9,       # max zlib compression on streams
        "pdf.use14corefonts": False,  # keep our chosen sans-serif chain
        "path.simplify": True,
        "path.simplify_threshold": 1.0,  # max simplification (default 0.111)
                                         # — collapses sub-pixel polyline
                                         # vertices in dense line plots
        # ----- math text: let mathtext use the same sans-serif family -----
        "mathtext.fontset": "dejavusans",
        "mathtext.default": "regular",
    }

    if extra_rc:
        rc.update(extra_rc)

    mpl.rcParams.update(rc)
    logger.info("Applied stoika publication figure style (font chain=%s).", font_chain)


# ============================================================================
# Per-axis helpers
# ============================================================================


def setup_axes(
    ax,
    *,
    hide_top: bool = True,
    hide_right: bool = True,
    hide_left: bool = False,
    hide_bottom: bool = False,
) -> None:
    """Apply per-axis publication styling.

    Usually redundant after :func:`apply_publication_style`, but needed when:
    - an axis was created before the style was applied,
    - a ``twinx`` axis needs the right spine re-shown,
    - you want a more minimal axis (e.g. hide both left and bottom for inset).
    """
    ax.spines["top"].set_visible(not hide_top)
    ax.spines["right"].set_visible(not hide_right)
    ax.spines["left"].set_visible(not hide_left)
    ax.spines["bottom"].set_visible(not hide_bottom)
    for spine in ax.spines.values():
        spine.set_linewidth(SPINE_WIDTH)
        spine.set_color("#1F1F1F")
    ax.tick_params(
        axis="both",
        direction="out",
        width=TICK_WIDTH,
        length=TICK_LENGTH,
        color="#1F1F1F",
    )


def add_panel_letter(
    ax,
    letter: str,
    *,
    x_offset: float = -0.15,
    y_offset: float = 1.02,
    fontsize: int = FONT_SIZE_PANEL_LETTER,
    fontweight: str = "bold",
) -> Any:
    """Add a bold panel letter (a, b, c, ...) in the top-left, Nature-style.

    The default position sits just above the top of the axes and slightly
    to the left of the y-axis label. For multi-row figures you usually want
    to tune ``x_offset`` per panel so letters visually align.

    Set ``SUPPRESS_PANEL_LETTER=1`` to make this do nothing: used by the
    manifest-driven figure build (``build_figures.py``), which renders source
    panels letter-free and stamps the (possibly re-numbered) letter at montage
    time, so the figure NUMBER is decoupled from the source panel's identity.
    """
    if os.environ.get("SUPPRESS_PANEL_LETTER"):
        return None
    return ax.text(
        x_offset,
        y_offset,
        letter,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight=fontweight,
        va="bottom",
        ha="left",
    )


def place_legend_outside(
    ax,
    *,
    loc: str = "right",
    pad: float = 0.02,
    ncol: int = 1,
    **legend_kwargs: Any,
) -> Any:
    """Place the legend outside the plot area.

    Parameters
    ----------
    loc : {'right', 'top', 'bottom', 'top-right'}
        Which side (or corner) of the axes to anchor the legend to.
    pad : float
        Fractional offset from the axes edge (axes coordinates).
    ncol : int
        Number of legend columns (useful for ``loc='top'`` or ``'bottom'``).
    **legend_kwargs
        Forwarded to ``ax.legend``.
    """
    configs = {
        "right": dict(bbox_to_anchor=(1.0 + pad, 1.0), loc="upper left"),
        "top-right": dict(bbox_to_anchor=(1.0 + pad, 1.0), loc="upper left"),
        "top": dict(bbox_to_anchor=(0.0, 1.0 + pad), loc="lower left"),
        "top-center": dict(bbox_to_anchor=(0.5, 1.0 + pad), loc="lower center"),
        "bottom": dict(bbox_to_anchor=(0.0, -0.15 - pad), loc="upper left"),
        "bottom-center": dict(bbox_to_anchor=(0.5, -0.15 - pad), loc="upper center"),
    }
    if loc not in configs:
        raise ValueError(
            f"loc must be one of {list(configs)}, got {loc!r}"
        )
    cfg = configs[loc]
    return ax.legend(
        bbox_to_anchor=cfg["bbox_to_anchor"],
        loc=cfg["loc"],
        frameon=False,
        ncol=ncol,
        **legend_kwargs,
    )


def color_secondary_axis(ax_twin, color: str) -> None:
    """Color a ``twinx`` secondary axis (spine, ticks, label) uniformly.

    Follows a common dual-axis convention
    (vermillion right axis for growth rate on top of the black left axis for yield).
    """
    ax_twin.spines["right"].set_visible(True)
    ax_twin.spines["right"].set_color(color)
    ax_twin.spines["right"].set_linewidth(SPINE_WIDTH)
    ax_twin.tick_params(axis="y", colors=color, width=TICK_WIDTH, length=TICK_LENGTH)
    ax_twin.yaxis.label.set_color(color)


def add_identity_line_with_band(
    ax,
    *,
    band_fraction: float = 0.10,
    line_color: str = PUBLICATION_COLORS["reference_line"],
    band_color: str = PUBLICATION_COLORS["confidence_band"],
    line_kwargs: Mapping[str, Any] | None = None,
    band_kwargs: Mapping[str, Any] | None = None,
    label: str = "y = x",
    band_label: str | None = None,
) -> tuple[Any, Any]:
    """Add a dashed identity line and a ±fraction shaded band (Fig 4d style).

    Operates in axes (display) coordinates by reading the current xlim/ylim,
    so call after plotting the data.

    Parameters
    ----------
    band_fraction : float
        Half-width of the tolerance band as a fraction (``0.10`` → ±10%).
        Set to 0 to disable the band.
    label, band_label : str
        Legend labels; ``band_label`` defaults to ``f"±{band_fraction*100:.0f}%"``.
    """
    import numpy as np

    if band_label is None:
        band_label = f"±{band_fraction * 100:.0f}%" if band_fraction > 0 else None

    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    lo = min(x0, y0)
    hi = max(x1, y1)
    xs = np.geomspace(max(lo, 1e-30), hi, 200) if lo > 0 and ax.get_xscale() == "log" else np.linspace(lo, hi, 200)

    line_defaults = dict(linestyle="--", linewidth=0.75, zorder=1)
    line_defaults.update(line_kwargs or {})
    (line_artist,) = ax.plot(xs, xs, color=line_color, label=label, **line_defaults)

    band_artist = None
    if band_fraction > 0:
        band_defaults = dict(alpha=0.3, linewidth=0, zorder=0)
        band_defaults.update(band_kwargs or {})
        band_artist = ax.fill_between(
            xs,
            xs * (1.0 - band_fraction),
            xs * (1.0 + band_fraction),
            color=band_color,
            label=band_label,
            **band_defaults,
        )

    # Restore the original data limits (plot() above may have stretched them).
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    return line_artist, band_artist


def label_points(
    ax,
    xs: Iterable[float],
    ys: Iterable[float],
    labels: Iterable[str],
    *,
    offset: tuple[float, float] = (4.0, 4.0),
    fontsize: int = FONT_SIZE_ANNOTATION,
    color: str = PUBLICATION_COLORS["neutral"],
    **text_kwargs: Any,
) -> list[Any]:
    """Annotate each point with a small label offset in display points."""
    artists = []
    for x, y, lab in zip(xs, ys, labels):
        art = ax.annotate(
            lab,
            (x, y),
            xytext=offset,
            textcoords="offset points",
            fontsize=fontsize,
            color=color,
            **text_kwargs,
        )
        artists.append(art)
    return artists


# ============================================================================
# Saving
# ============================================================================


def save_publication_figure(
    fig,
    output_stem: Path | str,
    *,
    formats: Sequence[str] = ("pdf", "png"),
    dpi: int = 600,
    overwrite: bool = True,
    transparent: bool = False,
) -> list[Path]:
    """Save a figure in multiple formats with publication-quality settings.

    Parameters
    ----------
    output_stem
        File path WITHOUT extension. Each format in ``formats`` gets appended.
    formats
        File extensions, e.g. ``("pdf", "png")`` or ``("pdf", "svg", "png")``.
    dpi
        Raster DPI (applies to PNG/JPEG/TIFF; PDF/SVG are vector).
    transparent
        True for transparent background (useful for overlay on slides).

    Returns
    -------
    list of paths written.
    """
    stem = Path(output_stem)
    stem.parent.mkdir(parents=True, exist_ok=True)

    written: list[Path] = []
    for fmt in formats:
        path = stem.with_suffix(f".{fmt}")
        if path.exists() and not overwrite:
            warnings.warn(f"Skipping existing figure: {path}", stacklevel=2)
            continue
        fig.savefig(
            path,
            dpi=dpi,
            bbox_inches="tight",
            pad_inches=0.05,
            transparent=transparent,
        )
        written.append(path)
        logger.info("Wrote %s", path)
    return written


# ============================================================================
# Context manager
# ============================================================================


@contextmanager
def publication_style_context(overrides: Mapping[str, Any] | None = None):
    """Temporarily apply the publication style within a ``with`` block.

    Named ``publication_style_context`` (not ``publication_style``) to avoid a
    name collision with the ``publication_style`` submodule attribute on the
    parent ``stoika.visualization`` package — re-exporting a function under
    the same name as its parent module shadows the module on the package and
    breaks ``import stoika.visualization.publication_style as ps``.

    Usage::

        with publication_style_context():
            fig, ax = plt.subplots()
            save_publication_figure(fig, "my_figure")

        # with custom overrides (use rcParam-style dotted keys):
        with publication_style_context({"figure.dpi": 200}):
            ...

    The caller's previous rcParams are restored on exit. ``overrides`` must be
    a dict because rcParam keys (e.g. ``"figure.dpi"``) contain dots and can't
    be expressed as Python keyword arguments.
    """
    original = dict(mpl.rcParams)
    try:
        apply_publication_style(extra_rc=overrides)
        yield
    finally:
        mpl.rcParams.update(original)
