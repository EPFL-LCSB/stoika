# File: tests/unit/visualization/test_publication_style.py
"""Unit tests for the stoika publication figure style module."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # non-interactive backend for CI

import matplotlib.pyplot as plt
import pytest

# Import the module directly (the symbol `publication_style` in
# `stoika.visualization` is the context-manager function, not the module).
import stoika.visualization.publication_style as ps


def _new_axes():
    fig, ax = plt.subplots()
    return fig, ax


# ============================================================================
# apply_publication_style
# ============================================================================


def test_apply_publication_style_sets_key_rcparams():
    # Reset first so we know we're observing OUR effect
    matplotlib.rcdefaults()
    ps.apply_publication_style()
    rc = plt.rcParams
    # Hidden top/right spines
    assert rc["axes.spines.top"] is False
    assert rc["axes.spines.right"] is False
    # Outward ticks
    assert rc["xtick.direction"] == "out"
    assert rc["ytick.direction"] == "out"
    # Font sizes within Nature's window: floor 5 pt, ceiling 7 pt for
    # standard text. See research-figure-guide.nature.com/figures/preparing-figures-our-specifications/
    assert 5 <= rc["axes.labelsize"] <= 7
    assert 5 <= rc["xtick.labelsize"] <= 7
    assert 5 <= rc["ytick.labelsize"] <= 7
    assert 5 <= rc["legend.fontsize"] <= 7
    # PDF editable
    assert rc["pdf.fonttype"] == 42
    # Legend frame off
    assert rc["legend.frameon"] is False


def test_apply_publication_style_custom_font_chain():
    matplotlib.rcdefaults()
    ps.apply_publication_style(font_family="Arial")
    chain = plt.rcParams["font.sans-serif"]
    assert chain[0] == "Arial"


def test_apply_publication_style_extra_rc_merged():
    matplotlib.rcdefaults()
    ps.apply_publication_style(extra_rc={"figure.dpi": 222})
    assert plt.rcParams["figure.dpi"] == 222


def test_apply_publication_style_is_idempotent():
    ps.apply_publication_style()
    snapshot = dict(plt.rcParams)
    ps.apply_publication_style()
    after = dict(plt.rcParams)
    # Comparing entire rcParams dicts; any drift would signal a bug
    for k in snapshot:
        assert snapshot[k] == after[k], f"rcParam {k!r} drifted on re-apply"


# ============================================================================
# setup_axes
# ============================================================================


def test_setup_axes_hides_top_right_by_default():
    fig, ax = _new_axes()
    ps.setup_axes(ax)
    assert not ax.spines["top"].get_visible()
    assert not ax.spines["right"].get_visible()
    assert ax.spines["left"].get_visible()
    assert ax.spines["bottom"].get_visible()
    plt.close(fig)


def test_setup_axes_toggle_flags():
    fig, ax = _new_axes()
    ps.setup_axes(ax, hide_top=False, hide_right=False, hide_left=True, hide_bottom=True)
    assert ax.spines["top"].get_visible()
    assert ax.spines["right"].get_visible()
    assert not ax.spines["left"].get_visible()
    assert not ax.spines["bottom"].get_visible()
    plt.close(fig)


# ============================================================================
# add_panel_letter
# ============================================================================


def test_add_panel_letter_returns_text_artist_with_bold_weight():
    fig, ax = _new_axes()
    text = ps.add_panel_letter(ax, "a")
    assert text.get_text() == "a"
    assert text.get_fontweight() == "bold"
    plt.close(fig)


# ============================================================================
# place_legend_outside
# ============================================================================


def test_place_legend_outside_accepts_valid_loc():
    fig, ax = _new_axes()
    ax.plot([1, 2], label="x")
    for loc in ("right", "top-right", "top", "top-center", "bottom", "bottom-center"):
        leg = ps.place_legend_outside(ax, loc=loc)
        assert leg is not None
    plt.close(fig)


def test_place_legend_outside_rejects_invalid_loc():
    fig, ax = _new_axes()
    ax.plot([1, 2], label="x")
    with pytest.raises(ValueError):
        ps.place_legend_outside(ax, loc="inside")
    plt.close(fig)


# ============================================================================
# color_secondary_axis
# ============================================================================


def test_color_secondary_axis_applies_color_to_spine_and_ticks():
    fig, ax = _new_axes()
    ax2 = ax.twinx()
    ps.color_secondary_axis(ax2, "#E89B44")
    assert ax2.spines["right"].get_edgecolor()[:3] == matplotlib.colors.to_rgb("#E89B44")
    plt.close(fig)


# ============================================================================
# add_identity_line_with_band
# ============================================================================


def test_add_identity_line_with_band_returns_artists():
    fig, ax = _new_axes()
    ax.scatter([1, 10, 100], [1.1, 9.5, 101])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.1, 1000)
    ax.set_ylim(0.1, 1000)
    line, band = ps.add_identity_line_with_band(ax, band_fraction=0.10)
    assert line is not None
    assert band is not None
    plt.close(fig)


def test_add_identity_line_without_band():
    fig, ax = _new_axes()
    ax.plot([0, 1], [0, 1])
    line, band = ps.add_identity_line_with_band(ax, band_fraction=0.0)
    assert line is not None
    assert band is None
    plt.close(fig)


# ============================================================================
# label_points
# ============================================================================


def test_label_points_creates_one_annotation_per_label():
    fig, ax = _new_axes()
    artists = ps.label_points(
        ax, [1.0, 2.0, 3.0], [1.0, 2.0, 3.0], ["A", "B", "C"]
    )
    assert len(artists) == 3
    assert [a.get_text() for a in artists] == ["A", "B", "C"]
    plt.close(fig)


# ============================================================================
# save_publication_figure
# ============================================================================


def test_save_publication_figure_writes_each_format(tmp_path):
    fig, ax = _new_axes()
    ax.plot([1, 2, 3])
    paths = ps.save_publication_figure(
        fig, tmp_path / "my_figure", formats=("pdf", "png", "svg")
    )
    assert len(paths) == 3
    assert {p.suffix for p in paths} == {".pdf", ".png", ".svg"}
    for p in paths:
        assert p.exists() and p.stat().st_size > 0
    plt.close(fig)


def test_save_publication_figure_creates_parent_directory(tmp_path):
    fig, ax = _new_axes()
    ax.plot([1, 2])
    target = tmp_path / "nested" / "dir" / "fig"
    paths = ps.save_publication_figure(fig, target, formats=("png",))
    assert paths[0].exists()
    plt.close(fig)


# ============================================================================
# publication_style context manager
# ============================================================================


def test_publication_style_context_manager_restores_rcparams():
    matplotlib.rcdefaults()
    before = dict(plt.rcParams)
    with ps.publication_style_context():
        assert plt.rcParams["axes.spines.top"] is False
    # State restored on exit
    for k in ("axes.spines.top", "pdf.fonttype", "xtick.direction"):
        assert plt.rcParams[k] == before[k], f"rcParam {k!r} not restored"


def test_publication_style_context_manager_accepts_overrides():
    with ps.publication_style_context({"figure.dpi": 321}):
        assert plt.rcParams["figure.dpi"] == 321


# ============================================================================
# Palette integrity
# ============================================================================


def test_publication_colors_contains_required_keys():
    required = {"substrate", "product", "biomass", "accent_orange",
                "neutral", "reference_line", "confidence_band"}
    assert required.issubset(ps.PUBLICATION_COLORS.keys())
    # All values are valid hex strings
    for key, val in ps.PUBLICATION_COLORS.items():
        assert val.startswith("#"), f"{key} hex missing: {val}"
        assert len(val) == 7, f"{key} hex wrong length: {val}"
        # Validates as a matplotlib color
        matplotlib.colors.to_rgb(val)


def test_figure_sizes_are_reasonable_for_publication():
    # Single-column ≤ 3.5 in, double-column ≤ 7.5 in (Nature ≈ 7.2)
    assert ps.FIGURE_SIZE_SINGLE[0] <= 3.5
    assert 3.0 <= ps.FIGURE_SIZE_DOUBLE[0] <= 7.5
    assert ps.FIGURE_SIZE_PANEL[0] == ps.FIGURE_SIZE_PANEL[1]  # square


def test_okabe_ito_is_the_canonical_eight():
    """The published Okabe-Ito order. Figure scripts index this list positionally
    (e.g. OKABE_ITO[6] for vermillion), so reordering it silently recolors figures."""
    assert ps.OKABE_ITO == [
        "#000000", "#E69F00", "#56B4E9", "#009E73",
        "#F0E442", "#0072B2", "#D55E00", "#CC79A7",
    ]


def test_publication_colors_are_drawn_from_okabe_ito():
    """PUBLICATION_COLORS is the semantic layer over OKABE_ITO; if the two drift,
    a figure mixing named roles with indexed categories becomes incoherent."""
    for key in ("substrate", "product", "accent_orange",
                "secondary_green", "secondary_purple", "secondary_teal"):
        assert ps.PUBLICATION_COLORS[key] in ps.OKABE_ITO, key


def test_categorical_palette_drops_yellow_and_stays_distinct():
    assert "#F0E442" not in ps.categorical_palette(7)
    assert ps.categorical_palette(7) == [c for c in ps.OKABE_ITO if c != "#F0E442"]
    assert len(set(ps.categorical_palette(4))) == 4          # no repeats under the cap
    assert ps.categorical_palette(3, drop_yellow_on_white=False) == ps.OKABE_ITO[:3]


def test_categorical_palette_warns_and_cycles_past_the_palette():
    with pytest.warns(UserWarning, match="distinguishable"):
        pal = ps.categorical_palette(9)
    assert len(pal) == 9
    assert pal[7] == pal[0]                                   # cycled, not crashed


def test_apply_publication_style_leaves_prop_cycle_alone():
    """Deliberate divergence from the standalone skills copy of this module: every
    figure in this repo was rendered against matplotlib's default color cycle, so
    setting axes.prop_cycle here would silently redraw the committed figures.
    Scripts index OKABE_ITO explicitly instead."""
    before = matplotlib.rcParams["axes.prop_cycle"]
    ps.apply_publication_style()
    assert matplotlib.rcParams["axes.prop_cycle"] == before
