"""
MONGOOSE Visualization Module

Modern, interactive visualization tools for metabolic networks,
flux distributions, and thermodynamic analysis.
"""

"""
MONGOOSE Visualization Module

Modern, interactive visualization tools for metabolic networks,
flux distributions, and thermodynamic analysis.
"""

from .core.network_graph import NetworkGraph
from .core.flux_mapper import FluxMapper
from .core.layout_engines import LayoutEngine
from .interactive.plotly_network import PlotlyNetworkViewer
from .static.pathway_plots import PathwayPlotter
from .static.analysis_plots import AnalysisPlotter
from .utils.color_schemes import ColorScheme

# Publication-quality styling (generic, journal-agnostic). See
# docs/figure_style_guide.md for the full specification.
from .publication_style import (
    PUBLICATION_COLORS,
    FIGURE_SIZE_SINGLE,
    FIGURE_SIZE_DOUBLE,
    FIGURE_SIZE_PANEL,
    FIGURE_SIZE_SQUARE_LARGE,
    add_identity_line_with_band,
    add_panel_letter,
    apply_publication_style,
    color_secondary_axis,
    label_points,
    place_legend_outside,
    publication_style_context,
    save_publication_figure,
    setup_axes,
)


# Quick access functions
def quick_network_view(model, fluxes=None, **kwargs):
    """Create a quick interactive network visualization."""
    viewer = PlotlyNetworkViewer()
    return viewer.plot_network(model, fluxes=fluxes, **kwargs)


def quick_flux_map(model, solution, **kwargs):
    """Create a quick flux distribution map."""
    mapper = FluxMapper()
    return mapper.create_flux_map(model, solution, **kwargs)


__all__ = [
    "NetworkGraph",
    "FluxMapper",
    "PlotlyNetworkViewer",
    "PathwayPlotter",
    "ColorScheme",
    "quick_network_view",
    "quick_flux_map",
    # publication-style helpers
    "PUBLICATION_COLORS",
    "FIGURE_SIZE_SINGLE",
    "FIGURE_SIZE_DOUBLE",
    "FIGURE_SIZE_PANEL",
    "FIGURE_SIZE_SQUARE_LARGE",
    "add_identity_line_with_band",
    "add_panel_letter",
    "apply_publication_style",
    "color_secondary_axis",
    "label_points",
    "place_legend_outside",
    "publication_style_context",
    "save_publication_figure",
    "setup_axes",
]
