"""
Color schemes and palettes for metabolic network visualization.
"""

import plotly.colors as pc
from typing import List, Dict, Any


class ColorScheme:
    """
    Predefined color schemes for different visualization types.
    """

    def __init__(self):
        self.flux_colors = {
            "positive": "#1f77b4",  # Blue
            "negative": "#d62728",  # Red
            "zero": "#7f7f7f",  # Gray
            "high": "#2ca02c",  # Green
            "medium": "#ff7f0e",  # Orange
            "low": "#9467bd",  # Purple
        }

        self.reaction_types = {
            "exchange": "#e377c2",  # Pink
            "transport": "#8c564b",  # Brown
            "internal": "#17becf",  # Cyan
            "biomass": "#bcbd22",  # Olive
        }

        self.compartments = {
            "c": "#1f77b4",  # Cytoplasm - Blue
            "e": "#ff7f0e",  # Extracellular - Orange
            "p": "#2ca02c",  # Periplasm - Green
            "m": "#d62728",  # Mitochondria - Red
            "r": "#9467bd",  # ER - Purple
            "n": "#8c564b",  # Nucleus - Brown
            "x": "#e377c2",  # Peroxisome - Pink
            "g": "#7f7f7f",  # Golgi - Gray
            "l": "#bcbd22",  # Lysosome - Olive
            "default": "#17becf",  # Default - Cyan
        }

    def get_flux_colorscale(self, diverging: bool = True) -> List[List]:
        """Get colorscale for flux visualization."""
        if diverging:
            return [
                [0.0, "#d62728"],  # Red (negative)
                [0.5, "#ffffff"],  # White (zero)
                [1.0, "#1f77b4"],  # Blue (positive)
            ]
        else:
            return pc.sequential.Viridis

    def get_reaction_color(self, reaction_id: str, reaction_type: str = None) -> str:
        """Get color for a reaction based on its type."""
        if reaction_type:
            return self.reaction_types.get(reaction_type, "#17becf")

        # Infer type from ID
        if reaction_id.startswith("EX_"):
            return self.reaction_types["exchange"]
        elif "biomass" in reaction_id.lower():
            return self.reaction_types["biomass"]
        else:
            return self.reaction_types["internal"]

    def get_compartment_color(self, compartment_id: str) -> str:
        """Get color for a compartment."""
        return self.compartments.get(compartment_id, self.compartments["default"])

    def get_flux_color(self, flux_value: float, threshold: float = 1e-6) -> str:
        """Get color for a flux value."""
        if abs(flux_value) < threshold:
            return self.flux_colors["zero"]
        elif flux_value > 0:
            return self.flux_colors["positive"]
        else:
            return self.flux_colors["negative"]

    def get_subsystem_colors(self, subsystems: List[str]) -> Dict[str, str]:
        """Generate colors for a list of subsystems."""
        colors = pc.qualitative.Set3
        color_map = {}

        for i, subsystem in enumerate(subsystems):
            color_map[subsystem] = colors[i % len(colors)]

        return color_map
