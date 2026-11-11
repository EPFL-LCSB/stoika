"""
Interactive network visualization using Plotly.
"""

import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots
import pandas as pd
import numpy as np
from typing import Dict, List, Optional, Any, Tuple

from stoika.core.base_metabolic_model import BaseMetabolicModel
from stoika.solvers.solution import Solution
from ..core.network_graph import NetworkGraph
from ..core.flux_mapper import FluxMapper
from ..utils.color_schemes import ColorScheme


class PlotlyNetworkViewer:
    """
    Interactive network visualization using Plotly.
    """

    def __init__(self):
        self.color_scheme = ColorScheme()
        self.flux_mapper = FluxMapper()

    def plot_network(
        self,
        model: BaseMetabolicModel,
        fluxes: Optional[Dict[str, float]] = None,
        layout: str = "spring",
        title: str = "Metabolic Network",
        width: int = 1000,
        height: int = 700,
        show_labels: bool = True,
        filter_subsystems: Optional[List[str]] = None,
    ) -> go.Figure:
        """
        Create an interactive network plot.
        """
        # Create network graph
        network = NetworkGraph(model)

        # Filter by subsystems if specified
        if filter_subsystems:
            network = network.filter_by_subsystem(filter_subsystems)

        # Get layout positions
        pos = network.get_layout(layout_type=layout)

        # Prepare node data
        node_data = self._prepare_node_data(network, fluxes, pos)

        # Prepare edge data
        edge_data = self._prepare_edge_data(network, pos)

        # Create figure
        fig = go.Figure()

        # Add edges
        if edge_data["x"] and edge_data["y"]:
            fig.add_trace(
                go.Scatter(
                    x=edge_data["x"],
                    y=edge_data["y"],
                    mode="lines",
                    line=dict(width=0.5, color="lightgray"),
                    hoverinfo="none",
                    showlegend=False,
                    name="Connections",
                )
            )

        # Add nodes
        fig.add_trace(
            go.Scatter(
                x=node_data["x"],
                y=node_data["y"],
                mode="markers+text" if show_labels else "markers",
                marker=dict(
                    size=node_data["sizes"],
                    color=node_data["colors"],
                    colorscale=self.color_scheme.get_flux_colorscale(),
                    colorbar=dict(title="Flux Magnitude") if fluxes else None,
                    line=dict(width=1, color="black"),
                    opacity=0.8,
                ),
                text=node_data["labels"] if show_labels else None,
                textposition="middle center",
                hovertemplate=node_data["hover_text"],
                name="Reactions",
                showlegend=False,
            )
        )

        # Update layout
        fig.update_layout(
            title=title,
            width=width,
            height=height,
            showlegend=False,
            hovermode="closest",
            margin=dict(b=20, l=5, r=5, t=40),
            annotations=[
                dict(
                    text=f"Network: {len(network.graph.nodes())} reactions, {len(network.graph.edges())} connections",
                    showarrow=False,
                    xref="paper",
                    yref="paper",
                    x=0.005,
                    y=-0.002,
                    xanchor="left",
                    yanchor="bottom",
                    font=dict(size=12),
                )
            ],
            xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
            yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        )

        return fig

    def _prepare_node_data(
        self,
        network: NetworkGraph,
        fluxes: Optional[Dict[str, float]],
        pos: Dict[str, Tuple[float, float]],
    ) -> Dict[str, List]:
        """Prepare node data for plotting."""
        node_data = {
            "x": [],
            "y": [],
            "colors": [],
            "sizes": [],
            "labels": [],
            "hover_text": [],
        }

        for node_id in network.graph.nodes():
            node_attrs = network.graph.nodes[node_id]
            x, y = pos[node_id]

            node_data["x"].append(x)
            node_data["y"].append(y)

            # Determine color and size based on flux
            if fluxes and node_id in fluxes:
                flux = fluxes[node_id]
                color = abs(flux)
                size = max(10, min(30, 10 + abs(flux) * 20))
            else:
                color = 0
                size = 10

            node_data["colors"].append(color)
            node_data["sizes"].append(size)

            # Label
            label = node_id[:8] + "..." if len(node_id) > 10 else node_id
            node_data["labels"].append(label)

            # Hover text
            hover_parts = [
                f"<b>{node_id}</b>",
                f"Name: {node_attrs.get('name', 'N/A')}",
                f"Subsystem: {node_attrs.get('subsystem', 'N/A')}",
            ]

            if fluxes and node_id in fluxes:
                hover_parts.append(f"Flux: {fluxes[node_id]:.3f}")

            if node_attrs.get("is_exchange", False):
                hover_parts.append("Type: Exchange")

            node_data["hover_text"].append("<br>".join(hover_parts) + "<extra></extra>")

        return node_data

    def _prepare_edge_data(
        self, network: NetworkGraph, pos: Dict[str, Tuple[float, float]]
    ) -> Dict[str, List]:
        """Prepare edge data for plotting."""
        edge_x = []
        edge_y = []

        for edge in network.graph.edges():
            x0, y0 = pos[edge[0]]
            x1, y1 = pos[edge[1]]
            edge_x.extend([x0, x1, None])
            edge_y.extend([y0, y1, None])

        return {"x": edge_x, "y": edge_y}

    def plot_flux_distribution(
        self, model: BaseMetabolicModel, solution: Solution, top_n: int = 20
    ) -> go.Figure:
        """Create a bar plot of flux distribution."""
        flux_map = self.flux_mapper.create_flux_map(model, solution)
        active_fluxes = flux_map["active_fluxes"]

        # Get top fluxes by magnitude
        sorted_fluxes = sorted(
            active_fluxes.items(), key=lambda x: abs(x[1]), reverse=True
        )[:top_n]

        rxn_ids, flux_values = zip(*sorted_fluxes) if sorted_fluxes else ([], [])

        # Create colors based on direction
        colors = ["red" if f < 0 else "blue" for f in flux_values]

        fig = go.Figure(
            data=[
                go.Bar(
                    x=list(rxn_ids),
                    y=list(flux_values),
                    marker_color=colors,
                    hovertemplate="<b>%{x}</b><br>Flux: %{y:.3f}<extra></extra>",
                )
            ]
        )

        fig.update_layout(
            title=f"Top {top_n} Flux Magnitudes",
            xaxis_title="Reactions",
            yaxis_title="Flux",
            xaxis={"tickangle": 45},
            height=500,
        )

        return fig

    def plot_subsystem_analysis(
        self, model: BaseMetabolicModel, solution: Solution
    ) -> go.Figure:
        """Create subsystem-level flux analysis."""
        flux_map = self.flux_mapper.create_flux_map(model, solution)
        active_fluxes = flux_map["active_fluxes"]

        # Group by subsystem
        subsystem_fluxes = {}
        for rxn in model.reactions:
            if rxn.id in active_fluxes:
                subsystem = rxn.subsystem or "Unknown"
                if subsystem not in subsystem_fluxes:
                    subsystem_fluxes[subsystem] = []
                subsystem_fluxes[subsystem].append(abs(active_fluxes[rxn.id]))

        # Calculate statistics per subsystem
        subsystem_stats = {}
        for subsystem, fluxes in subsystem_fluxes.items():
            subsystem_stats[subsystem] = {
                "count": len(fluxes),
                "total_flux": sum(fluxes),
                "mean_flux": np.mean(fluxes),
                "max_flux": max(fluxes),
            }

        # Create subplots
        fig = make_subplots(
            rows=2,
            cols=2,
            subplot_titles=("Reaction Count", "Total Flux", "Mean Flux", "Max Flux"),
            specs=[
                [{"type": "bar"}, {"type": "bar"}],
                [{"type": "bar"}, {"type": "bar"}],
            ],
        )

        subsystems = list(subsystem_stats.keys())

        # Add traces
        fig.add_trace(
            go.Bar(
                x=subsystems,
                y=[subsystem_stats[s]["count"] for s in subsystems],
                name="Count",
            ),
            row=1,
            col=1,
        )
        fig.add_trace(
            go.Bar(
                x=subsystems,
                y=[subsystem_stats[s]["total_flux"] for s in subsystems],
                name="Total",
            ),
            row=1,
            col=2,
        )
        fig.add_trace(
            go.Bar(
                x=subsystems,
                y=[subsystem_stats[s]["mean_flux"] for s in subsystems],
                name="Mean",
            ),
            row=2,
            col=1,
        )
        fig.add_trace(
            go.Bar(
                x=subsystems,
                y=[subsystem_stats[s]["max_flux"] for s in subsystems],
                name="Max",
            ),
            row=2,
            col=2,
        )

        fig.update_layout(title="Subsystem Flux Analysis", height=600, showlegend=False)

        # Rotate x-axis labels
        fig.update_xaxes(tickangle=45)

        return fig
