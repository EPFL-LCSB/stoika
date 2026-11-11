"""
Static pathway visualization and analysis plots.
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import pandas as pd
import numpy as np
from typing import Dict, List, Optional, Tuple, Any

from stoika.core.base_metabolic_model import BaseMetabolicModel
from stoika.solvers.solution import Solution
from ..core.flux_mapper import FluxMapper
from ..utils.color_schemes import ColorScheme


class PathwayPlotter:
    """
    Static plotting utilities for pathway analysis and publication-ready figures.
    """

    def __init__(self):
        self.flux_mapper = FluxMapper()
        self.color_scheme = ColorScheme()
        plt.style.use("seaborn-v0_8")  # Modern clean style

    def plot_flux_comparison(
        self,
        model: BaseMetabolicModel,
        solution1: Solution,
        solution2: Solution,
        labels: Tuple[str, str] = ("Condition 1", "Condition 2"),
        figsize: Tuple[int, int] = (12, 8),
    ) -> plt.Figure:
        """Create a publication-ready flux comparison plot."""

        comparison = self.flux_mapper.compare_flux_maps(
            model, solution1, solution2, labels
        )

        fig, axes = plt.subplots(2, 2, figsize=figsize)
        fig.suptitle(
            f"Flux Analysis: {labels[0]} vs {labels[1]}", fontsize=16, fontweight="bold"
        )

        # 1. Scatter plot of flux values
        ax1 = axes[0, 0]
        common_rxns = comparison["common_reactions"]
        if common_rxns:
            flux1_vals = [
                comparison["map1"]["active_fluxes"][rxn] for rxn in common_rxns
            ]
            flux2_vals = [
                comparison["map2"]["active_fluxes"][rxn] for rxn in common_rxns
            ]

            ax1.scatter(flux1_vals, flux2_vals, alpha=0.6, s=30)

            # Add diagonal line
            min_val = min(min(flux1_vals), min(flux2_vals))
            max_val = max(max(flux1_vals), max(flux2_vals))
            ax1.plot([min_val, max_val], [min_val, max_val], "r--", alpha=0.8)

            ax1.set_xlabel(f"{labels[0]} Flux")
            ax1.set_ylabel(f"{labels[1]} Flux")
            ax1.set_title("Flux Correlation")
            ax1.grid(True, alpha=0.3)

        # 2. Histogram of flux differences
        ax2 = axes[0, 1]
        differences = list(comparison["flux_differences"].values())
        if differences:
            ax2.hist(
                differences, bins=30, alpha=0.7, color="skyblue", edgecolor="black"
            )
            ax2.axvline(0, color="red", linestyle="--", alpha=0.8)
            ax2.set_xlabel("Flux Difference")
            ax2.set_ylabel("Count")
            ax2.set_title("Distribution of Flux Changes")
            ax2.grid(True, alpha=0.3)

        # 3. Top changed reactions
        ax3 = axes[1, 0]
        largest_changes = comparison["largest_changes"][:10]
        if largest_changes:
            rxn_names = [change[0][:15] for change in largest_changes]
            changes = [change[1] for change in largest_changes]
            colors = ["red" if c < 0 else "blue" for c in changes]

            bars = ax3.barh(rxn_names, changes, color=colors, alpha=0.7)
            ax3.set_xlabel("Flux Change")
            ax3.set_title("Top 10 Flux Changes")
            ax3.grid(True, alpha=0.3)

        # 4. Summary statistics
        ax4 = axes[1, 1]
        summary = comparison["summary"]
        categories = ["Total\nReactions", "Common\nReactions", "Unique\nReactions"]
        values = [
            max(summary["total_reactions_1"], summary["total_reactions_2"]),
            summary["common_reactions"],
            summary["unique_reactions"],
        ]

        bars = ax4.bar(
            categories,
            values,
            color=["lightblue", "lightgreen", "lightcoral"],
            alpha=0.7,
            edgecolor="black",
        )
        ax4.set_ylabel("Count")
        ax4.set_title("Reaction Statistics")

        # Add value labels on bars
        for bar, value in zip(bars, values):
            height = bar.get_height()
            ax4.text(
                bar.get_x() + bar.get_width() / 2.0,
                height + 0.5,
                f"{value}",
                ha="center",
                va="bottom",
            )

        plt.tight_layout()
        return fig

    def plot_subsystem_heatmap(
        self,
        model: BaseMetabolicModel,
        solution: Solution,
        figsize: Tuple[int, int] = (12, 8),
    ) -> plt.Figure:
        """Create a heatmap of flux activity by subsystem."""

        flux_map = self.flux_mapper.create_flux_map(model, solution)
        active_fluxes = flux_map["active_fluxes"]

        # Group reactions by subsystem
        subsystem_data = {}
        for rxn in model.reactions:
            subsystem = rxn.subsystem or "Unknown"
            if subsystem not in subsystem_data:
                subsystem_data[subsystem] = []

            flux = active_fluxes.get(rxn.id, 0)
            subsystem_data[subsystem].append(abs(flux))

        # Create matrix for heatmap
        subsystems = list(subsystem_data.keys())
        max_reactions = max(len(fluxes) for fluxes in subsystem_data.values())

        # Pad with zeros and create matrix
        matrix_data = []
        for subsystem in subsystems:
            fluxes = subsystem_data[subsystem]
            # Sort fluxes in descending order
            fluxes_sorted = sorted(fluxes, reverse=True)
            # Pad with zeros
            fluxes_padded = fluxes_sorted + [0] * (max_reactions - len(fluxes_sorted))
            matrix_data.append(fluxes_padded)

        # Create DataFrame
        df = pd.DataFrame(matrix_data, index=subsystems)

        # Plot heatmap
        fig, ax = plt.subplots(figsize=figsize)
        sns.heatmap(df, cmap="viridis", cbar_kws={"label": "Flux Magnitude"}, ax=ax)

        ax.set_title(
            "Flux Activity Heatmap by Subsystem", fontsize=16, fontweight="bold"
        )
        ax.set_xlabel("Reaction Rank (within subsystem)")
        ax.set_ylabel("Subsystem")

        plt.tight_layout()
        return fig

    def plot_network_statistics(
        self, model: BaseMetabolicModel, figsize: Tuple[int, int] = (15, 10)
    ) -> plt.Figure:
        """Create comprehensive network statistics visualization."""

        from ..core.network_graph import NetworkGraph

        network = NetworkGraph(model)

        fig, axes = plt.subplots(2, 3, figsize=figsize)
        fig.suptitle(f"Network Analysis: {model.id}", fontsize=16, fontweight="bold")

        # 1. Degree distribution
        ax1 = axes[0, 0]
        degrees = list(dict(network.graph.degree()).values())
        ax1.hist(degrees, bins=20, alpha=0.7, color="skyblue", edgecolor="black")
        ax1.set_xlabel("Node Degree")
        ax1.set_ylabel("Count")
        ax1.set_title("Degree Distribution")
        ax1.grid(True, alpha=0.3)

        # 2. Compartment distribution
        ax2 = axes[0, 1]
        compartment_counts = {}
        for met in model.metabolites:
            comp = met.compartment or "Unknown"
            compartment_counts[comp] = compartment_counts.get(comp, 0) + 1

        if compartment_counts:
            comps, counts = zip(*compartment_counts.items())
            colors = [self.color_scheme.get_compartment_color(comp) for comp in comps]
            ax2.pie(counts, labels=comps, colors=colors, autopct="%1.1f%%")
            ax2.set_title("Metabolite Distribution\nby Compartment")

        # 3. Reaction type distribution
        ax3 = axes[0, 2]
        reaction_types = {"Exchange": 0, "Transport": 0, "Internal": 0}

        for rxn in model.reactions:
            if rxn.id.startswith("EX_"):
                reaction_types["Exchange"] += 1
            elif len(set(met.compartment for met in rxn.metabolites)) > 1:
                reaction_types["Transport"] += 1
            else:
                reaction_types["Internal"] += 1

        types, counts = zip(*reaction_types.items())
        colors = ["#e377c2", "#8c564b", "#17becf"]
        ax3.pie(counts, labels=types, colors=colors, autopct="%1.1f%%")
        ax3.set_title("Reaction Type Distribution")

        # 4. Subsystem activity
        ax4 = axes[1, 0]
        subsystem_counts = {}
        for rxn in model.reactions:
            subsys = rxn.subsystem or "Unknown"
            subsystem_counts[subsys] = subsystem_counts.get(subsys, 0) + 1

        # Top 10 subsystems
        top_subsystems = sorted(
            subsystem_counts.items(), key=lambda x: x[1], reverse=True
        )[:10]
        if top_subsystems:
            subsys_names, subsys_counts = zip(*top_subsystems)
            ax4.barh(
                range(len(subsys_names)), subsys_counts, color="lightgreen", alpha=0.7
            )
            ax4.set_yticks(range(len(subsys_names)))
            ax4.set_yticklabels([name[:20] for name in subsys_names])
            ax4.set_xlabel("Number of Reactions")
            ax4.set_title("Top 10 Subsystems by Reaction Count")
            ax4.grid(True, alpha=0.3)

        # 5. Reversibility analysis
        ax5 = axes[1, 1]
        reversible = sum(1 for rxn in model.reactions if rxn.lower_bound < 0)
        irreversible = len(model.reactions) - reversible

        ax5.pie(
            [reversible, irreversible],
            labels=["Reversible", "Irreversible"],
            colors=["lightblue", "lightcoral"],
            autopct="%1.1f%%",
        )
        ax5.set_title("Reaction Reversibility")

        # 6. Model summary statistics
        ax6 = axes[1, 2]
        ax6.axis("off")

        stats_text = f"""
        Model Statistics:
        
        Reactions: {len(model.reactions):,}
        Metabolites: {len(model.metabolites):,}
        Genes: {len(model.genes):,}
        Compartments: {len(model.compartments)}
        
        Network Properties:
        Nodes: {network.graph.number_of_nodes():,}
        Edges: {network.graph.number_of_edges():,}
        Density: {network.graph.number_of_edges() / (network.graph.number_of_nodes() * (network.graph.number_of_nodes() - 1) / 2):.4f}
        
        Connected Components: {len(list(network.get_connected_components()))}
        """

        ax6.text(
            0.1,
            0.9,
            stats_text,
            transform=ax6.transAxes,
            fontsize=11,
            verticalalignment="top",
            fontfamily="monospace",
            bbox=dict(boxstyle="round", facecolor="lightgray", alpha=0.5),
        )

        plt.tight_layout()
        return fig
