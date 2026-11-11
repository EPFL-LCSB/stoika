"""
Statistical and analytical plots for metabolic model analysis.
"""

import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
from scipy import stats
from typing import Dict, List, Optional, Tuple, Any

from stoika.core.base_metabolic_model import BaseMetabolicModel
from stoika.solvers.solution import Solution
from ..core.flux_mapper import FluxMapper
from ..utils.color_schemes import ColorScheme


class AnalysisPlotter:
    """
    Advanced statistical and analytical plots for metabolic modeling.
    """

    def __init__(self):
        self.flux_mapper = FluxMapper()
        self.color_scheme = ColorScheme()
        plt.style.use("seaborn-v0_8")

    def plot_flux_correlation_matrix(
        self,
        solutions: Dict[str, Solution],
        reactions: Optional[List[str]] = None,
        figsize: Tuple[int, int] = (12, 10),
    ) -> plt.Figure:
        """Create correlation matrix of fluxes across multiple solutions."""

        # Prepare data
        flux_data = {}
        for sol_name, solution in solutions.items():
            flux_data[sol_name] = solution.fluxes

        # Convert to DataFrame
        df = pd.DataFrame(flux_data)

        # Filter reactions if specified
        if reactions:
            df = df.loc[df.index.intersection(reactions)]

        # Remove reactions with zero variance
        df = df.loc[df.var(axis=1) > 1e-10]

        # Calculate correlation matrix
        corr_matrix = df.T.corr()

        # Create plot
        fig, ax = plt.subplots(figsize=figsize)

        # Create heatmap
        mask = np.triu(np.ones_like(corr_matrix, dtype=bool))
        sns.heatmap(
            corr_matrix,
            mask=mask,
            annot=False,
            cmap="RdBu_r",
            center=0,
            ax=ax,
            square=True,
            linewidths=0.5,
        )

        ax.set_title(
            "Flux Correlation Matrix Across Solutions", fontsize=16, fontweight="bold"
        )

        plt.tight_layout()
        return fig

    def plot_principal_component_analysis(
        self, solutions: Dict[str, Solution], figsize: Tuple[int, int] = (12, 8)
    ) -> plt.Figure:
        """Perform PCA on flux distributions."""
        from sklearn.decomposition import PCA
        from sklearn.preprocessing import StandardScaler

        # Prepare data matrix
        flux_data = []
        solution_names = []

        for sol_name, solution in solutions.items():
            flux_values = list(solution.fluxes.values())
            flux_data.append(flux_values)
            solution_names.append(sol_name)

        # Convert to array and standardize
        X = np.array(flux_data)
        scaler = StandardScaler()
        X_scaled = scaler.fit_transform(X)

        # Perform PCA
        pca = PCA()
        X_pca = pca.fit_transform(X_scaled)

        # Create plots
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)

        # Scatter plot of first two components
        ax1.scatter(X_pca[:, 0], X_pca[:, 1], s=100, alpha=0.7)

        for i, name in enumerate(solution_names):
            ax1.annotate(
                name,
                (X_pca[i, 0], X_pca[i, 1]),
                xytext=(5, 5),
                textcoords="offset points",
            )

        ax1.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%} variance)")
        ax1.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%} variance)")
        ax1.set_title("PCA: Solution Space")
        ax1.grid(True, alpha=0.3)

        # Scree plot
        cumvar = np.cumsum(pca.explained_variance_ratio_)
        ax2.plot(range(1, len(cumvar) + 1), cumvar, "bo-")
        ax2.axhline(y=0.9, color="r", linestyle="--", alpha=0.7, label="90% variance")
        ax2.set_xlabel("Principal Component")
        ax2.set_ylabel("Cumulative Explained Variance")
        ax2.set_title("Scree Plot")
        ax2.legend()
        ax2.grid(True, alpha=0.3)

        plt.tight_layout()
        return fig

    def plot_flux_distribution_analysis(
        self,
        model: BaseMetabolicModel,
        solution: Solution,
        figsize: Tuple[int, int] = (15, 10),
    ) -> plt.Figure:
        """Comprehensive flux distribution analysis."""

        flux_map = self.flux_mapper.create_flux_map(model, solution)
        active_fluxes = flux_map["active_fluxes"]

        fig, axes = plt.subplots(2, 3, figsize=figsize)
        fig.suptitle("Flux Distribution Analysis", fontsize=16, fontweight="bold")

        # 1. Histogram of flux magnitudes
        ax1 = axes[0, 0]
        flux_magnitudes = [abs(f) for f in active_fluxes.values()]

        if flux_magnitudes:
            ax1.hist(
                flux_magnitudes, bins=30, alpha=0.7, color="skyblue", edgecolor="black"
            )
            ax1.set_xlabel("Flux Magnitude")
            ax1.set_ylabel("Count")
            ax1.set_title("Distribution of Flux Magnitudes")
            ax1.set_yscale("log")
            ax1.grid(True, alpha=0.3)

        # 2. Log-normal Q-Q plot
        ax2 = axes[0, 1]
        if flux_magnitudes:
            log_fluxes = np.log10([f for f in flux_magnitudes if f > 0])
            if len(log_fluxes) > 1:
                stats.probplot(log_fluxes, dist="norm", plot=ax2)
                ax2.set_title("Q-Q Plot: Log-Normal Test")
                ax2.grid(True, alpha=0.3)

        # 3. Flux vs reaction degree
        ax3 = axes[0, 2]
        from ..core.network_graph import NetworkGraph

        network = NetworkGraph(model)
        degrees = network.get_node_degrees()

        x_degrees = []
        y_fluxes = []
        for rxn_id, flux in active_fluxes.items():
            if rxn_id in degrees:
                x_degrees.append(degrees[rxn_id])
                y_fluxes.append(abs(flux))

        if x_degrees and y_fluxes:
            ax3.scatter(x_degrees, y_fluxes, alpha=0.6)
            ax3.set_xlabel("Reaction Degree")
            ax3.set_ylabel("Flux Magnitude")
            ax3.set_title("Flux vs Network Degree")
            ax3.set_yscale("log")
            ax3.grid(True, alpha=0.3)

        # 4. Subsystem flux distribution
        ax4 = axes[1, 0]
        subsystem_fluxes = {}
        for rxn in model.reactions:
            if rxn.id in active_fluxes:
                subsys = rxn.subsystem or "Unknown"
                if subsys not in subsystem_fluxes:
                    subsystem_fluxes[subsys] = []
                subsystem_fluxes[subsys].append(abs(active_fluxes[rxn.id]))

        if subsystem_fluxes:
            subsys_means = {k: np.mean(v) for k, v in subsystem_fluxes.items()}
            top_subsystems = sorted(
                subsys_means.items(), key=lambda x: x[1], reverse=True
            )[:10]

            subsys_names, subsys_values = zip(*top_subsystems)
            ax4.barh(
                range(len(subsys_names)), subsys_values, color="lightcoral", alpha=0.7
            )
            ax4.set_yticks(range(len(subsys_names)))
            ax4.set_yticklabels([name[:20] for name in subsys_names])
            ax4.set_xlabel("Mean Flux Magnitude")
            ax4.set_title("Top Subsystems by Mean Flux")
            ax4.grid(True, alpha=0.3)

        # 5. Reversibility analysis
        ax5 = axes[1, 1]
        reversible_fluxes = []
        irreversible_fluxes = []

        for rxn in model.reactions:
            if rxn.id in active_fluxes:
                flux_mag = abs(active_fluxes[rxn.id])
                if rxn.lower_bound < 0:
                    reversible_fluxes.append(flux_mag)
                else:
                    irreversible_fluxes.append(flux_mag)

        if reversible_fluxes and irreversible_fluxes:
            ax5.boxplot(
                [reversible_fluxes, irreversible_fluxes],
                labels=["Reversible", "Irreversible"],
            )
            ax5.set_ylabel("Flux Magnitude")
            ax5.set_title("Flux by Reversibility")
            ax5.set_yscale("log")
            ax5.grid(True, alpha=0.3)

        # 6. Exchange vs internal fluxes
        ax6 = axes[1, 2]
        exchange_fluxes = []
        internal_fluxes = []

        for rxn in model.reactions:
            if rxn.id in active_fluxes:
                flux_mag = abs(active_fluxes[rxn.id])
                if rxn.id.startswith("EX_"):
                    exchange_fluxes.append(flux_mag)
                else:
                    internal_fluxes.append(flux_mag)

        if exchange_fluxes and internal_fluxes:
            ax6.boxplot(
                [exchange_fluxes, internal_fluxes], labels=["Exchange", "Internal"]
            )
            ax6.set_ylabel("Flux Magnitude")
            ax6.set_title("Exchange vs Internal Fluxes")
            ax6.set_yscale("log")
            ax6.grid(True, alpha=0.3)

        plt.tight_layout()
        return fig

    def plot_solution_robustness(
        self,
        base_solution: Solution,
        perturbed_solutions: List[Solution],
        perturbation_labels: List[str],
        figsize: Tuple[int, int] = (12, 8),
    ) -> plt.Figure:
        """Analyze solution robustness to perturbations."""

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)

        # 1. Objective value changes
        base_obj = base_solution.objective_value or 0
        obj_changes = []

        for sol in perturbed_solutions:
            obj_val = sol.objective_value or 0
            change = ((obj_val - base_obj) / base_obj * 100) if base_obj != 0 else 0
            obj_changes.append(change)

        ax1.bar(
            range(len(obj_changes)),
            obj_changes,
            color=["red" if c < 0 else "green" for c in obj_changes],
            alpha=0.7,
        )
        ax1.set_xticks(range(len(perturbation_labels)))
        ax1.set_xticklabels(perturbation_labels, rotation=45)
        ax1.set_ylabel("Objective Change (%)")
        ax1.set_title("Objective Value Sensitivity")
        ax1.grid(True, alpha=0.3)
        ax1.axhline(y=0, color="black", linestyle="-", alpha=0.5)

        # 2. Flux correlation with base solution
        correlations = []

        for sol in perturbed_solutions:
            # Get common reactions
            common_rxns = set(base_solution.fluxes.keys()) & set(sol.fluxes.keys())

            if len(common_rxns) > 1:
                base_fluxes = [base_solution.fluxes[rxn] for rxn in common_rxns]
                pert_fluxes = [sol.fluxes[rxn] for rxn in common_rxns]

                corr, _ = stats.pearsonr(base_fluxes, pert_fluxes)
                correlations.append(corr)
            else:
                correlations.append(0)

        ax2.bar(
            range(len(correlations)),
            correlations,
            color="lightblue",
            alpha=0.7,
            edgecolor="black",
        )
        ax2.set_xticks(range(len(perturbation_labels)))
        ax2.set_xticklabels(perturbation_labels, rotation=45)
        ax2.set_ylabel("Flux Correlation with Base")
        ax2.set_title("Flux Pattern Stability")
        ax2.set_ylim(0, 1)
        ax2.grid(True, alpha=0.3)

        plt.tight_layout()
        return fig

    def plot_metabolite_importance_analysis(
        self,
        model: BaseMetabolicModel,
        solution: Solution,
        figsize: Tuple[int, int] = (12, 8),
    ) -> plt.Figure:
        """Analyze metabolite importance based on network properties and flux."""

        from ..core.network_graph import NetworkGraph

        network = NetworkGraph(model)

        # Calculate metabolite importance metrics
        metabolite_data = []

        for met in model.metabolites:
            # Count reactions involving this metabolite
            reaction_count = len(
                [rxn for rxn in model.reactions if met in rxn.metabolites]
            )

            # Sum of absolute fluxes through reactions involving this metabolite
            total_flux = sum(
                abs(solution.fluxes.get(rxn.id, 0))
                for rxn in model.reactions
                if met in rxn.metabolites
            )

            # Average stoichiometry
            stoich_values = [
                abs(rxn.metabolites[met])
                for rxn in model.reactions
                if met in rxn.metabolites
            ]
            avg_stoich = np.mean(stoich_values) if stoich_values else 0

            metabolite_data.append(
                {
                    "metabolite": met.id,
                    "name": met.name or met.id,
                    "compartment": met.compartment,
                    "reaction_count": reaction_count,
                    "total_flux": total_flux,
                    "avg_stoichiometry": avg_stoich,
                    "importance_score": reaction_count * total_flux,
                }
            )

        df = pd.DataFrame(metabolite_data)

        # Create plots
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)

        # 1. Importance score vs reaction count
        ax1.scatter(
            df["reaction_count"],
            df["importance_score"],
            c=df["total_flux"],
            cmap="viridis",
            alpha=0.6,
            s=50,
        )
        ax1.set_xlabel("Number of Reactions")
        ax1.set_ylabel("Importance Score")
        ax1.set_title("Metabolite Importance Analysis")
        ax1.set_yscale("log")
        ax1.grid(True, alpha=0.3)

        # Add colorbar
        cbar = plt.colorbar(ax1.collections[0], ax=ax1)
        cbar.set_label("Total Flux Through Metabolite")

        # 2. Top important metabolites
        top_metabolites = df.nlargest(15, "importance_score")

        ax2.barh(
            range(len(top_metabolites)),
            top_metabolites["importance_score"],
            color="lightgreen",
            alpha=0.7,
        )
        ax2.set_yticks(range(len(top_metabolites)))
        ax2.set_yticklabels([name[:20] for name in top_metabolites["metabolite"]])
        ax2.set_xlabel("Importance Score")
        ax2.set_title("Top 15 Most Important Metabolites")
        ax2.grid(True, alpha=0.3)

        plt.tight_layout()
        return fig
