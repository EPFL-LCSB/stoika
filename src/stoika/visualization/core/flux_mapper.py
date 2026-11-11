"""
Flux mapping and analysis utilities.
"""

import numpy as np
import pandas as pd
from typing import Dict, List, Optional, Tuple, Any

from stoika.core.base_metabolic_model import BaseMetabolicModel
from stoika.solvers.solution import Solution


class FluxMapper:
    """
    Maps flux distributions onto network structures for visualization.
    """

    def __init__(self):
        self.flux_threshold = 1e-6

    def create_flux_map(
        self,
        model: BaseMetabolicModel,
        solution: Solution,
        normalize: bool = True,
        threshold: Optional[float] = None,
    ) -> Dict[str, Any]:
        """
        Create a comprehensive flux map from a solution.

        Returns:
            Dictionary containing flux data, statistics, and metadata
        """
        threshold = threshold or self.flux_threshold
        fluxes = solution.fluxes

        # Filter active fluxes
        active_fluxes = {
            rxn_id: flux for rxn_id, flux in fluxes.items() if abs(flux) > threshold
        }

        # Normalize fluxes if requested
        if normalize and active_fluxes:
            max_flux = max(abs(flux) for flux in active_fluxes.values())
            normalized_fluxes = {
                rxn_id: flux / max_flux for rxn_id, flux in active_fluxes.items()
            }
        else:
            normalized_fluxes = active_fluxes

        # Categorize reactions
        categorized_fluxes = self._categorize_fluxes(model, active_fluxes)

        # Calculate statistics
        flux_stats = self._calculate_flux_statistics(active_fluxes)

        return {
            "raw_fluxes": fluxes,
            "active_fluxes": active_fluxes,
            "normalized_fluxes": normalized_fluxes,
            "categorized_fluxes": categorized_fluxes,
            "statistics": flux_stats,
            "threshold": threshold,
            "objective_value": solution.objective_value,
            "status": solution.status,
        }

    def _categorize_fluxes(
        self, model: BaseMetabolicModel, fluxes: Dict[str, float]
    ) -> Dict[str, Dict[str, float]]:
        """Categorize fluxes by reaction type and direction."""
        categories = {
            "exchange": {},
            "transport": {},
            "internal": {},
            "forward": {},
            "reverse": {},
        }

        for rxn_id, flux in fluxes.items():
            if rxn_id in [rxn.id for rxn in model.reactions]:
                rxn = model.reactions.get_by_id(rxn_id)

                # By type
                if rxn.id.startswith("EX_"):
                    categories["exchange"][rxn_id] = flux
                elif len(set(met.compartment for met in rxn.metabolites)) > 1:
                    categories["transport"][rxn_id] = flux
                else:
                    categories["internal"][rxn_id] = flux

                # By direction
                if flux > 0:
                    categories["forward"][rxn_id] = flux
                else:
                    categories["reverse"][rxn_id] = flux

        return categories

    def _calculate_flux_statistics(self, fluxes: Dict[str, float]) -> Dict[str, Any]:
        """Calculate comprehensive flux statistics."""
        if not fluxes:
            return {}

        flux_values = list(fluxes.values())
        abs_flux_values = [abs(f) for f in flux_values]

        return {
            "total_reactions": len(fluxes),
            "max_flux": max(abs_flux_values),
            "min_flux": min(abs_flux_values),
            "mean_flux": np.mean(abs_flux_values),
            "median_flux": np.median(abs_flux_values),
            "std_flux": np.std(abs_flux_values),
            "forward_reactions": sum(1 for f in flux_values if f > 0),
            "reverse_reactions": sum(1 for f in flux_values if f < 0),
            "flux_sum_forward": sum(f for f in flux_values if f > 0),
            "flux_sum_reverse": sum(f for f in flux_values if f < 0),
            "flux_range": (
                max(abs_flux_values) - min(abs_flux_values) if abs_flux_values else 0
            ),
        }

    def compare_flux_maps(
        self,
        model: BaseMetabolicModel,
        solution1: Solution,
        solution2: Solution,
        labels: Tuple[str, str] = ("Solution 1", "Solution 2"),
    ) -> Dict[str, Any]:
        """Compare two flux distributions."""
        map1 = self.create_flux_map(model, solution1)
        map2 = self.create_flux_map(model, solution2)

        # Find common and unique reactions
        active1 = set(map1["active_fluxes"].keys())
        active2 = set(map2["active_fluxes"].keys())

        common_reactions = active1.intersection(active2)
        unique_to_1 = active1 - active2
        unique_to_2 = active2 - active1

        # Calculate flux differences for common reactions
        flux_differences = {}
        for rxn_id in common_reactions:
            diff = map2["active_fluxes"][rxn_id] - map1["active_fluxes"][rxn_id]
            flux_differences[rxn_id] = diff

        # Find reactions with largest changes
        if flux_differences:
            largest_changes = sorted(
                flux_differences.items(), key=lambda x: abs(x[1]), reverse=True
            )[:10]
        else:
            largest_changes = []

        return {
            "map1": map1,
            "map2": map2,
            "labels": labels,
            "common_reactions": list(common_reactions),
            "unique_to_1": list(unique_to_1),
            "unique_to_2": list(unique_to_2),
            "flux_differences": flux_differences,
            "largest_changes": largest_changes,
            "summary": {
                "total_reactions_1": len(active1),
                "total_reactions_2": len(active2),
                "common_reactions": len(common_reactions),
                "unique_reactions": len(unique_to_1) + len(unique_to_2),
            },
        }
