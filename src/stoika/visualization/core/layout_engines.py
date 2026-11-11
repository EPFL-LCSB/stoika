"""
Advanced layout algorithms for metabolic network visualization.
"""

import numpy as np
import networkx as nx
from typing import Dict, Tuple, List, Optional, Any
from collections import defaultdict

from stoika.core.base_metabolic_model import BaseMetabolicModel


class LayoutEngine:
    """
    Advanced layout algorithms specifically designed for metabolic networks.
    """

    def __init__(self):
        self.compartment_positions = {
            "c": (0.5, 0.5),  # Cytoplasm - center
            "e": (0.9, 0.5),  # Extracellular - right
            "p": (0.7, 0.5),  # Periplasm - right-center
            "m": (0.3, 0.3),  # Mitochondria - bottom-left
            "r": (0.3, 0.7),  # ER - top-left
            "n": (0.1, 0.5),  # Nucleus - left
            "x": (0.1, 0.1),  # Peroxisome - bottom-left corner
            "g": (0.1, 0.9),  # Golgi - top-left corner
            "l": (0.9, 0.1),  # Lysosome - bottom-right corner
        }

    def compartmentalized_layout(
        self, model: BaseMetabolicModel, graph: nx.Graph, spacing: float = 0.1
    ) -> Dict[str, Tuple[float, float]]:
        """
        Create layout that respects compartment organization.
        """
        pos = {}

        # Group reactions by compartment
        compartment_reactions = defaultdict(list)
        for rxn in model.reactions:
            # Determine primary compartment
            compartments = set()
            for met in rxn.metabolites:
                if met.compartment:
                    compartments.add(met.compartment)

            if len(compartments) == 1:
                primary_comp = list(compartments)[0]
            elif len(compartments) > 1:
                primary_comp = "transport"
            else:
                primary_comp = "unknown"

            compartment_reactions[primary_comp].append(rxn.id)

        # Position reactions within compartments
        for comp, rxn_list in compartment_reactions.items():
            if comp in self.compartment_positions:
                center_x, center_y = self.compartment_positions[comp]
            else:
                # Default position for unknown compartments
                center_x, center_y = 0.5, 0.5

            # Create sub-layout for compartment
            if len(rxn_list) == 1:
                pos[rxn_list[0]] = (center_x, center_y)
            else:
                # Circular arrangement around compartment center
                angles = np.linspace(0, 2 * np.pi, len(rxn_list), endpoint=False)
                radius = spacing * min(1.0, len(rxn_list) / 10)

                for i, rxn_id in enumerate(rxn_list):
                    x = center_x + radius * np.cos(angles[i])
                    y = center_y + radius * np.sin(angles[i])
                    pos[rxn_id] = (x, y)

        return pos

    def pathway_hierarchical_layout(
        self,
        model: BaseMetabolicModel,
        graph: nx.Graph,
        pathway_hierarchy: Optional[Dict[str, int]] = None,
    ) -> Dict[str, Tuple[float, float]]:
        """
        Hierarchical layout based on pathway/subsystem importance.
        """
        if pathway_hierarchy is None:
            # Default hierarchy based on centrality
            centrality = nx.betweenness_centrality(graph)
            # Group by subsystem and calculate average centrality
            subsystem_centrality = defaultdict(list)
            for rxn in model.reactions:
                if rxn.id in centrality:
                    subsys = rxn.subsystem or "Unknown"
                    subsystem_centrality[subsys].append(centrality[rxn.id])

            # Create hierarchy
            pathway_hierarchy = {}
            for subsys, cent_values in subsystem_centrality.items():
                avg_centrality = np.mean(cent_values) if cent_values else 0
                pathway_hierarchy[subsys] = avg_centrality

        # Sort subsystems by importance
        sorted_subsystems = sorted(
            pathway_hierarchy.items(), key=lambda x: x[1], reverse=True
        )

        pos = {}
        y_levels = np.linspace(0.9, 0.1, len(sorted_subsystems))

        for level, (subsystem, _) in enumerate(sorted_subsystems):
            # Get reactions in this subsystem
            subsys_reactions = [
                rxn.id
                for rxn in model.reactions
                if (rxn.subsystem or "Unknown") == subsystem and rxn.id in graph.nodes()
            ]

            if subsys_reactions:
                # Arrange horizontally at this level
                x_positions = np.linspace(0.1, 0.9, len(subsys_reactions))
                for i, rxn_id in enumerate(subsys_reactions):
                    pos[rxn_id] = (x_positions[i], y_levels[level])

        return pos

    def force_directed_with_constraints(
        self,
        model: BaseMetabolicModel,
        graph: nx.Graph,
        fixed_nodes: Optional[Dict[str, Tuple[float, float]]] = None,
        iterations: int = 100,
    ) -> Dict[str, Tuple[float, float]]:
        """
        Force-directed layout with compartment constraints.
        """
        # Start with spring layout
        pos = nx.spring_layout(graph, iterations=iterations // 2)

        if fixed_nodes:
            # Update with fixed positions
            pos.update(fixed_nodes)

        # Apply compartment constraints
        for _ in range(iterations // 2):
            # Calculate forces
            forces = defaultdict(lambda: np.array([0.0, 0.0]))

            # Repulsive forces between all nodes
            nodes = list(graph.nodes())
            for i, node1 in enumerate(nodes):
                for node2 in nodes[i + 1 :]:
                    diff = np.array(pos[node1]) - np.array(pos[node2])
                    dist = np.linalg.norm(diff)
                    if dist > 0:
                        force = diff / (dist**2) * 0.01
                        forces[node1] += force
                        forces[node2] -= force

            # Attractive forces for connected nodes
            for edge in graph.edges():
                node1, node2 = edge
                diff = np.array(pos[node2]) - np.array(pos[node1])
                dist = np.linalg.norm(diff)
                if dist > 0:
                    force = diff * dist * 0.1
                    forces[node1] += force
                    forces[node2] -= force

            # Apply compartment constraints
            for rxn in model.reactions:
                if rxn.id in pos:
                    compartments = set(
                        met.compartment for met in rxn.metabolites if met.compartment
                    )
                    if len(compartments) == 1:
                        comp = list(compartments)[0]
                        if comp in self.compartment_positions:
                            target = np.array(self.compartment_positions[comp])
                            current = np.array(pos[rxn.id])
                            constraint_force = (target - current) * 0.05
                            forces[rxn.id] += constraint_force

            # Update positions
            for node in nodes:
                if fixed_nodes is None or node not in fixed_nodes:
                    pos[node] = tuple(np.array(pos[node]) + forces[node] * 0.1)
                    # Keep within bounds
                    pos[node] = (
                        max(0, min(1, pos[node][0])),
                        max(0, min(1, pos[node][1])),
                    )

        return pos

    def bipartite_metabolic_layout(
        self, model: BaseMetabolicModel, bipartite_graph: nx.Graph
    ) -> Dict[str, Tuple[float, float]]:
        """
        Specialized bipartite layout for metabolite-reaction networks.
        """
        pos = {}

        # Separate metabolites and reactions
        metabolites = [n for n in bipartite_graph.nodes() if n.startswith("met_")]
        reactions = [n for n in bipartite_graph.nodes() if n.startswith("rxn_")]

        # Group metabolites by compartment
        compartment_metabolites = defaultdict(list)
        for met_node in metabolites:
            met_id = met_node[4:]  # Remove 'met_' prefix
            try:
                met = model.metabolites.get_by_id(met_id)
                comp = met.compartment or "unknown"
                compartment_metabolites[comp].append(met_node)
            except KeyError:
                compartment_metabolites["unknown"].append(met_node)

        # Position metabolites by compartment
        compartments = list(compartment_metabolites.keys())
        if len(compartments) > 1:
            y_positions = np.linspace(0.1, 0.9, len(compartments))
        else:
            y_positions = [0.5]

        for i, comp in enumerate(compartments):
            comp_mets = compartment_metabolites[comp]
            y_pos = y_positions[i]

            if len(comp_mets) > 1:
                x_positions = np.linspace(0.05, 0.45, len(comp_mets))
            else:
                x_positions = [0.25]

            for j, met_node in enumerate(comp_mets):
                pos[met_node] = (x_positions[j], y_pos)

        # Position reactions on the right side
        if len(reactions) > 1:
            y_positions = np.linspace(0.1, 0.9, len(reactions))
        else:
            y_positions = [0.5]

        for i, rxn_node in enumerate(reactions):
            pos[rxn_node] = (0.75, y_positions[i])

        return pos
