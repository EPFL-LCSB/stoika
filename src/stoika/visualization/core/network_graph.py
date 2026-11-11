"""
Core network graph representation and manipulation.
"""

import networkx as nx
import numpy as np
from typing import Dict, List, Tuple, Optional, Any
from collections import defaultdict

from stoika.core.base_metabolic_model import BaseMetabolicModel
from stoika.solvers.solution import Solution


class NetworkGraph:
    """
    Core class for representing metabolic networks as graphs.
    Handles conversion from MONGOOSE models to NetworkX graphs.
    """

    def __init__(self, model: BaseMetabolicModel):
        self.model = model
        self.graph = nx.Graph()
        self.bipartite_graph = nx.Graph()
        self._build_graphs()

    def _build_graphs(self):
        """Build both reaction-centric and bipartite representations."""
        self._build_reaction_graph()
        self._build_bipartite_graph()

    def _build_reaction_graph(self):
        """Build reaction-centric graph where reactions are connected via shared metabolites."""
        # Add reaction nodes
        for rxn in self.model.reactions:
            self.graph.add_node(
                rxn.id,
                node_type="reaction",
                name=rxn.name,
                subsystem=rxn.subsystem,
                reversible=rxn.lower_bound < 0,
                bounds=(rxn.lower_bound, rxn.upper_bound),
                is_exchange=rxn.id.startswith("EX_"),
            )

        # Connect reactions that share metabolites
        metabolite_reactions = defaultdict(list)
        for rxn in self.model.reactions:
            for met in rxn.metabolites:
                metabolite_reactions[met.id].append(rxn.id)

        # Add edges between reactions sharing metabolites
        for met_id, rxn_list in metabolite_reactions.items():
            for i in range(len(rxn_list)):
                for j in range(i + 1, len(rxn_list)):
                    if not self.graph.has_edge(rxn_list[i], rxn_list[j]):
                        self.graph.add_edge(
                            rxn_list[i],
                            rxn_list[j],
                            shared_metabolites=[met_id],
                            weight=1,
                        )
                    else:
                        # Add to existing edge
                        self.graph[rxn_list[i]][rxn_list[j]][
                            "shared_metabolites"
                        ].append(met_id)
                        self.graph[rxn_list[i]][rxn_list[j]]["weight"] += 1

    def _build_bipartite_graph(self):
        """Build bipartite graph with metabolites and reactions as separate node types."""
        # Add metabolite nodes
        for met in self.model.metabolites:
            self.bipartite_graph.add_node(
                f"met_{met.id}",
                node_type="metabolite",
                name=met.name,
                compartment=met.compartment,
                formula=getattr(met, "formula", ""),
                charge=getattr(met, "charge", 0),
            )

        # Add reaction nodes
        for rxn in self.model.reactions:
            self.bipartite_graph.add_node(
                f"rxn_{rxn.id}",
                node_type="reaction",
                name=rxn.name,
                subsystem=rxn.subsystem,
                reversible=rxn.lower_bound < 0,
                is_exchange=rxn.id.startswith("EX_"),
            )

        # Add edges between metabolites and reactions
        for rxn in self.model.reactions:
            for met, stoich in rxn.metabolites.items():
                self.bipartite_graph.add_edge(
                    f"met_{met.id}",
                    f"rxn_{rxn.id}",
                    stoichiometry=stoich,
                    role="substrate" if stoich < 0 else "product",
                )

    def get_layout(
        self, layout_type: str = "spring", **kwargs
    ) -> Dict[str, Tuple[float, float]]:
        """Generate node positions using various layout algorithms."""
        graph_to_layout = (
            self.bipartite_graph if layout_type in ["bipartite"] else self.graph
        )

        if layout_type == "spring":
            return nx.spring_layout(graph_to_layout, **kwargs)
        elif layout_type == "circular":
            return nx.circular_layout(graph_to_layout, **kwargs)
        elif layout_type == "kamada_kawai":
            return nx.kamada_kawai_layout(graph_to_layout, **kwargs)
        elif layout_type == "bipartite":
            # Custom bipartite layout
            return self._bipartite_layout(**kwargs)
        else:
            return nx.spring_layout(graph_to_layout, **kwargs)

    def _bipartite_layout(self, **kwargs) -> Dict[str, Tuple[float, float]]:
        """Create a bipartite layout with metabolites and reactions separated."""
        pos = {}

        # Get metabolite and reaction nodes
        met_nodes = [n for n in self.bipartite_graph.nodes() if n.startswith("met_")]
        rxn_nodes = [n for n in self.bipartite_graph.nodes() if n.startswith("rxn_")]

        # Position metabolites on the left, reactions on the right
        for i, node in enumerate(met_nodes):
            pos[node] = (0, i / max(1, len(met_nodes) - 1))

        for i, node in enumerate(rxn_nodes):
            pos[node] = (1, i / max(1, len(rxn_nodes) - 1))

        return pos

    def filter_by_subsystem(self, subsystems: List[str]) -> "NetworkGraph":
        """Create a new NetworkGraph filtered by subsystems."""
        filtered_reactions = [
            rxn for rxn in self.model.reactions if rxn.subsystem in subsystems
        ]

        # Create a minimal model with filtered reactions
        # This is a simplified approach - you might need a more sophisticated model filtering
        filtered_model = type(self.model)(id_or_model=f"{self.model.id}_filtered")

        # Add relevant metabolites and reactions
        relevant_metabolites = set()
        for rxn in filtered_reactions:
            relevant_metabolites.update(rxn.metabolites.keys())

        filtered_model.add_metabolites(list(relevant_metabolites))
        filtered_model.add_reactions(filtered_reactions)

        return NetworkGraph(filtered_model)

    def get_node_degrees(self) -> Dict[str, int]:
        """Get degree centrality for all nodes."""
        return dict(self.graph.degree())

    def get_betweenness_centrality(self) -> Dict[str, float]:
        """Calculate betweenness centrality for all nodes."""
        return nx.betweenness_centrality(self.graph)

    def find_shortest_path(self, source: str, target: str) -> List[str]:
        """Find shortest path between two reactions."""
        try:
            return nx.shortest_path(self.graph, source, target)
        except nx.NetworkXNoPath:
            return []

    def get_connected_components(self) -> List[List[str]]:
        """Get connected components of the network."""
        return [list(component) for component in nx.connected_components(self.graph)]
