import networkx as nx
import numpy as np
from typing import List, Tuple
import matplotlib.pyplot as plt

def graph_from_matrix(M: np.ndarray, plot_graph: bool = False, graph_name: str = "", save_graph: bool = False, save_path: str = None) -> nx.Graph:
    """
    Convert an incidence matrix (rows = A-, cols = A+) to a bipartite networkx Graph.
    Edges between u_i (row) and v_j (col) when M[i,j] == 1.
    """
    rows, cols = M.shape
    G = nx.Graph()
    left = [("u", i) for i in range(rows)]
    right = [("v", j) for j in range(cols)]
    # add nodes with bipartite attribute
    G.add_nodes_from(left, bipartite=0)
    G.add_nodes_from(right, bipartite=1)
    # add edges
    it = np.argwhere(M == 1)
    edges = [(( "u", int(i) ), ( "v", int(j) )) for i, j in it]
    G.add_edges_from(edges)
    if plot_graph:
        pos = {}
        for idx, n in enumerate(left):
            pos[n] = (0, idx)
        for idx, n in enumerate(right):
            pos[n] = (1, idx)
        nx.draw(G, pos=pos, with_labels=False, node_size=40)
        plt.title(graph_name or "Graph from matrix")
        plt.show()
    if save_graph and save_path:
        nx.write_gpickle(G, save_path)
    return G

def graphs_isomorphic(g1: nx.Graph, g2: nx.Graph) -> bool:
    """Use VF2 for unlabeled isomorphism of bipartite graphs (ignores node names)."""
    # use a simple graph matcher; node labels aren't relevant since left/right partition sizes known
    gm = nx.algorithms.isomorphism.GraphMatcher(g1, g2)
    return gm.is_isomorphic()
