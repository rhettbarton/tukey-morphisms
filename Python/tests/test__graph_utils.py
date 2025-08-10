import numpy as np
from tukey_morphisms.graph_utils import graph_from_matrix

def test_graph_from_matrix_nodes_and_edges():
    M = np.array([[1,0],
                  [0,1]], dtype=int)
    G = graph_from_matrix(M, plot_graph=False)
    # nodes are tuples ("u", idx) and ("v", idx)
    assert ("u", 0) in G.nodes
    assert ("u", 1) in G.nodes
    assert ("v", 0) in G.nodes
    assert ("v", 1) in G.nodes
    # edges between u0-v0 and u1-v1
    assert (("u",0), ("v",0)) in G.edges or (("v",0), ("u",0)) in G.edges
    assert (("u",1), ("v",1)) in G.edges or (("v",1), ("u",1)) in G.edges
