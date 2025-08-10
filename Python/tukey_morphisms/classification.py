import numpy as np
import pandas as pd
from typing import List, Dict, Any
from .graph_utils import graph_from_matrix, graphs_isomorphic
from .morphism_utils import dominating_number, morphism_from_AtoB, dual_relation
from joblib import Parallel, delayed
import itertools

def build_skeleton_characteristics(unique_skeleton_matrices: List[np.ndarray]):
    """Return pandas DataFrame with Aindex, Aminus, Aplus, d(A), d(Adual), dualIndex (index of isomorphic dual)."""
    n = len(unique_skeleton_matrices)
    Aminus = [M.shape[0] for M in unique_skeleton_matrices]
    Aplus = [M.shape[1] for M in unique_skeleton_matrices]
    D = [dominating_number(M) for M in unique_skeleton_matrices]
    Ddual = [dominating_number(dual_relation(M)) for M in unique_skeleton_matrices]
    # compute dual isomorphisms: for each dual, find index of isomorphic matrix in list (if any)
    # We'll convert each matrix to a graph and use isomorphism test
    graphs = [graph_from_matrix(M, plot_graph=False) for M in unique_skeleton_matrices]
    dual_graphs = [graph_from_matrix(dual_relation(M), plot_graph=False) for M in unique_skeleton_matrices]
    dualIndex = []
    for dg in dual_graphs:
        found = None
        for idx, g in enumerate(graphs):
            if graphs_isomorphic(dg, g):
                found = idx + 1  # to match R 1-based index if desired; but we'll use 0-based below
                break
        dualIndex.append(found)
    df = pd.DataFrame({
        "Aindex": list(range(1, n+1)),
        "Aminus": Aminus,
        "Aplus": Aplus,
        "d(A)": D,
        "d(Adual)": Ddual,
        "dualIndex": dualIndex
    })
    return df
