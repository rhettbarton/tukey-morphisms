import numpy as np
from itertools import product, combinations_with_replacement
from typing import List, Tuple, Dict
from .matrix_utils import canonical_form, skeleton_bimorphic_form
from .graph_utils import graph_from_matrix
from tqdm import tqdm

def permutations_binary(vsize: int):
    """All binary vectors of length vsize (list of tuples)."""
    return list(product([0,1], repeat=vsize))

def generate_combinations_for_size(usize: int, vsize: int):
    """
    Return generator of all usize x vsize binary matrices excluding the all-zero column vector
    as described in the R script. We use combinations_with_replacement of column indices
    (excluding the all-zero vector).
    """
    perms = permutations_binary(vsize)
    perms_no_zero = perms[1:]  # drop the 0-vector (first element)
    n = len(perms_no_zero)
    # generate combinations with replacement of indices 0..n-1 taken usize at a time
    for comb in combinations_with_replacement(range(n), r=usize):
        mat = np.vstack([np.array(perms_no_zero[idx], dtype=int) for idx in comb])
        yield mat

def generate_unique_skeletons(usize:int, vsize:int, batch: int = 100000):
    """
    Iterate through all combinations in batches, compute skeleton forms, canonicalize,
    and maintain a unique set (up to isomorphism will be handled later).
    Returns list of unique skeleton matrices (not deduped by isomorphism).
    """
    unique_dict = {}  # key: matrix-tuple -> numpy array
    gen = generate_combinations_for_size(usize,vsize)
    # batching: iterate and process
    counter = 0
    for mat in gen:
        counter += 1
        # compute minimal skeleton and canonicalize
        sk = skeleton_bimorphic_form(mat)
        can = canonical_form(sk)
        key = tuple(map(tuple, can.tolist()))
        if key not in unique_dict:
            unique_dict[key] = can
        if counter % batch == 0:
            # yield a checkpoint if desired
            pass
    return list(unique_dict.values())
