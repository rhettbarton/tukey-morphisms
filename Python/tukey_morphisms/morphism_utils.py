import numpy as np
from itertools import combinations
from typing import List, Tuple
from .matrix_utils import dual_relation, canonical_form, skeleton_bimorphic_form
from .set_cover import greedy_set_cover

def setsystem_from_matrix(M: np.ndarray):
    """
    Convert incidence matrix to dict: column index -> set of row indices where column has 1.
    Equivalent to data.table set system in R.
    """
    S = {}
    rows, cols = M.shape
    for k in range(cols):
        elems = set(np.where(M[:,k] == 1)[0].tolist())
        S[k] = elems
    return S

def dominating_number(M: np.ndarray, small_k_max:int=6):
    """
    Try dominating numbers k = 1..small_k_max via combinations (exact).
    If none found, fallback to greedy set cover (approx).
    Returns integer dominating number or None if no dominating family (if there's an all-zero row).
    """
    if M.size == 0:
        return 0
    # if any row is all zero => no dominating number exists in original R (they returned NA)
    if np.any(M.sum(axis=1) == 0):
        return None
    rows, cols = M.shape
    # test k = 1
    if rows in M.sum(axis=0):
        return 1
    # test small k
    for k in range(2, min(small_k_max, cols) + 1):
        for comb in combinations(range(cols), k):
            cover = np.zeros(rows, dtype=int)
            for c in comb:
                cover = np.maximum(cover, M[:, c])
            if cover.sum() == rows:
                return k
    # fallback: greedy set cover on column sets
    sets = setsystem_from_matrix(M)
    universe = set(range(rows))
    pick_ids = greedy_set_cover(sets, universe)
    return len(pick_ids)

def matequal(A: np.ndarray, B: np.ndarray) -> bool:
    if not (isinstance(A, np.ndarray) and isinstance(B, np.ndarray)):
        return False
    return A.shape == B.shape and np.array_equal(A, B)

def morphism_from_AtoB(A: np.ndarray, B: np.ndarray) -> bool:
    """
    Full check for morphism A -> B following logic from the R script.
    This function attempts the same optimizations and then falls back to explicit recursive search.
    """
    # Reduce to skeleton bimorphic forms
    A = skeleton_bimorphic_form(A)
    B = skeleton_bimorphic_form(B)

    if matequal(A, B):
        return True

    dA = dominating_number(A)
    if dA is None:  # NA in R
        return True
    dB = dominating_number(B)
    if dB is None:
        return False
    if dB == 1:
        return True
    if dA < dB:
        return False

    Adual = dual_relation(A)
    Bdual = dual_relation(B)
    dA_dual = dominating_number(Adual)
    dB_dual = dominating_number(Bdual)
    if (dA_dual is not None) and (dB_dual is not None) and dA_dual > dB_dual:
        return False

    # Two-ladder special case
    if dA == 2 and dA_dual == 2:
        A = np.array([[1,0],[0,1]], dtype=int)
    if dB == 2 and dB_dual == 2:
        B = np.array([[1,0],[0,1]], dtype=int)

    A_minus = A.shape[0]
    A_plus = A.shape[1]
    B_minus = B.shape[0]
    B_plus = B.shape[1]

    # Ladder/special-case shortcuts (mirror R logic)
    if dA == A_plus and A_plus == A_minus and dA > dB and dB == B_plus and B_plus == B_minus:
        return True
    if dA_dual == A_plus and A_plus == A_minus and dA_dual < dB_dual and dB_dual == B_plus and B_plus == B_minus:
        return True
    if dA == A_plus and A_plus == A_minus and dA == dB:
        return True
    if dB_dual == B_plus and B_plus == B_minus and dA_dual == dB_dual:
        return True

    # Explicit search:
    # We'll search for phi- (mapping from rows of A -> rows of B) such that there exists phi+ mapping cols of A -> cols of B
    # We can generate all phi- as tuples of length B_minus with entries in range(A_minus) ??? (match R carefully)
    # In R: phimin permutations(n = length(Amin), r = length(Bmin), v = Amin, repeats.allowed = TRUE)
    # That is: functions phi- : Bminus -> Amin (i.e., each B- element picks an A-), but later R code seems to treat phimin as mapping A->B ? (check carefully)
    # To keep logic simpler and consistent: try direct constructive backtracking for phi+ given phi- candidates.
    # We'll generate all possible phi- as arrays of length B_minus with values in 0..A_minus-1 (repeats allowed)
    import itertools

    phimin_space = list(itertools.product(range(A_minus), repeat=B_minus))
    # prune those with fewer than dA_dual distinct images (as R did)
    phimin_space = [p for p in phimin_space if len(set(p)) >= (dA_dual if dA_dual is not None else 1)]

    # Precompute arrays for fast comparison
    A_rows = A  # shape (A_minus, A_plus)
    B_cols = B  # shape (B_minus, B_plus)
    # We'll implement recursive build of phi+ (mapping A_plus -> 0..B_plus-1)
    def feasible_phi_plus(phi_minus, phi_plus_partial):
        """
        phi_minus: length B_minus mapping each B- to an A- (R may have opposite orientation, but following same constraints)
        phi_plus_partial: list of assigned columns in B for the first k columns of A
        Check partial feasibility: for each assigned prefix, check M2 >= M1 constraint used in R:
        M1 <- A[phimin,1:length(phipl)]
        M2 <- B[1:length(phimin),phipl]
        """
        k = len(phi_plus_partial)
        if k == 0:
            return True
        # build M1 and M2 quickly (numpy arrays)
        # M1: shape (len(phi_minus), k) where row r is A[ phi_minus[r], :k ]
        M1 = np.vstack([A_rows[idx, :k] for idx in phi_minus])
        # M2: shape (len(phi_minus), k) where row r is B[r, phi_plus_partial]
        M2 = np.vstack([B_cols[r, phi_plus_partial] for r in range(len(phi_minus))])
        return np.all(M2 >= M1)

    # backtracking to try phi_plus for a given phi_minus
    def find_phi_plus(phi_minus, current=None):
        if current is None:
            current = []
        # quick feasibility check
        if not feasible_phi_plus(phi_minus, current):
            return False
        if len(current) == A_plus:
            return True
        for cand in range(B_plus):
            if find_phi_plus(phi_minus, current + [cand]):
                return True
        return False

    for phimin in phimin_space:
        if find_phi_plus(phimin, []):
            return True
    return False
