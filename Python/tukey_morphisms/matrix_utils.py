import numpy as np
from typing import List, Tuple
from collections import defaultdict

def dual_relation(A: np.ndarray) -> np.ndarray:
    """Dual of a relation: transpose of complement."""
    return (1 - A).T

def remove_twins(M: np.ndarray) -> np.ndarray:
    """Remove duplicate rows and duplicate columns (twins)."""
    # For rows
    if M.size == 0:
        return M
    # create tuple keys for rows and cols
    row_tuples = [tuple(r.tolist()) for r in M]
    unique_rows_idx = []
    seen = set()
    for i, t in enumerate(row_tuples):
        if t not in seen:
            seen.add(t)
            unique_rows_idx.append(i)
    M_r = M[unique_rows_idx, :] if len(unique_rows_idx) < M.shape[0] else M
    # columns
    col_tuples = [tuple(c.tolist()) for c in M_r.T]
    unique_cols_idx = []
    seen = set()
    for j, t in enumerate(col_tuples):
        if t not in seen:
            seen.add(t)
            unique_cols_idx.append(j)
    M_rc = M_r[:, unique_cols_idx] if len(unique_cols_idx) < M_r.shape[1] else M_r
    return M_rc

def maximal_points_from_matrix(M: np.ndarray, rows_or_cols: str = "Cols") -> List[bool]:
    """
    Return boolean mask of maximal points among rows or cols.
    A column/row x is maximal if for every other y either x>y (elementwise) or x==y.
    """
    if M.size == 0:
        return []
    if rows_or_cols.lower().startswith("c"):
        # columns
        cols = M.shape[1]
        cols_data = M.T
        mask = []
        for i in range(cols):
            x = cols_data[i]
            ok = True
            for j in range(cols):
                y = cols_data[j]
                if not ( (x > y).any() or np.array_equal(x, y) ):
                    ok = False
                    break
            mask.append(ok)
        return mask
    else:
        # rows
        rows = M.shape[0]
        rows_data = M
        mask = []
        for i in range(rows):
            x = rows_data[i]
            ok = True
            for j in range(rows):
                y = rows_data[j]
                if not ( (x > y).any() or np.array_equal(x, y) ):
                    ok = False
                    break
            mask.append(ok)
        return mask

def minimal_points_from_matrix(M: np.ndarray, rows_or_cols: str = "Rows") -> List[bool]:
    """Analogous to maximal but for minimal."""
    if M.size == 0:
        return []
    if rows_or_cols.lower().startswith("c"):
        cols_data = M.T
        mask = []
        for i in range(cols_data.shape[0]):
            x = cols_data[i]
            ok = True
            for j in range(cols_data.shape[0]):
                y = cols_data[j]
                if not ( (x < y).any() or np.array_equal(x, y) ):
                    ok = False
                    break
            mask.append(ok)
        return mask
    else:
        rows_data = M
        mask = []
        for i in range(rows_data.shape[0]):
            x = rows_data[i]
            ok = True
            for j in range(rows_data.shape[0]):
                y = rows_data[j]
                if not ( (x < y).any() or np.array_equal(x, y) ):
                    ok = False
                    break
            mask.append(ok)
        return mask

def skeleton_bimorphic_form(M: np.ndarray) -> np.ndarray:
    """Reduce M by iteratively removing non-maximal columns and non-minimal rows until stable, then remove twins."""
    A = M.copy()
    if A.size == 0:
        return A
    while True:
        max_cols = maximal_points_from_matrix(A, rows_or_cols="Cols")
        min_rows = minimal_points_from_matrix(A, rows_or_cols="Rows")
        # convert boolean lists to indices
        keep_rows = [i for i, v in enumerate(min_rows) if v] if min_rows else list(range(A.shape[0]))
        keep_cols = [j for j, v in enumerate(max_cols) if v] if max_cols else list(range(A.shape[1]))
        A_new = A[np.ix_(keep_rows, keep_cols)]
        if A_new.shape == A.shape:
            break
        A = A_new
        if A.size == 0:
            break
    A = remove_twins(A)
    return A

def canonical_form(M: np.ndarray) -> np.ndarray:
    """Sort rows and columns by decreasing degree (column/row sums of complement ordering as in R)."""
    if M.size == 0:
        return M
    i, j = M.shape
    I = M.sum(axis=1)
    J = M.sum(axis=0)
    if np.all(I == 1) and np.all(J == 1) and i == j:
        return np.eye(i, dtype=int)
    if np.all(I == (j-1)) and np.all(J == (i-1)) and i == j:
        return (1 - np.eye(i, dtype=int))
    # order rows by row sums descending of -M ~= ascending of M
    row_order = np.argsort(-I, kind="stable")
    col_order = np.argsort(-J, kind="stable")
    return M[row_order][:, col_order]
