import numpy as np
from tukey_morphisms.matrix_utils import dual_relation, remove_twins, canonical_form, skeleton_bimorphic_form

def test_dual_relation_identity():
    A = np.array([[1,0],[0,1]], dtype=int)
    dual = dual_relation(A)
    expected = np.array([[0,1],[1,0]], dtype=int)  # (1 - A).T
    assert np.array_equal(dual, expected)

def test_remove_twins_rows_and_cols():
    # two identical rows and two identical columns (col0 and col2)
    M = np.array([[1,0,1],
                  [1,0,1]], dtype=int)
    M_rt = remove_twins(M)
    # after removing twin rows -> 1x3, then removing duplicate columns -> 1x2
    assert M_rt.shape == (1, 2)
    # result should be [[1,0]] (first unique row and first two unique columns)
    assert np.array_equal(M_rt, np.array([[1,0]], dtype=int))

def test_canonical_form_permutation_to_identity():
    M = np.array([[0,1],[1,0]], dtype=int)
    can = canonical_form(M)
    # canonical_form returns identity for permutation matrices
    assert np.array_equal(can, np.eye(2, dtype=int))

def test_skeleton_bimorphic_form_identity_stable():
    M = np.array([[1,0],[0,1]], dtype=int)
    sk = skeleton_bimorphic_form(M)
    assert np.array_equal(sk, M)
