import numpy as np
from tukey_morphisms.morphism_utils import dominating_number, morphism_from_AtoB, setsystem_from_matrix

def test_dominating_number_identity_2x2():
    A = np.array([[1,0],[0,1]], dtype=int)
    d = dominating_number(A)
    assert d == 2

def test_sets_from_matrix_and_cover():
    M = np.array([[1,0],[1,1]], dtype=int)
    S = setsystem_from_matrix(M)
    # columns: col0 -> {0,1}, col1 -> {1}
    assert S[0] == {0,1}
    assert S[1] == {1}

def test_morphism_identity_true():
    A = np.array([[1,0],[0,1]], dtype=int)
    assert morphism_from_AtoB(A, A) is True

def test_morphism_na_on_A_returns_true():
    # A has an all-zero row -> dominating_number returns None -> morphism should be True per logic
    A = np.array([[0,0],
                  [1,1]], dtype=int)
    B = np.array([[1,0],[0,1]], dtype=int)
    assert dominating_number(A) is None
    assert morphism_from_AtoB(A, B) is True
