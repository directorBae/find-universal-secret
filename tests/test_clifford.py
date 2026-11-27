import numpy as np
import pytest

from algebra_search.clifford import bivector_square, clifford_tensor, closure_dimension, even_subalgebra
from algebra_search.core import residuals
from algebra_search.reps import min_real_rep_dim
from algebra_search.structure import classify


def textbook(p, q):
    """Standard table (generators: p square to +1, q to -1). Used only to score."""
    n = p + q
    kind = {0: "R", 1: "R+R", 2: "R", 3: "C", 4: "H", 5: "H+H", 6: "H", 7: "C"}[(p - q) % 8]
    split = "+" in kind
    K = kind[0]
    d_summand = 2 ** n // (2 if split else 1)
    m = int(round(np.sqrt(d_summand / {"R": 1, "C": 2, "H": 4}[K])))
    one = f"M{m}({K})"
    return f"{one}+{one}" if split else one


@pytest.mark.parametrize("n", range(0, 7))
def test_closure_dimension_is_two_to_n(n):
    assert closure_dimension([1] * n) == 2 ** n


def test_clifford_tensor_is_associative_unital():
    r = residuals(clifford_tensor(2, 1), ["associative"])
    assert r["associative"] < 1e-12


@pytest.mark.parametrize("p,q", [(p, q) for p in range(0, 6) for q in range(0, 6) if p + q <= 5])
def test_classifier_matches_bott_table(p, q):
    assert classify(clifford_tensor(p, q)) == textbook(p, q)


def test_even_subalgebras():
    assert classify(even_subalgebra(2, 0)) == "M1(C)"
    assert classify(even_subalgebra(3, 0)) == "M1(H)"


def test_bivector_rotation_vs_boost():
    assert bivector_square(2, 0) == -1   # e1 e2 in Euclidean plane: rotation generator
    assert bivector_square(1, 1) == +1   # e0 e1 in 1+1 spacetime: boost generator


@pytest.mark.parametrize("p,q,k", [(1, 0, 1), (0, 1, 2), (2, 0, 2), (0, 2, 4), (3, 0, 4), (0, 3, 4)])
def test_minimal_real_rep_found_by_search(p, q, k):
    assert min_real_rep_dim(p, q, kmax=6) == k
