import numpy as np
import pytest

from algebra_search.core import _cayley_dickson, change_basis, reference
from algebra_search.core import product
from algebra_search.division import division_score, search_division


def two_dim(a, b=0.0):
    """Unital 2D algebra with e^2 = a + b e."""
    C = np.zeros((2, 2, 2))
    C[0, 0, 0] = C[0, 1, 1] = C[1, 0, 1] = 1
    C[1, 1] = [a, b]
    return C


def random_unit_preserving_orthogonal(n, seed=0):
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.normal(size=(n - 1, n - 1)))
    P = np.eye(n)
    P[1:, 1:] = Q
    return P


@pytest.mark.parametrize("name", ["R", "C", "H", "O"])
def test_reference_division_algebras_score_one(name):
    s, _ = division_score(reference(name))
    assert s > 0.999


@pytest.mark.parametrize("a", [1.0, 0.0])
def test_split_complex_and_dual_score_zero(a):
    C = two_dim(a)
    s, (x, y) = division_score(C)
    assert s < 1e-6
    assert np.linalg.norm(product(C, x, y)) < 1e-6  # explicit witness pair


def test_sedenions_have_zero_divisors():
    s, _ = division_score(_cayley_dickson(16))
    assert s < 1e-6


def test_thin_zero_divisor_set_detected():
    s, _ = division_score(two_dim(1e-4))
    assert s < 1e-6


def test_random_odd_dim_algebra_not_division():
    rng = np.random.default_rng(3)
    C = np.zeros((3, 3, 3))
    C[0] = np.eye(3)
    C[:, 0, :] = np.eye(3)
    C[1:, 1:, :] = rng.normal(size=(2, 2, 3))
    s, _ = division_score(C)
    assert s < 1e-6


def test_score_invariant_under_orthogonal_basis_change():
    O = reference("O")
    P = random_unit_preserving_orthogonal(8, seed=1)
    O2 = change_basis(O, P)
    assert not np.allclose(O, O2)
    assert abs(division_score(O2)[0] - division_score(O)[0]) < 1e-6


# ------------------------------------------------------------ Task 2: search

def test_division_search_dim2_found():
    assert search_division(2, restarts=4).solved


def test_division_search_dim3_not_found():
    r = search_division(3, restarts=4)
    assert not r.solved and (1 - r.best_loss) < 1e-6  # odd dim: exact zero divisors always exist


def test_division_search_dim4_found():
    assert search_division(4, restarts=4).solved


def test_division_search_coefficients_bounded():
    r = search_division(4, restarts=4)
    assert all(np.abs(C).max() <= 1e3 for C in r.solutions)
