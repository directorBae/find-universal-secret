import numpy as np
import pytest

from algebra_search.core import change_basis, product, reference
from algebra_search.symmetry import conjugation_matrix, derivations, killing_form, lie_rank

from test_division import random_unit_preserving_orthogonal, two_dim


@pytest.mark.parametrize("name,dim", [("R", 0), ("C", 0), ("H", 3), ("O", 14)])
def test_derivation_dims(name, dim):
    basis, ambiguous = derivations(reference(name))
    assert len(basis) == dim and not ambiguous


@pytest.mark.parametrize("name", ["H", "O"])
def test_killing_negative_definite_H_O(name):
    K = killing_form(derivations(reference(name))[0])
    assert np.all(np.linalg.eigvalsh(K) < -1e-9)


def test_rank_G2_is_2():
    assert lie_rank(derivations(reference("O"))[0]) == 2


def test_rank_so3_is_1():
    assert lie_rank(derivations(reference("H"))[0]) == 1


def test_der_dim_invariant_under_basis_change():
    O2 = change_basis(reference("O"), random_unit_preserving_orthogonal(8, seed=4))
    assert len(derivations(O2)[0]) == 14


def test_split_complex_der_dim_0():
    assert len(derivations(two_dim(1.0))[0]) == 0


def test_conjugation_is_SO3_and_double_cover():
    H = reference("H")
    rng = np.random.default_rng(0)
    for _ in range(50):
        q = rng.normal(size=4)
        q /= np.linalg.norm(q)
        M = conjugation_matrix(H, q)
        assert np.allclose(M.T @ M, np.eye(3), atol=1e-9)
        assert np.isclose(np.linalg.det(M), 1.0)
        assert np.allclose(M, conjugation_matrix(H, -q), atol=1e-12)


@pytest.mark.parametrize("t", [0.3, 0.7, 1.2])
def test_conjugation_angle_is_twice_quaternion_angle(t):
    H = reference("H")
    q = np.array([np.cos(t), np.sin(t), 0, 0])
    M = conjugation_matrix(H, q)
    angle = np.arccos(np.clip((np.trace(M) - 1) / 2, -1, 1))
    assert np.isclose(angle, 2 * t)
