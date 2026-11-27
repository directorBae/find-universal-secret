import numpy as np
import pytest

from algebra_search.core import reference, residuals

TOL = 1e-12

# expected truth table: (commutative, associative, alternative, composition)
EXPECTED = {
    "R": (True, True, True, True),
    "C": (True, True, True, True),
    "H": (False, True, True, True),
    "O": (False, False, True, True),
}


@pytest.mark.parametrize("name", EXPECTED)
def test_reference_algebra_laws(name):
    r = residuals(reference(name))
    got = tuple(r[k] < TOL for k in ("commutative", "associative", "alternative", "composition"))
    assert got == EXPECTED[name], r


def test_sedenions_fail_composition():
    from algebra_search.core import _cayley_dickson
    assert residuals(_cayley_dickson(16), ["composition"])["composition"] > 0.5


def test_complex_reference_is_i_squared_minus_one():
    C = reference("C")
    i = np.array([0.0, 1.0])
    assert np.allclose(np.einsum("i,j,ijk->k", i, i, C), [-1, 0])
