"""Phase 11 controls A1-A5 (docs/phase11_criteria.md)."""
import pytest

from algebra_search.albert import jordan_degree, jordan_identity_tensor_residual, jordan_tensor, unit_coords
from algebra_search.core import reference
from algebra_search.readout import r2_orbit
from algebra_search.symmetry import derivations, lie_rank

EXPECT = {"R": (3, 1, 3), "C": (8, 2, 6), "H": (21, 3, 12), "O": (52, 4, 24)}


@pytest.mark.parametrize("name", list(EXPECT))
def test_A1_to_A5(name):
    K = reference(name)
    J = jordan_tensor(K)
    assert jordan_identity_tensor_residual(J) < 1e-10                      # A1
    der, amb = derivations(J)
    dim, rank, orbit = EXPECT[name]
    assert len(der) == dim and not amb                                     # A2
    assert lie_rank(der) == rank                                           # A3
    assert r2_orbit(der) == orbit                                          # A4
    assert jordan_degree(J, unit_coords(K)) == 3                           # A5
