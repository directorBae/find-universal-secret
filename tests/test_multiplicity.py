"""Phase 10 controls T1, T2, J1, J2 (docs/phase10_criteria.md)."""
import pytest

from algebra_search.core import reference
from algebra_search.multiplicity import (jordan_identity_residual, max_jordan_size,
                                         minimal_copies_for_spectral_locality, triality_algebra, triality_classes)


@pytest.mark.parametrize("name,dim", [("R", 0), ("C", 2), ("H", 9), ("O", 28)])
def test_T1_triality_dimensions(name, dim):
    assert len(triality_algebra(reference(name))) == dim


def test_T2_octonion_triality_has_three_inequivalent_reps():
    assert triality_classes(reference("O"))["classes"] == 3


@pytest.mark.parametrize("name", ["R", "C", "H"])
def test_J1_associative_hermitian_matrices_are_jordan(name):
    for n in range(1, 6):
        assert jordan_identity_residual(reference(name), n) < 1e-10


def test_J2_exceptional_jordan_stops_at_three():
    O = reference("O")
    assert all(jordan_identity_residual(O, n) < 1e-10 for n in (1, 2, 3))
    assert jordan_identity_residual(O, 4) > 1e-6
    assert max_jordan_size(O) == 3


def test_spectral_counting_minimum():
    assert minimal_copies_for_spectral_locality() == 2
