"""Phase 7 controls K1-K4 (docs/phase7_criteria.md) plus tool sanity checks."""
import numpy as np
import pytest

from algebra_search.core import reference
from algebra_search.readout import (g2_generators, generator_graph, group_algebra_generators, r1_spectral,
                                    r2_orbit, r3_entanglement, su2_generators, su3_generators, sym_power)

H, O = reference("H"), reference("O")


def test_sym_power_keeps_generators_antisymmetric():
    T = sym_power(su2_generators(H), 3)
    assert np.allclose(T, -T.transpose(0, 2, 1), atol=1e-10)


def test_K1_su2_fuzzy_sphere():
    assert abs(r1_spectral(su2_generators(H))["R1"] - 2) <= 0.3


@pytest.mark.slow
def test_K2_su3_fuzzy_cp2():
    assert abs(r1_spectral(su3_generators(O))["R1"] - 4) <= 0.4


def test_K3_orbits():
    assert r2_orbit(su2_generators(H)[:, 1:, 1:]) == 2    # so(3) on Im H -> S^2
    assert r2_orbit(g2_generators(O)[:, 1:, 1:]) == 6     # G2 on Im O -> S^6


def test_K4_group_algebra_entanglement():
    assert abs(r3_entanglement(generator_graph(group_algebra_generators((30, 30))))["R3"] - 2) <= 0.3
    assert abs(r3_entanglement(generator_graph(group_algebra_generators((600,))))["R3"] - 1) <= 0.3
