"""Phase 12 controls W1, W2."""
import numpy as np

from algebra_search.core import reference
from algebra_search.fuzzy_blocks import fuzzy_spectrum_blocks, r1_blocks_at_k
from algebra_search.readout import fuzzy_spectrum, su2_generators, su3_generators, top_component


def test_W1_blocks_equal_dense_spectrum():
    for T, k in ((su2_generators(reference("H")), 29), (su3_generators(reference("O")), 6)):
        t = top_component(T, k)
        assert np.abs(fuzzy_spectrum_blocks(t, T) - fuzzy_spectrum(t)).max() < 1e-8


def test_W2_su2_large_N_is_two():
    assert abs(r1_blocks_at_k(su2_generators(reference("H")), 100)["R1"] - 2) <= 0.1
