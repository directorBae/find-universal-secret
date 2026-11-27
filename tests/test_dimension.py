import numpy as np

from algebra_search.benchmarks import (fermion_insulator_correlation, fuzzy_sphere_laplacian_spectrum,
                                       knn_graph, mutual_information, sprinkle_diamond, torus_lattice)
from algebra_search.dimension import (hausdorff_dim, heat_trace_dim, myrheim_meyer, ordering_fraction,
                                      spectral_dim, weyl_dim)


def test_myrheim_meyer_inverse_known_points():
    assert np.isclose(myrheim_meyer(0.5), 2.0)
    assert np.isclose(myrheim_meyer(0.1), 4.0)


def test_weyl_on_synthetic_spectrum():
    k = np.arange(1, 400)
    assert abs(weyl_dim(k ** (2 / 3.0), (20, 300)) - 3.0) < 1e-6


def test_hausdorff_small_square_torus():
    assert abs(hausdorff_dim(torus_lattice(2, 30), (2, 8), sources=5) - 2) < 0.2


def test_spectral_small_square_torus():
    assert abs(spectral_dim(torus_lattice(2, 30), (5, 40), sources=5) - 2) < 0.2


def test_fuzzy_sphere_spectrum_is_l_l_plus_1():
    w = fuzzy_sphere_laplacian_spectrum(4)
    expected = np.sort(np.concatenate([[l * (l + 1)] * (2 * l + 1) for l in range(4)]))
    assert np.allclose(w, expected, atol=1e-9)


def test_sprinkle_2d_ordering_fraction():
    r = ordering_fraction(sprinkle_diamond(2, 600, seed=1))
    assert abs(r - 0.5) < 0.05


def test_mi_graph_of_chain_connects_neighbours():
    I = mutual_information(fermion_insulator_correlation((40,)))
    A = knn_graph(I, 2).toarray()
    assert A[10, 11] == 1 and A[10, 9] == 1
