import numpy as np
import torch

from algebra_search.physics import TERMS, _X, _Y, _Z, dirac_dispersion_error, min_complex_rep_dim


def explicit_renou_value():
    """Paper's complex strategy (Appendix E): phi+ sources, Bell measurement, Z/X/Y, D/E combos."""
    X, Y, Z = _X.numpy(), _Y.numpy(), _Z.numpy()
    phi = np.array([1, 0, 0, 1]) / np.sqrt(2)
    Psi = np.kron(phi, phi)
    A = [Z, X, Y]
    D = lambda a, b: (a + b) / np.sqrt(2)
    E = lambda a, b: (a - b) / np.sqrt(2)
    C = [D(Z, X), E(Z, X), D(Z, Y), E(Z, Y), D(X, Y), E(X, Y)]
    s = 1 / np.sqrt(2)
    bell = [np.array([1, 0, 0, 1]) * s, np.array([0, 1, 1, 0]) * s,
            np.array([1, 0, 0, -1]) * s, np.array([0, 1, -1, 0]) * s]
    tot = 0.0
    for b in range(4):
        b1, b2 = b >> 1, b & 1
        sg = {"s1": (-1) ** b1, "s2": (-1) ** b2, "s12": (-1) ** (b1 + b2)}
        P = np.outer(bell[b], bell[b])
        for x, z, t, e in TERMS:
            tot += sg[t] * e * np.real(Psi.conj() @ np.kron(np.kron(A[x - 1], P), C[z - 1]) @ Psi)
    return tot


def test_paper_strategy_reaches_six_root_two():
    assert np.isclose(explicit_renou_value(), 6 * np.sqrt(2))


def test_dirac_matrices_need_complex_dim_4_and_give_relativistic_dispersion():
    k, G = min_complex_rep_dim(1, 3, kmax=4)
    assert k == 4
    assert dirac_dispersion_error(G) < 1e-8
