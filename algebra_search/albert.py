"""Phase 11: Jordan algebras J3(K) of 3x3 K-Hermitian matrices (K = R, C, H, O)."""
from __future__ import annotations

import numpy as np

from .multiplicity import _conj, jordan

PAIRS = [(0, 1), (0, 2), (1, 2)]


def herm3_basis(K):
    """Basis orthonormal for tr(X o Y): diagonal units, and (e_a at ij, conj e_a at ji)/sqrt 2."""
    d = K.shape[0]
    basis = []
    for i in range(3):
        X = np.zeros((3, 3, d))
        X[i, i, 0] = 1
        basis.append(X)
    for i, j in PAIRS:
        for a in range(d):
            X = np.zeros((3, 3, d))
            e = np.zeros(d)
            e[a] = 1
            X[i, j], X[j, i] = e / np.sqrt(2), _conj(e) / np.sqrt(2)
            basis.append(X)
    return basis


def coords(X):
    return np.concatenate([[X[i, i, 0] for i in range(3)]] + [np.sqrt(2) * X[i, j] for i, j in PAIRS])


def jordan_tensor(K):
    B = herm3_basis(K)
    n = len(B)
    J = np.zeros((n, n, n))
    for p in range(n):
        for q in range(n):
            J[p, q] = coords(jordan(K, B[p], B[q]))
    return J


def unit_coords(K):
    return np.concatenate([[1, 1, 1], np.zeros(3 * K.shape[0])])


def jordan_degree(J, unit, seed=0, tol=1e-9):
    """Degree of the minimal polynomial of a generic element (powers x^(k+1) = x o x^k)."""
    x = np.random.default_rng(seed).normal(size=J.shape[0])
    powers = [unit, x]
    while True:
        M = np.array(powers)
        s = np.linalg.svd(M, compute_uv=False)
        if s[-1] < tol * s[0]:
            return len(powers) - 1
        powers.append(np.einsum("i,j,ijk->k", x, powers[-1], J))
        if len(powers) > J.shape[0] + 1:
            return None


def jordan_identity_tensor_residual(J, samples=5, seed=0):
    rng = np.random.default_rng(seed)
    m = lambda a, b: np.einsum("i,j,ijk->k", a, b, J)
    worst = 0.0
    for _ in range(samples):
        x, y = rng.normal(size=J.shape[0]), rng.normal(size=J.shape[0])
        x2 = m(x, x)
        worst = max(worst, np.linalg.norm(m(m(x, y), x2) - m(x, m(y, x2))) / np.linalg.norm(m(m(x, y), x2)))
    return worst
