"""Relational inputs with known dimension (generators only; estimators never see coordinates)."""
from __future__ import annotations

import itertools

import numpy as np
import scipy.sparse as sp


def torus_lattice(d: int, L: int) -> sp.csr_matrix:
    N = L ** d
    idx = np.arange(N).reshape((L,) * d)
    rows, cols = [], []
    for ax in range(d):
        nb = np.roll(idx, -1, axis=ax)
        rows += [idx.ravel(), nb.ravel()]
        cols += [nb.ravel(), idx.ravel()]
    r, c = np.concatenate(rows), np.concatenate(cols)
    return sp.csr_matrix((np.ones(len(r)), (r, c)), shape=(N, N))


def random_regular(N: int, k: int, seed: int = 0) -> sp.csr_matrix:
    import networkx as nx  # optional dependency
    G = nx.random_regular_graph(k, N, seed=seed)
    return nx.to_scipy_sparse_array(G, format="csr").astype(float)


def _spin_matrices(j: float):
    m = np.arange(j, -j - 1, -1)
    N = len(m)
    Jz = np.diag(m)
    Jp = np.zeros((N, N))
    for a in range(1, N):
        Jp[a - 1, a] = np.sqrt(j * (j + 1) - m[a] * (m[a] + 1))
    Jx = (Jp + Jp.T) / 2
    Jy = (Jp - Jp.T) / 2j
    return [Jx, Jy, Jz]


def fuzzy_sphere_laplacian_spectrum(N: int) -> np.ndarray:
    """Eigenvalues of X -> sum_i [J_i, [J_i, X]] on N x N matrices (spin j = (N-1)/2).

    Built from the commutation relations only, then diagonalised; the
    l(l+1) formula is never used.
    """
    J = _spin_matrices((N - 1) / 2)
    I = np.eye(N)
    ad = [np.kron(Ji, I) - np.kron(I, Ji.T) for Ji in J]
    Delta = sum(a @ a for a in ad)
    return np.sort(np.linalg.eigvalsh((Delta + Delta.conj().T) / 2))


def sprinkle_diamond(d: int, N: int, seed: int = 0) -> np.ndarray:
    """Causal relation matrix (i < j in time, j in future cone of i) for N points
    sprinkled uniformly into the Alexandrov interval of height 2 in d-dim Minkowski."""
    rng = np.random.default_rng(seed)
    pts = []
    while len(pts) < N:
        t = rng.uniform(0, 2)
        x = rng.uniform(-1, 1, size=d - 1)
        r = np.linalg.norm(x)
        if r < t and r < 2 - t:
            pts.append(np.concatenate([[t], x]))
    P = np.array(pts)
    P = P[np.argsort(P[:, 0])]
    dt = P[None, :, 0] - P[:, None, 0]
    dx = np.linalg.norm(P[None, :, 1:] - P[:, None, 1:], axis=2)
    return np.triu((dt > dx), k=1)  # only the relation is returned, not coordinates


def fermion_insulator_correlation(shape: tuple[int, ...], t: float = 1.0, m: float = 1.0) -> np.ndarray:
    """Ground-state <c_i^dag c_j> of an open-boundary tight-binding model with staggered
    potential m (-1)^(sum of coordinates), half filling. Gapped for m > 0."""
    sites = list(itertools.product(*[range(L) for L in shape]))
    index = {s: k for k, s in enumerate(sites)}
    N = len(sites)
    H = np.zeros((N, N))
    for s in sites:
        H[index[s], index[s]] = m * (-1) ** sum(s)
        for ax in range(len(shape)):
            nb = list(s)
            nb[ax] += 1
            nb = tuple(nb)
            if nb in index:
                H[index[s], index[nb]] = H[index[nb], index[s]] = -t
    E, V = np.linalg.eigh(H)
    occ = V[:, E < 0]
    return occ @ occ.T


def _h(nu):
    nu = np.clip(nu, 1e-15, 1 - 1e-15)
    return -(nu * np.log(nu) + (1 - nu) * np.log(1 - nu))


def mutual_information(Cm: np.ndarray) -> np.ndarray:
    """Two-site mutual information from a Gaussian-fermion correlation matrix."""
    N = Cm.shape[0]
    S1 = _h(np.diag(Cm))
    a, b, c = np.diag(Cm)[:, None], np.diag(Cm)[None, :], Cm
    tr, det = a + b, a * b - c * c
    disc = np.sqrt(np.clip(tr ** 2 / 4 - det, 0, None))
    S2 = _h(tr / 2 + disc) + _h(tr / 2 - disc)
    I = S1[:, None] + S1[None, :] - S2
    np.fill_diagonal(I, 0)
    return I


def knn_graph(I: np.ndarray, k: int) -> sp.csr_matrix:
    N = I.shape[0]
    nb = np.argsort(-I, axis=1)[:, :k]
    r = np.repeat(np.arange(N), k)
    A = sp.csr_matrix((np.ones(N * k), (r, nb.ravel())), shape=(N, N))
    A = ((A + A.T) > 0).astype(float)
    return A
