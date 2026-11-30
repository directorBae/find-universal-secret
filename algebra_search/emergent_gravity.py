"""Phase 15: relativistic-like behaviour of entanglement geometry (docs/phase15_criteria.md).

Free fermions on an L x L periodic square lattice (the lattice is an INPUT: this phase does
not derive dimension). Geometry = weighted mutual-information kNN graph with shuffled labels,
edge length -ln(I/I_max). We test a causal cone (local quench) and the response of the
geometry to a local energy perturbation (deficit angle, as in 2+1 gravity).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra

from .benchmarks import mutual_information


def lattice_hamiltonian(L, m=1.0, t=1.0, V0=0.0, R=2):
    N = L * L
    H = np.zeros((N, N))
    idx = lambda x, y: (x % L) * L + (y % L)
    c = L // 2
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            H[i, i] = m * (-1) ** (x + y)
            if (min(abs(x - c), L - abs(x - c)) ** 2 + min(abs(y - c), L - abs(y - c)) ** 2) <= R * R:
                H[i, i] += V0
            for dx, dy in ((1, 0), (0, 1)):
                j = idx(x + dx, y + dy)
                H[i, j] = H[j, i] = -t
    mass_sites = [idx(x, y) for x in range(L) for y in range(L)
                  if (min(abs(x - c), L - abs(x - c)) ** 2 + min(abs(y - c), L - abs(y - c)) ** 2) <= R * R]
    return H, idx(c, c), mass_sites


def ground_correlation(H):
    E, V = np.linalg.eigh(H)
    occ = V[:, E < 0]
    return occ @ occ.T


def weighted_mi_graph(C, k=4, perm=None):
    """kNN graph on mutual information with edge length -ln(I/I_max). Labels optionally shuffled."""
    if perm is not None:
        C = C[np.ix_(perm, perm)]
    I = mutual_information(C)
    Imax = 2 * np.log(2)          # theoretical maximum for a pair of modes (criteria correction 1)
    N = I.shape[0]
    nb = np.argsort(-I, axis=1)[:, :k]
    rows = np.repeat(np.arange(N), k)
    cols = nb.ravel()
    w = -np.log(np.clip(I[rows, cols], 1e-300, None) / Imax) + 1e-12
    A = sp.csr_matrix((w, (rows, cols)), shape=(N, N))
    return A.maximum(A.T)


def distances_from(A, source):
    return dijkstra(A, directed=False, indices=source)


def energy(H0, C):
    return float(np.sum(H0 * C.T))


def deficit_angles(d_flat, d_pert, radii):
    out = []
    for r in radii:
        a0, a1 = np.sum(d_flat <= r), np.sum(d_pert <= r)
        out.append(2 * np.pi * (1 - a1 / a0))
    return np.array(out)


def quench_arrival_times(L=30, m=1.0, kick=0.5, eps=1e-4, times=np.linspace(0, 15, 151)):
    """Local quench at the centre; first time |delta n_i| > eps for every site."""
    H0, centre, _ = lattice_hamiltonian(L, m=m)
    G = ground_correlation(H0)
    H1 = H0.copy()
    H1[centre, centre] += kick
    D, V = np.linalg.eigh(H1)
    Gt = V.T @ G @ V
    n0 = np.diag(G)
    arrival = np.full(L * L, np.nan)
    for t in times[1:]:
        ph = np.exp(1j * (D[:, None] - D[None, :]) * t)
        M = Gt * ph
        n = np.real(((V @ M) * V).sum(axis=1))
        hit = np.isnan(arrival) & (np.abs(n - n0) > eps)
        arrival[hit] = t
    return arrival, H0, G, centre
