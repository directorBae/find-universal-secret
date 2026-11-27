"""Dimension estimators that never see coordinates.

Every function takes relational data only: a graph (adjacency), an operator
spectrum, or a causal order. Fitting windows are arguments so that they can
be fixed in advance (docs/phase3_criteria.md).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.sparse.csgraph import breadth_first_order, shortest_path
from scipy.special import gammaln


def _slope(x, y):
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


# ------------------------------------------------------------- graph-based

def central_nodes(A: sp.spmatrix, count: int) -> np.ndarray:
    """Nodes of smallest eccentricity (graph centre) - a coordinate-free 'interior'."""
    D = shortest_path(A, unweighted=True, directed=False)
    ecc = D.max(axis=1)
    return np.argsort(ecc, kind="stable")[:count]


def hausdorff_dim(A: sp.spmatrix, r_window: tuple[int, int], sources: int = 30, seed: int = 0,
                  interior_only: bool = True, nodes=None) -> float:
    """d = 1 + slope of log(shell size) vs log r, averaged over random sources.

    With interior_only, sources are drawn from nodes whose ball of radius
    r_max does not touch a low-degree (boundary) node - chosen from the graph
    alone, no coordinates.
    """
    rng = np.random.default_rng(seed)
    N = A.shape[0]
    r0, r1 = r_window
    deg = np.asarray(A.sum(axis=1)).ravel()
    cand = rng.permutation(N) if nodes is None else np.asarray(nodes)
    if nodes is not None:
        interior_only = False
    shells, used = [], 0
    for s in cand:
        dist = shortest_path(A, indices=s, unweighted=True, directed=False)
        if interior_only:
            ball = dist <= r1
            if deg[ball].min() < np.median(deg):
                continue
        counts = np.bincount(dist[np.isfinite(dist)].astype(int), minlength=r1 + 1)[: r1 + 1]
        shells.append(counts)
        used += 1
        if used >= sources:
            break
    if not shells:
        raise ValueError("no interior source found; enlarge the graph or shrink r_window")
    S = np.mean(shells, axis=0)
    r = np.arange(r0, r1 + 1)
    return 1.0 + _slope(r, S[r])


def local_hausdorff_slopes(A, windows, sources=30, seed=0):
    return [hausdorff_dim(A, w, sources, seed, interior_only=False) for w in windows]


def spectral_dim(A: sp.spmatrix, t_window: tuple[int, int], sources: int = 40, seed: int = 0,
                 nodes=None) -> float:
    """Lazy random walk return probability P(t) ~ t^(-d/2)."""
    rng = np.random.default_rng(seed)
    N = A.shape[0]
    deg = np.asarray(A.sum(axis=1)).ravel()
    W = sp.diags(1.0 / deg) @ A
    P = 0.5 * (sp.identity(N) + W)
    t0, t1 = t_window
    src = rng.choice(N, size=min(sources, N), replace=False) if nodes is None else np.asarray(nodes)
    ret = np.zeros(t1 + 1)
    for s in src:
        v = np.zeros(N)
        v[s] = 1.0
        for t in range(1, t1 + 1):
            v = P.T @ v
            ret[t] += v[s]
    ret /= len(src)
    t = np.arange(t0, t1 + 1)
    return -2.0 * _slope(t, ret[t])


def laplacian_spectrum(A: sp.spmatrix, k: int) -> np.ndarray:
    from scipy.sparse.linalg import eigsh
    L = sp.diags(np.asarray(A.sum(axis=1)).ravel()) - A
    w = eigsh(L.astype(float), k=k, sigma=-1e-3, which="LM", return_eigenvectors=False)
    return np.sort(w)


# ----------------------------------------------------------- spectrum-based

def weyl_dim(eigs: np.ndarray, k_window: tuple[int, int]) -> float:
    """N(lambda) ~ lambda^(d/2): regress log(count) on log(lambda) over k in window."""
    w = np.sort(eigs[eigs > 1e-9 * max(eigs.max(), 1)])
    k = np.arange(1, len(w) + 1)
    lo, hi = k_window
    sel = slice(lo - 1, hi)
    return 2.0 * _slope(w[sel], k[sel])


def heat_trace_dim(eigs: np.ndarray, t_window: tuple[float, float], points: int = 20) -> float:
    t = np.geomspace(*t_window, points)
    K = np.array([np.exp(-ti * eigs).sum() for ti in t])
    return -2.0 * _slope(t, K)


# ---------------------------------------------------------- causal-set based

def ordering_fraction(rel: np.ndarray) -> float:
    N = rel.shape[0]
    return float(rel.sum() / (N * (N - 1) / 2))


def myrheim_meyer(r: float) -> float:
    """Invert r = Gamma(d+1) Gamma(d/2) / (2 Gamma(3d/2)) for d (Alexandrov interval)."""
    f = lambda d: np.exp(gammaln(d + 1) + gammaln(d / 2) - gammaln(3 * d / 2)) / 2 - r
    return float(brentq(f, 1.0001, 20.0))
