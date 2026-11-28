"""Read the symmetry group *off* the algebra (the reverse of symmetry discovery).

derivations(C)
    Lie algebra Der(A) of linear maps D with D(xy) = D(x)y + xD(y): the
    infinitesimal automorphisms. Solved as the null space of a linear system,
    so nothing about rotations or groups is assumed.
    Known answers: Der(R) = Der(C) = 0, Der(H) = so(3), Der(O) = g2 (dim 14).

conjugation_matrix(C, q)
    x -> q x q^{-1} on the trace-zero ("imaginary") part, in a basis that is
    orthonormal for the algebra's own trace form -t(xy). q^{-1} is computed
    from L_q, not from a conjugation formula.
"""
from __future__ import annotations

import numpy as np

from .core import left_mult_matrix, product

GAP = 1e3  # required ratio between the last nonzero and first "zero" singular value


def derivations(C: np.ndarray, tol: float = 1e-7):
    """(basis of Der(A) as (k, n, n) array, ambiguous_flag)."""
    n = C.shape[0]
    I = np.eye(n)
    # rows (i, j, m), columns (p, q) for unknown D[p, q] where D(e_q) = sum_p D[p, q] e_p
    M = (np.einsum("mp,ijq->ijmpq", I, C)
         - np.einsum("iq,pjm->ijmpq", I, C)
         - np.einsum("jq,ipm->ijmpq", I, C)).reshape(n ** 3, n * n)
    # thin SVD: M is n^3 x n^2, so all n^2 right vectors are still returned; full_matrices=True
    # would build an n^3 x n^3 U (3 GB at n = 27)
    _, s, Vt = np.linalg.svd(M, full_matrices=False)
    s_full = np.concatenate([s, np.zeros(n * n - len(s))]) if len(s) < n * n else s
    smax = s_full[0] if s_full[0] > 0 else 1.0
    null = s_full < tol * smax
    k = int(null.sum())
    ambiguous = False
    if 0 < k < n * n:
        last_nonzero, first_zero = s_full[~null][-1], max(s_full[null][0], 1e-300)
        ambiguous = last_nonzero / first_zero < GAP
    elif k == 0 and s_full[-1] < 1e-4 * smax:
        ambiguous = True
    basis = Vt[n * n - k:].reshape(k, n, n) if k else np.zeros((0, n, n))
    return basis, ambiguous


def _structure_constants(basis):
    """f[a, b, c] with [D_a, D_b] = sum_c f[a, b, c] D_c (least squares)."""
    k = len(basis)
    B = basis.reshape(k, -1).T  # columns = flattened basis
    f = np.zeros((k, k, k))
    for a in range(k):
        for b in range(k):
            comm = basis[a] @ basis[b] - basis[b] @ basis[a]
            f[a, b] = np.linalg.lstsq(B, comm.ravel(), rcond=None)[0]
    return f


def killing_form(basis) -> np.ndarray:
    f = _structure_constants(basis)
    ad = np.transpose(f, (0, 2, 1))  # ad[a][c, b] = f[a, b, c]
    return np.einsum("aij,bji->ab", ad, ad)  # K_ab = tr(ad_a ad_b)


def lie_rank(basis, seed: int = 0) -> int:
    """Dimension of the centraliser of a generic element (= rank if semisimple)."""
    k = len(basis)
    if k == 0:
        return 0
    f = _structure_constants(basis)
    X = np.random.default_rng(seed).normal(size=k)
    adX = np.einsum("a,abc->cb", X, f)
    s = np.linalg.svd(adX, compute_uv=False)
    return int(np.sum(s < 1e-8 * max(s[0], 1e-300)))


def _imaginary_basis(C):
    """Orthonormal basis (for -t(xy)) of the trace-zero subspace t(x) = tr(L_x)/n = 0."""
    n = C.shape[0]
    t = np.array([np.trace(left_mult_matrix(C, e)) / n for e in np.eye(n)])
    # null space of t
    _, _, Vt = np.linalg.svd(t[None, :])
    V = Vt[1:]  # (n-1, n)
    G = -np.array([[t @ product(C, u, v) for v in V] for u in V])
    G = (G + G.T) / 2
    w, U = np.linalg.eigh(G)
    if np.any(w <= 0):
        raise ValueError("trace form is not negative definite on the imaginary part")
    return (U / np.sqrt(w)).T @ V  # rows orthonormal for -t(xy)


def conjugation_matrix(C: np.ndarray, q: np.ndarray) -> np.ndarray:
    n = C.shape[0]
    one = np.eye(n)[0]
    q_inv = np.linalg.solve(left_mult_matrix(C, q), one)  # q * q_inv = 1
    E = _imaginary_basis(C)
    G = -np.array([[np.trace(left_mult_matrix(C, product(C, a, b))) / n for b in E] for a in E])
    imgs = np.array([product(C, product(C, q, e), q_inv) for e in E])
    # coordinates of images in basis E via the trace form (E is orthonormal for it)
    t = np.array([np.trace(left_mult_matrix(C, e)) / n for e in np.eye(n)])
    coords = np.array([[-(t @ product(C, img, e)) for e in E] for img in imgs])
    return coords.T @ np.linalg.inv(G)
