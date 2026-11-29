"""Phase 12: exact weight-block diagonalisation of the fuzzy Laplacian (docs/phase12_criteria.md).

Delta(X) = -sum_a [t_a, [t_a, X]] commutes with the Cartan subalgebra, so in a weight basis
it is block diagonal over weight differences mu = lambda_alpha - lambda_beta. On an irreducible
component sum_a t_a^2 = -c I, hence the block is  2c delta + 2 sum_a (tau_a)_{gamma alpha} (tau_a)_{beta delta}.
"""
from __future__ import annotations

from collections import defaultdict

import numpy as np

from .dimension import heat_trace_dim, weyl_dim
from .readout import _top_space
from .symmetry import _structure_constants


def cartan_coefficients(T_small, seed=0):
    """Coefficient vectors (r, m) of a Cartan subalgebra, from structure constants of T_small."""
    f = _structure_constants(T_small)                      # [T_a, T_b] = sum_c f[a,b,c] T_c
    c = np.random.default_rng(seed).normal(size=len(T_small))
    adX = np.einsum("a,abc->cb", c, f)                     # column b: [X, T_b]
    _, s, Vt = np.linalg.svd(adX)
    return Vt[s < 1e-8 * s.max()]


def weight_basis(t, h, seed=1):
    H = np.einsum("ia,ajk->ijk", h, t)                     # Cartan elements on the big rep
    g = np.random.default_rng(seed).normal(size=len(h))
    G = 1j * np.einsum("i,ijk->jk", g, H)                  # Hermitian
    _, W = np.linalg.eigh((G + G.conj().T) / 2)
    weights = np.real(np.einsum("ja,ijk,ka->ai", W.conj(), 1j * H, W))
    return W, weights


def fuzzy_spectrum_blocks(t, T_small, decimals=6):
    m, N, _ = t.shape
    S = np.einsum("aij,ajk->ik", t, t)
    c = -np.trace(S) / N
    if not np.allclose(S, -c * np.eye(N), atol=1e-7 * max(abs(c), 1)):
        raise ValueError("generators are not on an irreducible component (Casimir not scalar)")
    W, lam = weight_basis(t, cartan_coefficients(T_small))
    tau = np.einsum("ji,ajk,kl->ail", W.conj(), t, W)
    groups = defaultdict(list)
    keys = np.round(lam[:, None, :] - lam[None, :, :], decimals)
    for a in range(N):
        for b in range(N):
            groups[tuple(keys[a, b])].append((a, b))
    eig = []
    for pairs in groups.values():
        P = np.array(pairs)
        al, be = P[:, 0], P[:, 1]
        M = 2 * c * np.eye(len(P), dtype=complex)
        for ta in tau:
            M += 2 * ta[al[:, None], al[None, :]] * ta[be[None, :], be[:, None]]
        eig.append(np.linalg.eigvalsh((M + M.conj().T) / 2))
    return np.sort(np.concatenate(eig))


def r1_from_spectrum(w, N, min_levels=10):
    nz = w[w > 1e-9 * w.max()]
    levels = int(1 + np.sum(np.diff(np.sort(nz)) > 1e-6 * nz.max())) if len(nz) else 0
    if levels < min_levels:
        return {"N": N, "levels": levels, "R1": None}
    lo, hi = nz[N // 2], nz[min(N * N // 4, len(nz) - 1)]
    dW = weyl_dim(nz, (N // 2, min(N * N // 4, len(nz))))
    dK = heat_trace_dim(nz, (3 / hi, 0.3 / lo))
    return {"N": N, "levels": levels, "weyl": dW, "heat": dK, "R1": (dW + dK) / 2}


def r1_blocks_at_k(T, k):
    mats, Q, sat = _top_space(T, k, cap=400 + 1)
    if sat:
        return {"k": k, "R1": None, "note": "top component exceeds N cap"}
    t = np.array([Q.T @ (x @ Q) for x in mats])
    out = r1_from_spectrum(fuzzy_spectrum_blocks(t, T), t.shape[1])
    out["k"] = k
    return out
