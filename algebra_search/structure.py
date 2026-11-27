"""Identify a semisimple real algebra as M_m(R), M_m(C), M_m(H) or a sum of two.

Uses only invariants computed from the structure constants:

* the centre Z(A) (null space of x -> [x, e_i] for all i): dim 1 or 2;
  if 2, a central z with z^2 = -1 means centre C, z^2 = +1 means R + R;
* the signature of the trace form B(x, y) = tr(L_{xy}):
      s = (p_plus - p_minus) / sqrt(dim)  is  +1 for M_m(R),  -1 for M_m(H),
      0 for M_m(C), and +-sqrt(2) for M_m(R)+M_m(R) / M_m(H)+M_m(H).
  (Hermitian matrices are positive for Re tr(XY), anti-Hermitian negative:
  over R that is m(m+1)/2 vs m(m-1)/2, over H it is 2m^2-m vs 2m^2+m.)

The Bott table is never consulted.
"""
from __future__ import annotations

import numpy as np


def centre(C: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    N = C.shape[0]
    # [x, e_i] = sum_a x_a (C[a, i, :] - C[i, a, :]) = 0 for all i
    D = C - C.transpose(1, 0, 2)  # D[a, i, :] = coefficient vector of [e_a, e_i]
    # null space via the N x N Gram matrix (an SVD of the N^2 x N system is ~100x slower at N=256)
    G = np.einsum("aik,bik->ab", D, D)
    w, V = np.linalg.eigh(G)
    s = np.sqrt(np.clip(w, 0, None))
    return V[:, s < tol * max(s.max(), 1.0)].T


def trace_form_signature(C: np.ndarray, tol: float = 1e-9):
    N = C.shape[0]
    t = np.einsum("kjj->k", C)  # tr(L_{e_k}) = sum_j C[k, j, j]
    B = np.einsum("ijk,k->ij", C, t)
    B = (B + B.T) / 2
    w = np.linalg.eigvalsh(B)
    scale = np.abs(w).max()
    return int(np.sum(w > tol * scale)), int(np.sum(w < -tol * scale))


def classify(C: np.ndarray) -> str:
    N = C.shape[0]
    Z = centre(C)
    pp, pm = trace_form_signature(C)
    if pp + pm != N:
        return "not semisimple"
    s = (pp - pm) / np.sqrt(N)
    if len(Z) == 1:
        if np.isclose(s, 1):
            return f"M{int(round(np.sqrt(N)))}(R)"
        if np.isclose(s, -1):
            return f"M{int(round(np.sqrt(N / 4)))}(H)"
        return "?"
    if len(Z) == 2:
        z2 = _central_square_sign(C, Z)
        if z2 < 0:
            return f"M{int(round(np.sqrt(N / 2)))}(C)"
        half = N // 2
        if np.isclose(s, np.sqrt(2)):
            m = int(round(np.sqrt(half)))
            return f"M{m}(R)+M{m}(R)"
        if np.isclose(s, -np.sqrt(2)):
            m = int(round(np.sqrt(half / 4)))
            return f"M{m}(H)+M{m}(H)"
    return "?"


def _central_square_sign(C, Z):
    """Sign of the discriminant of the 2-dim centre (same trick as Phase 1's 2D classification)."""
    N = C.shape[0]
    one = np.zeros(N)
    one[0] = 1.0  # basis element 0 is the unit for the tensors built here
    z = Z[np.argmax([np.linalg.norm(v - (v @ one) * one) for v in Z])]
    z = z - (z @ one) * one
    z2 = np.einsum("i,j,ijk->k", z, z, C)
    # z^2 = a + b z  -> discriminant b^2 + 4a
    A = np.stack([one, z], axis=1)
    (a, b), *_ = np.linalg.lstsq(A, z2, rcond=None)
    return b * b + 4 * a
