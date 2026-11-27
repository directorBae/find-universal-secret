"""Finite-dimensional real algebras described only by structure constants.

An n-dimensional real algebra is a tensor C of shape (n, n, n):

    e_i * e_j = sum_k C[i, j, k] e_k

Nothing about "space", "angle" or "rotation" is put in. The only extra
assumption is that a unit element exists, which we may take to be e_0
without loss of generality (any basis can be rotated so the unit is first).

All constraints are written as exact tensor identities, so a residual of
zero means the identity holds for *all* x, y, z, not just sampled points.
"""
from __future__ import annotations

import numpy as np
import torch

DTYPE = torch.float64


# ---------------------------------------------------------------- building

def unital_tensor(free: torch.Tensor, n: int) -> torch.Tensor:
    """Assemble C from the free block C[1:, 1:, :] and the unit rows.

    e_0 * e_j = e_j and e_i * e_0 = e_i are imposed exactly, so the
    optimiser only searches over products of non-unit basis elements.
    """
    C = torch.zeros(n, n, n, dtype=free.dtype)
    eye = torch.eye(n, dtype=free.dtype)
    C[0] = eye                                                         # e0 * ej = ej
    C[:, 0, :] = eye                                                   # ei * e0 = ei
    if n > 1:
        C[1:, 1:, :] = free.reshape(n - 1, n - 1, n)
    return C


def change_basis(C: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Structure constants in the basis e'_i = sum_a P[a, i] e_a."""
    return np.einsum("ai,bj,abc,kc->ijk", P, P, C, np.linalg.inv(P))


def n_free(n: int) -> int:
    return (n - 1) * (n - 1) * n


def product(C, x, y):
    """(x * y)_k = x_i y_j C_ijk  (works for numpy and torch)."""
    lib = torch if isinstance(C, torch.Tensor) else np
    return lib.einsum("i,j,ijk->k", x, y, C)


def left_mult_matrix(C, u):
    """Matrix of y -> u * y."""
    lib = torch if isinstance(C, torch.Tensor) else np
    return lib.einsum("i,ijk->kj", u, C)


# ---------------------------------------------------------- constraint terms
# Each returns a residual tensor that is identically zero iff the law holds.

def r_commutative(C):
    return C - C.transpose(0, 1)


def r_associative(C):
    # (e_i e_j) e_l - e_i (e_j e_l), coefficient on e_m
    left = torch.einsum("ijk,klm->ijlm", C, C)
    right = torch.einsum("jlk,ikm->ijlm", C, C)
    return left - right


def r_alternative(C):
    # (x x) y = x (x y) and (y x) x = y (x x), polarised over x
    a = torch.einsum("ijk,klm->ijlm", C, C) - torch.einsum("jlk,ikm->ijlm", C, C)
    # associator A(i,j,l); alternative <=> A antisymmetric in each adjacent pair
    return torch.cat([(a + a.permute(1, 0, 2, 3)).flatten(),
                      (a + a.permute(0, 2, 1, 3)).flatten()])


def r_composition(C):
    """|x y|^2 = |x|^2 |y|^2 for the coordinate norm.

    Coefficient form (polarised in both arguments):
        sum_k C_ijk C_abk + C_ajk C_ibk = 2 delta_ia delta_jb
    Using the coordinate norm loses no generality: if a unital algebra is a
    composition algebra for *some* positive-definite form, Gram-Schmidt
    starting from the unit gives a basis where that form is the identity.
    """
    n = C.shape[0]
    eye = torch.eye(n, dtype=C.dtype)
    lhs = torch.einsum("ijk,abk->iajb", C, C) + torch.einsum("ajk,ibk->iajb", C, C)
    rhs = 2 * torch.einsum("ia,jb->iajb", eye, eye)
    return lhs - rhs


CONSTRAINTS = {
    "commutative": r_commutative,
    "associative": r_associative,
    "alternative": r_alternative,
    "composition": r_composition,
}


def loss(C, laws):
    return sum((CONSTRAINTS[name](C) ** 2).sum() for name in laws)


def residuals(C, laws=CONSTRAINTS):
    C = torch.as_tensor(C, dtype=DTYPE)
    return {name: float(CONSTRAINTS[name](C).abs().max()) for name in laws}


# ------------------------------------------------------- reference algebras

def reference(name: str) -> np.ndarray:
    """Textbook tables, used only by tests, never by the search."""
    if name == "R":
        return np.ones((1, 1, 1))
    if name == "C":
        C = np.zeros((2, 2, 2))
        C[0, 0, 0] = C[0, 1, 1] = C[1, 0, 1] = 1
        C[1, 1, 0] = -1
        return C
    if name in ("H", "O"):
        n = 4 if name == "H" else 8
        # Cayley-Dickson doubling with (a,b)(c,d) = (ac - d*b, da + bc*)
        return _cayley_dickson(n)
    raise KeyError(name)


def _cayley_dickson(n):
    def conj(v):
        w = -v.copy()
        w[0] = v[0]
        return w

    def mul(x, y):
        m = len(x)
        if m == 1:
            return x * y
        h = m // 2
        a, b, c, d = x[:h], x[h:], y[:h], y[h:]
        return np.concatenate([mul(a, c) - mul(conj(d), b),
                               mul(d, a) + mul(b, conj(c))])

    E = np.eye(n)
    return np.stack([np.stack([mul(E[i], E[j]) for j in range(n)]) for i in range(n)])
