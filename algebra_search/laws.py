"""Phase 6 law library (proposed by Claude, documented in results/phase6_report.md).

Every law is an exact tensor identity on structure constants C (n, n, n),
zero iff the law holds for all elements. Laws from Phase 1 are reused.

Associator A[i, j, l, m] = coefficient of e_m in (e_i e_j) e_l - e_i (e_j e_l).
    left alternative   (xx)y = x(xy)   <=>  A + A(swap i,j) = 0
    right alternative  (yx)x = y(xx)   <=>  A + A(swap j,l) = 0
    flexible           (xy)x = x(yx)   <=>  A + A(swap i,l) = 0
Signed composition: N(xy) = N(x) N(y) with N(z) = z^T eta z, eta = diag(+1, ...)
    sum_kl eta_kl (C_ijk C_abl + C_ajk C_ibl) = 2 eta_ia eta_jb
"""
from __future__ import annotations

import numpy as np
import torch

from .core import r_alternative, r_associative, r_commutative


def associator(C):
    return torch.einsum("ijk,klm->ijlm", C, C) - torch.einsum("jlk,ikm->ijlm", C, C)


def r_left_alternative(C):
    a = associator(C)
    return a + a.permute(1, 0, 2, 3)


def r_right_alternative(C):
    a = associator(C)
    return a + a.permute(0, 2, 1, 3)


def r_flexible(C):
    a = associator(C)
    return a + a.permute(2, 1, 0, 3)


def signed_composition(q: int):
    """Residual for N(xy) = N(x)N(y) with q negative directions (unit direction positive)."""
    def r(C):
        n = C.shape[0]
        eta = torch.diag(torch.tensor([1.0] * (n - q) + [-1.0] * q, dtype=C.dtype))
        lhs = torch.einsum("ijk,abl,kl->iajb", C, C, eta) + torch.einsum("ajk,ibl,kl->iajb", C, C, eta)
        return lhs - 2 * torch.einsum("ia,jb->iajb", eta, eta)
    return r


LAW_LIBRARY = {
    "commutative": r_commutative,
    "associative": r_associative,
    "alternative": r_alternative,
    "left_alternative": r_left_alternative,
    "right_alternative": r_right_alternative,
    "flexible": r_flexible,
}


def residual_fns(laws, q=None):
    fns = [LAW_LIBRARY[name] for name in laws if name != "composition"]
    if "composition" in laws:
        fns.append(signed_composition(q or 0))
    return fns


# ------------------------------------------------------- reference tensors

def cayley_dickson(gammas) -> np.ndarray:
    """Cayley-Dickson algebra (a,b)(c,d) = (ac + g d* b, da + b c*), one gamma per doubling.

    gammas all -1: C, H, O. A +1 gives the split version at that step
    (split-complex, split-quaternions = M2(R), split-octonions).
    """
    def conj(v):
        w = -v.copy()
        w[0] = v[0]
        return w

    def mul(x, y, gs):
        m = len(x)
        if m == 1:
            return x * y
        h = m // 2
        a, b, c, d = x[:h], x[h:], y[:h], y[h:]
        g, rest = gs[-1], gs[:-1]
        return np.concatenate([mul(a, c, rest) + g * mul(conj(d), b, rest),
                               mul(d, a, rest) + mul(b, conj(c), rest)])

    n = 2 ** len(gammas)
    E = np.eye(n)
    return np.stack([np.stack([mul(E[i], E[j], list(gammas)) for j in range(n)]) for i in range(n)])
