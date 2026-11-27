"""Blind search for the smallest real matrices realising a Clifford relation.

Find n real k x k matrices G_i with G_i G_j + G_j G_i = 2 eta_ij I, for
k = 1, 2, ... The first k with zero residual is the minimal real
representation (spinor) dimension. The search is never told the answer;
it is the same restart + L-BFGS pattern as Phase 1.
"""
from __future__ import annotations

import torch

DTYPE = torch.float64


def _residual(G, eta):
    n, k = G.shape[0], G.shape[1]
    I = torch.eye(k, dtype=DTYPE)
    anti = torch.einsum("iab,jbc->ijac", G, G)
    anti = anti + anti.transpose(0, 1)
    target = 2 * torch.einsum("ij,ac->ijac", eta, I)
    return ((anti - target) ** 2).sum()


def realisable(p: int, q: int, k: int, restarts: int = 12, seed: int = 0) -> tuple[bool, float]:
    n = p + q
    eta = torch.diag(torch.tensor([1.0] * p + [-1.0] * q, dtype=DTYPE))
    gen = torch.Generator().manual_seed(seed * 100 + k)
    best = float("inf")
    for _ in range(restarts):
        G = torch.randn(n, k, k, generator=gen, dtype=DTYPE).requires_grad_()
        opt = torch.optim.LBFGS([G], max_iter=500, tolerance_grad=1e-16, tolerance_change=1e-24,
                                history_size=50, line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            L = _residual(G, eta)
            L.backward()
            return L

        for _ in range(3):
            opt.step(closure)
        best = min(best, float(_residual(G.detach(), eta)))
        if best < 1e-20:
            return True, best
    return False, best


def min_real_rep_dim(p: int, q: int, kmax: int = 8) -> int | None:
    for k in range(1, kmax + 1):
        if realisable(p, q, k)[0]:
            return k
    return None
