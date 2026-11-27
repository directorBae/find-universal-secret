"""Division algebras without a norm: "x*y = 0 only if x = 0 or y = 0".

Score of an algebra (scale-free, in [0, 1] for composition algebras = 1):

    division_score = sqrt( min_{x,y} |x y|^2 ) / sqrt( mean_{x,y} |x y|^2 )

with x, y ranging over unit directions. It is exactly 0 iff a zero divisor
pair exists, and the minimising pair is the witness.

The minimum is found adversarially by L-BFGS on the smooth quartic
|x y|^2 / (|x|^2 |y|^2) over pairs. (First-order descent on sigma_min of L_x
stalls near 1e-3 on the sedenions, whose zero divisors form a thin set; the
pair objective reaches 1e-33 there. See results/phase1b_report.md.)

The unit sphere is only a parametrisation of directions; no norm on the
algebra is assumed - the zero set does not depend on that choice.
"""
from __future__ import annotations

import time

import numpy as np
import torch

from .core import DTYPE, n_free, unital_tensor
from .search import Result


def _normalised_products(C: torch.Tensor, Z: torch.Tensor) -> torch.Tensor:
    """|x y|^2 for unit x = Z[:, :n]/|.|, y = Z[:, n:]/|.|  (batched)."""
    n = C.shape[0]
    x = Z[:, :n] / Z[:, :n].norm(dim=1, keepdim=True)
    y = Z[:, n:] / Z[:, n:].norm(dim=1, keepdim=True)
    return (torch.einsum("ri,rj,ijk->rk", x, y, C) ** 2).sum(1)


def _reference_scale(C: torch.Tensor, seed: int, m: int = 1024) -> torch.Tensor:
    gen = torch.Generator().manual_seed(10_000 + seed)
    Z = torch.randn(m, 2 * C.shape[0], generator=gen, dtype=DTYPE)
    return _normalised_products(C, Z).mean()


def _min_pairs(C: torch.Tensor, Z: torch.Tensor, rounds: int = 3, iters: int = 300):
    Z = Z.clone().requires_grad_()
    opt = torch.optim.LBFGS([Z], max_iter=iters, tolerance_grad=1e-30, tolerance_change=1e-30,
                            history_size=50, line_search_fn="strong_wolfe")

    def closure():
        opt.zero_grad()
        L = _normalised_products(C, Z).sum()
        L.backward()
        return L

    for _ in range(rounds):
        opt.step(closure)
    return Z.detach()


def _polish(C: np.ndarray, x: np.ndarray, y: np.ndarray, iters: int = 30):
    """Alternating exact minimisation: y <- argmin |L_x y|, x <- argmin |R_y x|.

    Each half-step is an SVD (exact for the fixed factor), so the objective
    never increases; it removes the precision floor L-BFGS hits on thin or
    ill-conditioned zero sets.
    """
    for _ in range(iters):
        Lx = np.einsum("i,ijk->kj", x, C)
        y = np.linalg.svd(Lx)[2][-1]
        Ry = np.einsum("j,ijk->ki", y, C)
        x = np.linalg.svd(Ry)[2][-1]
    return x, y


def division_score(C: np.ndarray, restarts: int = 32, seed: int = 0):
    """(score, (x, y)): score as in the module docstring, (x, y) the worst pair."""
    n = C.shape[0]
    Ct = torch.as_tensor(C, dtype=DTYPE)
    gen = torch.Generator().manual_seed(seed)
    Z = _min_pairs(Ct, torch.randn(restarts, 2 * n, generator=gen, dtype=DTYPE))
    v = _normalised_products(Ct, Z)
    k = int(torch.argmin(v))
    z = Z[k].numpy()
    x, y = z[:n] / np.linalg.norm(z[:n]), z[n:] / np.linalg.norm(z[n:])
    px, py = _polish(C, x, y)
    if np.sum(np.einsum("i,j,ijk->k", px, py, C) ** 2) < float(v[k]):
        x, y = px, py
    m = float(np.sum(np.einsum("i,j,ijk->k", x, y, C) ** 2))
    scale = float(_reference_scale(Ct, seed))
    return float(np.sqrt(max(m, 0.0) / scale)), (x, y)


# ------------------------------------------------------------------ search

def search_division(n: int, restarts: int = 10, seed: int = 0, pool: int = 128,
                    rounds: int = 40, threshold: float = 1e-3, max_coef: float = 1e3,
                    stop_after: int | None = 1) -> Result:
    """Look for an n-dim unital algebra with no zero divisors.

    Alternating max-min: the inner player moves a pool of (x, y) pairs to make
    |xy| small (L-BFGS); the outer player moves the structure constants to
    make the soft-min of the pool large. Only the independent re-check
    `division_score(..., restarts=64, seed=other)` decides success.
    """
    t0 = time.time()
    gen = torch.Generator().manual_seed(seed * 1000 + n)
    best, sols, done = 0.0, [], 0
    for _ in range(restarts):
        done += 1
        if n == 1:
            C = unital_tensor(torch.zeros(0, dtype=DTYPE), 1).numpy()
        else:
            C = _one_division_run(n, gen, pool, rounds)
        if np.abs(C).max() > max_coef:
            continue
        score, _ = division_score(C, restarts=64, seed=seed + 7)
        best = max(best, score)
        if score >= threshold:
            sols.append(C)
            if stop_after and len(sols) >= stop_after:
                break
        if n == 1:
            break
    return Result(n, ("division",), 1.0 - best, best >= threshold, done, sols, time.time() - t0)


def _normalised_det(C: torch.Tensor, X: torch.Tensor) -> torch.Tensor:
    """q(x) = det L_x / (||L_x||_F / sqrt n)^n  in [-1, 1]  (AM-GM)."""
    n = C.shape[0]
    L = torch.einsum("ri,ijk->rkj", X, C)
    rms = torch.sqrt((L ** 2).sum(dim=(1, 2)) / n)
    return torch.linalg.det(L) / rms ** n


def _one_division_run(n, gen, pool, rounds, tau=0.02, outer_steps=50, l2=1e-4, dense=1024):
    """Outer player maximises soft-min of q(x) over dense + adversarial x.

    det L_1 = 1 > 0 and the sphere is connected, so "no zero divisors"
    <=> det L_x > 0 for all x: a global condition a dense sample sees,
    unlike a local pool of pairs (which only plays whack-a-mole).
    """
    free = (torch.randn(n_free(n), generator=gen, dtype=DTYPE)).requires_grad_()
    Xd = torch.randn(dense, n, generator=gen, dtype=DTYPE)
    Xd = Xd / Xd.norm(dim=1, keepdim=True)
    Xa = torch.randn(pool, n, generator=gen, dtype=DTYPE)
    opt = torch.optim.Adam([free], lr=0.03)
    best_val, best_C = -2.0, None
    for _ in range(rounds):
        with torch.no_grad():
            C = unital_tensor(free, n)
        Xa = Xa.clone().requires_grad_()
        oa = torch.optim.Adam([Xa], lr=0.05)
        for _ in range(30):  # adversary: find directions with the smallest q
            oa.zero_grad()
            _normalised_det(C, Xa / Xa.norm(dim=1, keepdim=True)).sum().backward()
            oa.step()
        Xa = (Xa / Xa.norm(dim=1, keepdim=True)).detach()
        X = torch.cat([Xd, Xa])
        with torch.no_grad():
            m = float(_normalised_det(C, X).min())
            if m > best_val:
                best_val, best_C = m, C.numpy().copy()
        for _ in range(outer_steps):
            opt.zero_grad()
            C = unital_tensor(free, n)
            q = _normalised_det(C, X)
            softmin = -tau * torch.logsumexp(-q / tau, dim=0)
            (-softmin + l2 * (free ** 2).sum()).backward()
            opt.step()
    return best_C


def _one_division_run_pairs(n, gen, pool, rounds, tau=0.02, outer_steps=50, l2=1e-4):
    """First attempt (kept for the record): local pair pool. Fails at n = 4."""
    free = (torch.randn(n_free(n), generator=gen, dtype=DTYPE)).requires_grad_()
    Z = torch.randn(pool, 2 * n, generator=gen, dtype=DTYPE)
    ref = torch.randn(512, 2 * n, generator=gen, dtype=DTYPE)
    opt = torch.optim.Adam([free], lr=0.02)
    best_val, best_C = -1.0, None
    for _ in range(rounds):
        with torch.no_grad():
            C = unital_tensor(free, n)
        Z = _min_pairs(C, Z, rounds=1, iters=40)
        with torch.no_grad():  # keep the iterate whose freshly attacked pool minimum is largest
            v = _normalised_products(C, Z) / _normalised_products(C, ref).mean()
            if float(v.min()) > best_val:
                best_val, best_C = float(v.min()), C.numpy().copy()
        for _ in range(outer_steps):
            opt.zero_grad()
            C = unital_tensor(free, n)
            # |xy| (not |xy|^2): the squared form has zero gradient in C exactly
            # at a zero divisor, which is where the outer player needs signal.
            v = torch.sqrt(_normalised_products(C, Z) + 1e-18) / \
                torch.sqrt(_normalised_products(C, ref).mean())
            softmin = -tau * torch.logsumexp(-v / tau, dim=0)
            (-softmin + l2 * (free ** 2).sum()).backward()
            opt.step()
    return best_C
