"""Blind numerical search for algebras satisfying a set of laws.

The searcher is told only: dimension n (swept, not chosen), a unit exists,
and which laws must hold. It is never shown i, quaternion tables, angles or
coordinates. A dimension "admits" a law set if some restart drives the exact
tensor residual to (numerical) zero.

Note: failure to find a solution is numerical evidence, not a proof of
non-existence. For the composition law the true answer is known (Hurwitz,
1898: only n = 1, 2, 4, 8), which is what makes it a good benchmark.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import torch

from .core import DTYPE, loss, n_free, unital_tensor

SOLVED = 1e-20  # squared-residual threshold (=> max residual ~1e-10)


@dataclass
class Result:
    n: int
    laws: tuple
    best_loss: float
    solved: bool
    restarts: int
    solutions: list = field(default_factory=list)  # numpy tensors
    seconds: float = 0.0


def _one_run(n, laws, gen, scale=1.0, iters=400):
    free = (torch.randn(n_free(n), generator=gen, dtype=DTYPE) * scale).requires_grad_()
    opt = torch.optim.LBFGS([free], lr=1, max_iter=iters, tolerance_grad=1e-16,
                            tolerance_change=1e-24, history_size=50,
                            line_search_fn="strong_wolfe")

    def closure():
        opt.zero_grad()
        L = loss(unital_tensor(free, n), laws)
        L.backward()
        return L

    for _ in range(4):  # a few LBFGS bursts
        opt.step(closure)
    with torch.no_grad():
        C = unital_tensor(free, n)
        return float(loss(C, laws)), C.numpy().copy()


def search(n, laws, restarts=30, seed=0, keep=3, stop_after=None):
    t0 = time.time()
    gen = torch.Generator().manual_seed(seed * 1000 + n)
    best, sols, done = float("inf"), [], 0
    for _ in range(restarts):
        done += 1
        if n == 1:  # nothing free: the algebra is R itself
            L, C = float(loss(unital_tensor(torch.zeros(0, dtype=DTYPE), 1), laws)), None
            C = unital_tensor(torch.zeros(0, dtype=DTYPE), 1).numpy()
        else:
            L, C = _one_run(n, laws, gen)
        best = min(best, L)
        if L < SOLVED and len(sols) < keep:
            sols.append(C)
        if stop_after and len(sols) >= stop_after:
            break
        if n == 1:
            break
    return Result(n, tuple(laws), best, best < SOLVED, done, sols, time.time() - t0)
