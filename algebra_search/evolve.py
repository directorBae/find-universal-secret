"""Phase 6: evolutionary search over law programs, scored by the observation dictionary.

Genome = list of 1..3 genes; gene = (n, laws, q). Gene 0 is the spacetime
factor S, the rest are internal factors. Each gene is solved by blind search
(as in Phase 1); features are cached per gene.

Claude's role (no LLM API): designing the law library (laws.py) and the
initial proposals CLAUDE_PROPOSALS below, each with a stated rationale.
"""
from __future__ import annotations

import pickle
import random
import zlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch

from .core import DTYPE, n_free, unital_tensor
from .laws import residual_fns
from .observe import factor_features, fitness, observables

LAWS = ["commutative", "associative", "alternative", "left_alternative", "right_alternative",
        "flexible", "composition"]
SOLVED = 1e-20


@dataclass(frozen=True)
class Gene:
    n: int
    laws: frozenset
    q: int = 0

    def key(self):
        return (self.n, tuple(sorted(self.laws)), self.q if "composition" in self.laws else 0)

    def __str__(self):
        q = f",q={self.q}" if "composition" in self.laws else ""
        return f"[{self.n}|{'+'.join(sorted(self.laws)) or 'none'}{q}]"


# Claude's proposals: law sets chosen as hypotheses about what physics might need.
CLAUDE_PROPOSALS = [
    (Gene(2, frozenset({"composition"})), "normed division in dim 2: candidate complex structure / spacetime"),
    (Gene(2, frozenset({"composition"}), 1), "split norm in dim 2: boosts instead of rotations"),
    (Gene(4, frozenset({"composition"})), "normed dim 4: rotation group so(3) as internal symmetry"),
    (Gene(4, frozenset({"composition"}), 2), "split dim 4 (M2(R)): Lorentzian-like internal norm"),
    (Gene(8, frozenset({"composition"})), "normed dim 8: exceptional symmetry G2 > su(3)"),
    (Gene(8, frozenset({"composition"}), 4), "split octonions: non-compact G2"),
    (Gene(4, frozenset({"associative"})), "associativity alone in dim 4: H, M2(R), sums..."),
    (Gene(8, frozenset({"alternative"})), "alternativity without a norm in dim 8"),
    (Gene(4, frozenset({"flexible", "commutative"})), "commutative + flexible (Jordan-like)"),
    (Gene(3, frozenset({"left_alternative"})), "odd dimension with a weak law: does anything survive?"),
    (Gene(6, frozenset({"flexible"})), "dim 6 flexible: outside the Hurwitz dims"),
    (Gene(1, frozenset()), "the reals: trivial factor"),
]


class FactorCache:
    """Per-gene solutions + features, optionally persisted so a crash loses nothing."""

    def __init__(self, restarts=8, seed=0, path=None):
        self.restarts, self.seed, self.store = restarts, seed, {}
        self.path = Path(path) if path else None
        if self.path and self.path.exists():
            with open(self.path, "rb") as fh:
                self.store = pickle.load(fh)

    def save(self):
        if self.path:
            tmp = self.path.with_suffix(".tmp")
            with open(tmp, "wb") as fh:
                pickle.dump(self.store, fh)
            tmp.replace(self.path)  # atomic: a power cut never leaves a half-written cache

    def get(self, gene: Gene):
        k = gene.key()
        if k not in self.store:
            C = solve_factor(gene, self.restarts, self.seed)
            self.store[k] = (C, factor_features(C) if C is not None else None)
        return self.store[k]


def solve_factor(gene: Gene, restarts=8, seed=0):
    n = gene.n
    fns = residual_fns(gene.laws, gene.q)
    if n == 1:
        C = unital_tensor(torch.zeros(0, dtype=DTYPE), 1)
        return C.numpy() if all(float((f(C) ** 2).sum()) < SOLVED for f in fns) else None
    # zlib.crc32, not hash(): str hashes are randomised per process (PYTHONHASHSEED)
    gen = torch.Generator().manual_seed(seed * 7919 + zlib.crc32(repr(gene.key()).encode()) % 100_000)
    for _ in range(restarts):
        free = torch.randn(n_free(n), generator=gen, dtype=DTYPE).requires_grad_()
        if not fns:  # no laws: any algebra is a solution
            return unital_tensor(free.detach(), n).numpy()
        opt = torch.optim.LBFGS([free], max_iter=300, tolerance_grad=1e-16, tolerance_change=1e-24,
                                history_size=50, line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            C = unital_tensor(free, n)
            L = sum((f(C) ** 2).sum() for f in fns)
            L.backward()
            return L

        for _ in range(3):
            opt.step(closure)
        with torch.no_grad():
            C = unital_tensor(free, n)
            if float(sum((f(C) ** 2).sum() for f in fns)) < SOLVED:
                return C.numpy()
    return None


def evaluate(genome, cache, fitness_fn=fitness):
    feats = []
    for g in genome:
        C, f = cache.get(g)
        if C is None:
            return -1.0, None
        feats.append(f)
    return fitness_fn(feats), feats


# ---------------------------------------------------------------- operators

def random_gene(rng):
    n = rng.choice([1, 2, 2, 3, 4, 4, 5, 6, 7, 8, 8])
    laws = frozenset(l for l in LAWS if rng.random() < (0.45 if l == "composition" else 0.25))
    return Gene(n, laws, rng.randrange(n) if rng.random() < 0.3 else 0)


def mutate(genome, rng):
    g = list(genome)
    op = rng.choice(["n", "law", "q", "add", "remove", "swap", "replace"])
    i = rng.randrange(len(g))
    gene = g[i]
    if op == "n":
        n = max(1, min(8, gene.n + rng.choice([-1, 1]))) if rng.random() < 0.5 else rng.choice([1, 2, 4, 8])
        g[i] = Gene(n, gene.laws, min(gene.q, n - 1))
    elif op == "law":
        law = rng.choice(LAWS)
        g[i] = Gene(gene.n, gene.laws ^ {law}, gene.q)
    elif op == "q":
        g[i] = Gene(gene.n, gene.laws, rng.randrange(gene.n))
    elif op == "add" and len(g) < 3:
        g.append(random_gene(rng))
    elif op == "remove" and len(g) > 1:
        g.pop(i)
    elif op == "swap" and len(g) > 1:
        j = rng.randrange(len(g))
        g[i], g[j] = g[j], g[i]
    else:
        g[i] = random_gene(rng)
    return tuple(g)


def crossover(a, b, rng):
    """Spacetime factor from one parent; internal factors drawn from the *union* of both
    parents' internal factors (at most 2).

    Re-verification v2 (2026-11-28): v1 copied all internal factors from a single parent,
    so building blocks held by different parents (e.g. one with an so(3) factor, one with
    a G2 factor) could never be combined; all v1 seeds stalled at 5/6.
    """
    pool = list(dict.fromkeys(list(a[1:]) + list(b[1:])))  # dedupe, keep order
    rng.shuffle(pool)
    return (a[0],) + tuple(pool[:2])


def crossover_roleless(a, b, rng):
    """Phase 6c: no spacetime/internal roles - draw up to 3 factors from the union of both parents."""
    pool = list(dict.fromkeys(list(a) + list(b)))
    rng.shuffle(pool)
    return tuple(pool[:rng.choice([1, 2, 3])]) if len(pool) > 1 else tuple(pool)


def run_ea(seed=0, pop_size=24, generations=25, cache=None, log=print, state_path=None,
           fitness_fn=fitness, crossover_fn=crossover):
    """state_path: pickle of (gen, pop, rng state, history, best) written after every
    generation; if it exists the run resumes from it. fitness_fn / crossover_fn let Phase 6c
    swap in the non-circular score and the role-free crossover."""
    rng = random.Random(seed)
    cache = cache or FactorCache(seed=0)
    state_path = Path(state_path) if state_path else None
    if state_path and state_path.exists():
        with open(state_path, "rb") as fh:
            st = pickle.load(fh)
        start, pop, history, best = st["gen"], st["pop"], st["history"], st["best"]
        rng.setstate(st["rng"])
        log(f"  seed {seed}: resumed at generation {start}")
    else:
        start = 0
        pop = [(g,) for g, _ in CLAUDE_PROPOSALS]             # single-factor proposals only
        while len(pop) < pop_size:
            pop.append(tuple(random_gene(rng) for _ in range(rng.choice([1, 2, 3]))))
        history, best = [], (-np.inf, None)
    for gen in range(start, generations):
        scored = sorted(((evaluate(g, cache, fitness_fn)[0], g) for g in pop), key=lambda t: -t[0])
        if scored[0][0] > best[0]:
            best = scored[0]
        history.append(scored[0][0])
        log(f"  seed {seed} gen {gen:2d}  best {scored[0][0]:.4f}  {' x '.join(map(str, scored[0][1]))}")
        elite = [g for _, g in scored[:2]]

        def tournament():
            return max(rng.sample(scored, 3), key=lambda t: t[0])[1]

        nxt = list(elite)
        while len(nxt) < pop_size:
            child = crossover_fn(tournament(), tournament(), rng) if rng.random() < 0.3 else tournament()
            for _ in range(rng.choice([1, 1, 2])):
                child = mutate(child, rng)
            nxt.append(child)
        pop = nxt
        cache.save()
        if state_path:
            tmp = state_path.with_suffix(".tmp")
            with open(tmp, "wb") as fh:
                pickle.dump({"gen": gen + 1, "pop": pop, "rng": rng.getstate(),
                             "history": history, "best": best}, fh)
            tmp.replace(state_path)
    return best, history
