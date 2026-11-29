"""Phase 13: energy principle for locality (docs/phase13_criteria.md).

Degree-preserving double-edge swaps with Metropolis annealing on E = -#C4.
#C4 = 1/2 sum_{u<v} C(codeg(u,v), 2) is maintained incrementally through the codegree
of every pair touched by a swap.
"""
from __future__ import annotations

import random

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components, shortest_path

from .dimension import central_nodes, hausdorff_dim, spectral_dim


class SwapGraph:
    def __init__(self, edges, n, max_codeg=None):
        self.n = n
        self.adj = [set() for _ in range(n)]
        for u, v in edges:
            self.adj[u].add(v)
            self.adj[v].add(u)
        self.codeg = {}
        for w in range(n):
            nb = sorted(self.adj[w])
            for i in range(len(nb)):
                for j in range(i + 1, len(nb)):
                    k = (nb[i], nb[j])
                    self.codeg[k] = self.codeg.get(k, 0) + 1
        self.c4 = sum(c * (c - 1) // 2 for c in self.codeg.values()) // 2
        self.max_codeg = max_codeg

    def _bump(self, delta_store, a, b, d):
        if a == b:
            return
        k = (a, b) if a < b else (b, a)
        old = self.codeg.get(k, 0) + delta_store.get(k, 0)
        delta_store[k] = delta_store.get(k, 0) + d
        return old

    def _edge_change(self, x, y, sign, store):
        # adding/removing edge xy changes codeg(x, w) for w in N(y) and codeg(y, w) for w in N(x)
        for w in self.adj[y]:
            if w != x:
                self._bump(store, x, w, sign)
        for w in self.adj[x]:
            if w != y:
                self._bump(store, y, w, sign)

    def propose(self, a, b, c, d):
        """Swap edges (a,b),(c,d) -> (a,d),(c,b). Returns (delta_c4, store) or None if invalid."""
        if len({a, b, c, d}) < 4 or d in self.adj[a] or b in self.adj[c]:
            return None
        store = {}
        # remove (a,b), (c,d) then add (a,d), (c,b); apply sequentially on a working copy of adjacency
        self.adj[a].discard(b); self.adj[b].discard(a)
        self._edge_change(a, b, -1, store)
        self.adj[c].discard(d); self.adj[d].discard(c)
        self._edge_change(c, d, -1, store)
        self._edge_change(a, d, +1, store)
        self.adj[a].add(d); self.adj[d].add(a)
        self._edge_change(c, b, +1, store)
        self.adj[c].add(b); self.adj[b].add(c)
        delta = 0
        ok = True
        for k, dv in store.items():
            old = self.codeg.get(k, 0)
            new = old + dv
            delta += (new * (new - 1) // 2 - old * (old - 1) // 2)
            if self.max_codeg is not None and new > self.max_codeg:
                ok = False
        return delta // 2, store, ok

    def accept(self, store, delta):
        for k, dv in store.items():
            v = self.codeg.get(k, 0) + dv
            if v:
                self.codeg[k] = v
            else:
                self.codeg.pop(k, None)
        self.c4 += delta

    def revert(self, a, b, c, d):
        self.adj[a].discard(d); self.adj[d].discard(a)
        self.adj[c].discard(b); self.adj[b].discard(c)
        self.adj[a].add(b); self.adj[b].add(a)
        self.adj[c].add(d); self.adj[d].add(c)

    def edges(self):
        return [(u, v) for u in range(self.n) for v in self.adj[u] if u < v]


def anneal(g: SwapGraph, steps=400_000, beta0=0.1, beta1=10.0, seed=0, reward=True):
    rng = random.Random(seed)
    E = g.edges()
    for s in range(steps):
        if s % 2000 == 0:
            E = g.edges()
        beta = beta0 + (beta1 - beta0) * s / steps
        (a, b), (c, d) = rng.sample(E, 2)
        if b not in g.adj[a] or d not in g.adj[c]:
            continue                                   # stale sample from the cached edge list
        if rng.random() < 0.5:
            c, d = d, c
        res = g.propose(a, b, c, d)
        if res is None:
            continue
        delta, store, ok = res
        if not ok:
            g.revert(a, b, c, d)
            continue
        dE = -delta if reward else 0
        if dE <= 0 or rng.random() < np.exp(-beta * dE):
            g.accept(store, delta)
        else:
            g.revert(a, b, c, d)
    return g


def recount_c4(g: SwapGraph) -> int:
    A = to_sparse(g).toarray().astype(np.int64)
    C = A @ A
    np.fill_diagonal(C, 0)
    return int((C * (C - 1) // 2).sum() // 4)


def to_sparse(g: SwapGraph):
    e = g.edges()
    r = [u for u, v in e] + [v for u, v in e]
    c = [v for u, v in e] + [u for u, v in e]
    return sp.csr_matrix((np.ones(len(r)), (r, c)), shape=(g.n, g.n))


def measure(A: sp.csr_matrix) -> dict:
    ncomp, lab = connected_components(A, directed=False)
    sizes = np.bincount(lab)
    big = np.argmax(sizes)
    idx = np.where(lab == big)[0]
    B = A[idx][:, idx]
    D = shortest_path(B, unweighted=True, directed=False)
    diam = int(D.max())
    out = {"components": int(ncomp), "largest": int(len(idx)), "diameter": diam}
    if len(idx) < 500 or diam < 12:
        out["dimension"] = None
        out["note"] = "undefined (small or low-diameter component)"
        return out
    r1 = max(3, diam // 4)
    nodes = central_nodes(B, 10)
    dH = hausdorff_dim(B, (2, r1), nodes=nodes)
    dS = spectral_dim(B, (5, max(10, r1 * r1)), nodes=nodes)
    out.update({"H": dH, "S": dS, "dimension": (dH + dS) / 2})
    return out


def torus_edges(L, d=3):
    idx = np.arange(L ** d).reshape((L,) * d)
    E = set()
    for ax in range(d):
        nb = np.roll(idx, -1, axis=ax)
        for u, v in zip(idx.ravel(), nb.ravel()):
            E.add((min(u, v), max(u, v)))
    return sorted(E)


def random_regular_edges(n, k, seed=0):
    import networkx as nx
    return list(nx.random_regular_graph(k, n, seed=seed).edges())


def k66_union_edges(blocks):
    E = []
    for b in range(blocks):
        base = 12 * b
        E += [(base + i, base + 6 + j) for i in range(6) for j in range(6)]
    return E
