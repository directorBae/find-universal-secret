"""Phase 10: intrinsic integers that might fix the number of copies m (docs/phase10_criteria.md)."""
from __future__ import annotations

import itertools

import numpy as np

from .core import product


# --------------------------------------------------------------- M1 triality

def _so_basis(n):
    mats = []
    for a, b in itertools.combinations(range(n), 2):
        E = np.zeros((n, n))
        E[a, b], E[b, a] = 1, -1
        mats.append(E)
    return mats


def triality_algebra(C, tol=1e-9):
    """Basis of tri(K) = {(A,B,C) in so(K)^3 : A(xy) = B(x)y + xC(y)} as (d, 3, n, n)."""
    n = C.shape[0]
    so = _so_basis(n)
    E = np.eye(n)
    cols = []
    for slot in range(3):
        for G in so:
            v = np.zeros((n, n, n))
            for i in range(n):
                for j in range(n):
                    if slot == 0:
                        v[i, j] = G @ C[i, j]
                    elif slot == 1:
                        v[i, j] = -product(C, G @ E[i], E[j])
                    else:
                        v[i, j] = -product(C, E[i], G @ E[j])
            cols.append(v.ravel())
    if not cols:
        return np.zeros((0, 3, n, n))
    M = np.array(cols).T
    _, s, Vt = np.linalg.svd(M)
    s = np.concatenate([s, np.zeros(M.shape[1] - len(s))])
    null = Vt[s < tol * max(s.max(), 1)]
    k = len(so)
    out = []
    for vec in null:
        out.append([sum(vec[slot * k + g] * so[g] for g in range(k)) for slot in range(3)])
    return np.array(out) if out else np.zeros((0, 3, n, n))


def equivalent(rep1, rep2, trials=5, seed=0):
    """Is there an invertible T with T rep1(X) = rep2(X) T for all basis X?"""
    n = rep1.shape[1]
    I = np.eye(n)
    M = np.vstack([np.kron(a.T, I) - np.kron(I, b) for a, b in zip(rep1, rep2)]) if len(rep1) else np.zeros((1, n * n))
    _, s, Vt = np.linalg.svd(M)
    s = np.concatenate([s, np.zeros(n * n - len(s))])
    null = Vt[s < 1e-9 * max(s.max(), 1)]
    if len(null) == 0:
        return False
    rng = np.random.default_rng(seed)
    for _ in range(trials):
        T = (rng.normal(size=len(null)) @ null).reshape(n, n, order="F")
        if abs(np.linalg.det(T)) > 1e-8 * np.linalg.norm(T) ** n:
            return True
    return False


def triality_classes(C):
    tri = triality_algebra(C)
    reps = [tri[:, s] for s in range(3)]
    parent = list(range(3))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for a, b in itertools.combinations(range(3), 2):
        if equivalent(reps[a], reps[b]):
            parent[find(a)] = find(b)
    return {"dim_tri": len(tri), "classes": len({find(x) for x in range(3)})}


# ------------------------------------------------------- M3 spectral counting

def minimal_copies_for_spectral_locality(qubits_per_copy=5, m_max=10):
    for m in range(1, m_max + 1):
        n = qubits_per_copy * m
        if 9 * n * (n - 1) // 2 <= 2 ** n - 1:
            return m
    return None


# ----------------------------------------------------- M4 exceptional Jordan

def _conj(x):
    y = -x.copy()
    y[..., 0] = x[..., 0]
    return y


def herm_random(C, n, rng):
    d = C.shape[0]
    X = np.zeros((n, n, d))
    for i in range(n):
        X[i, i, 0] = rng.normal()
        for j in range(i + 1, n):
            X[i, j] = rng.normal(size=d)
            X[j, i] = _conj(X[i, j])
    return X


def mat_mul(C, X, Y):
    return np.einsum("ika,kjb,abc->ijc", X, Y, C)


def jordan(C, X, Y):
    return 0.5 * (mat_mul(C, X, Y) + mat_mul(C, Y, X))


def jordan_identity_residual(C, n, samples=10, seed=0):
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(samples):
        X, Y = herm_random(C, n, rng), herm_random(C, n, rng)
        X2 = jordan(C, X, X)
        lhs = jordan(C, jordan(C, X, Y), X2)
        rhs = jordan(C, X, jordan(C, Y, X2))
        worst = max(worst, np.linalg.norm(lhs - rhs) / max(np.linalg.norm(lhs), 1e-300))
    return worst


def max_jordan_size(C, n_max=5, tol=1e-10):
    best = 0
    for n in range(1, n_max + 1):
        if jordan_identity_residual(C, n) < tol:
            best = n
        else:
            break
    return best
