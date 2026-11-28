"""Phase 7: non-circular dimension readouts (docs/phase7_criteria.md).

R1 spectral (fuzzy space): top Casimir component of Sym^k(V), fuzzy Laplacian
   -sum [T,[T,X]] on its matrix algebra, Weyl + heat-trace dimension.
R2 orbit: rank of {T_a v} for a generic v of the natural representation.
R3 entanglement: free-fermion ground state on the generator-multiplication graph,
   mutual-information kNN graph with shuffled labels, Hausdorff + spectral dimension.
No step uses a spacetime dimension, a spinor count, or a 4D-derived dictionary.
"""
from __future__ import annotations

import itertools
from math import lgamma

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import shortest_path

from .benchmarks import knn_graph, mutual_information
from .dimension import central_nodes, hausdorff_dim, heat_trace_dim, spectral_dim, weyl_dim
from .symmetry import derivations, killing_form

N_MAX, SYM_MAX, K_MAX = 60, 5000, 100  # K_MAX only binds for abelian factors (N stays 2)


# ------------------------------------------------------------- generators

def killing_orthonormal(mats):
    """Rescale a basis of a compact Lie algebra so that -Killing = identity."""
    K = killing_form(mats)
    w, U = np.linalg.eigh(-(K + K.T) / 2)
    if np.any(w <= 1e-12):
        raise ValueError("not compact semisimple")
    return np.einsum("ab,bij->aij", (U / np.sqrt(w)).T, mats)


def u1_generators(Cc):
    """Multiplication by the complex unit of C (trace-zero unit element) on C itself."""
    i = np.array([0.0, 1.0])
    return np.einsum("i,ijk->kj", i, Cc)[None]          # (1, 2, 2)


def su2_generators(Ch):
    return killing_orthonormal(derivations(Ch)[0])      # (3, 4, 4)


def stabiliser(basis, u):
    Du = np.stack([D @ u for D in basis], axis=1)
    _, s, Vt = np.linalg.svd(Du)
    s = np.concatenate([s, np.zeros(len(basis) - len(s))])
    return np.einsum("ck,kab->cab", Vt[s < 1e-8 * s.max()], basis)


def su3_generators(Co, u_index=1):
    der = derivations(Co)[0]
    u = np.eye(Co.shape[0])[u_index]
    return killing_orthonormal(stabiliser(der, u))       # (8, 8, 8)


def g2_generators(Co):
    return killing_orthonormal(derivations(Co)[0])       # (14, 8, 8)


# --------------------------------------------------------- R1: spectral

def _monomials(n, k):
    return [a for a in itertools.product(range(k + 1), repeat=n) if sum(a) == k] if n <= 3 else \
        [tuple(np.bincount(c, minlength=n)) for c in itertools.combinations_with_replacement(range(n), k)]


def sym_power(T, k, sparse=False):
    """Generators on Sym^k(V) in the Bombieri-orthonormal basis (antisymmetric if T is)."""
    m, n, _ = T.shape
    mons = _monomials(n, k)
    idx = {a: i for i, a in enumerate(mons)}
    logfact = np.array([sum(lgamma(x + 1) for x in a) for a in mons])
    rows, cols, vals = [[] for _ in range(m)], [[] for _ in range(m)], [[] for _ in range(m)]
    for col, a in enumerate(mons):
        for i in range(n):
            if a[i] == 0:
                continue
            for j in range(n):
                coef = a[i] * T[:, j, i]
                if not np.any(coef):
                    continue
                b = list(a)
                b[i] -= 1
                b[j] += 1
                row = idx[tuple(b)]
                sc = np.exp(0.5 * (logfact[row] - logfact[col]))   # sqrt(beta!/alpha!)
                for g in range(m):
                    if coef[g] != 0:
                        rows[g].append(row); cols[g].append(col); vals[g].append(coef[g] * sc)
    M = len(mons)
    mats = [sp.csr_matrix((vals[g], (rows[g], cols[g])), shape=(M, M)) for g in range(m)]
    return mats if sparse else np.array([x.toarray() for x in mats])


def _top_space(T, k, cap=N_MAX + 1):
    """Irreducible top component of Sym^k(V).

    One top Casimir eigenvector q (Lanczos, k=1), then closure of span{q} under the
    generators. (Re-verification 2026-11-28: asking Lanczos for the whole degenerate top
    eigenspace returned an incomplete, non-invariant subspace - N = 31 instead of 59 for
    spin 29 - and control K1 failed.) Returns (mats, Q, saturated)."""
    from scipy.sparse.linalg import eigsh
    mats = sym_power(T, k, sparse=True)
    Cas = -sum(x @ x for x in mats)
    Cas = (Cas + Cas.T) / 2
    M = Cas.shape[0]

    def dense_top():
        w, U = np.linalg.eigh(Cas.toarray())
        return w[-1], U[:, -1]

    if M <= 3:
        lam, q = dense_top()
    else:
        # deterministic start vector (re-verification: a random ARPACK start occasionally
        # converged to a non-top eigenvector, whose closure mixed several irreps)
        v0 = np.random.default_rng(12345).normal(size=M)
        w, U = eigsh(Cas, k=1, which="LA", tol=1e-12, v0=v0)
        lam, q = w[0], U[:, 0]
        lam_max_bound = abs(Cas).sum(axis=1).max()  # Gershgorin, only a sanity bound
        if np.linalg.norm(Cas @ q - lam * q) > 1e-8 * max(abs(lam), 1) or lam > lam_max_bound + 1e-9:
            lam, q = dense_top()
    Q = q[:, None] / np.linalg.norm(q)
    frontier = Q
    while frontier.shape[1]:
        cand = np.hstack([x @ frontier for x in mats])
        cand -= Q @ (Q.T @ cand)
        cand -= Q @ (Q.T @ cand)                              # re-orthogonalise
        U, sv, _ = np.linalg.svd(cand, full_matrices=False)
        new = U[:, sv > 1e-8 * max(sv.max() if len(sv) else 0, 1)]
        Q = np.hstack([Q, new])
        frontier = new
        if Q.shape[1] > cap:
            return mats, Q, True
    leak = max(np.linalg.norm(x @ Q - Q @ (Q.T @ (x @ Q))) for x in mats)
    assert leak < 1e-8, f"top component not invariant (leak {leak:.2e})"
    CQ = Q.T @ (Cas @ Q)  # irreducible top component <=> Casimir is the scalar lam on it
    if not np.allclose(CQ, lam * np.eye(Q.shape[1]), atol=1e-7 * max(abs(lam), 1)):
        if M <= SYM_MAX:
            lam2, q2 = dense_top()
            if not np.isclose(lam2, lam):
                return _closure(mats, Cas, lam2, q2, cap)
        raise AssertionError("top component is not a single Casimir eigenspace")
    return mats, Q, False


def _closure(mats, Cas, lam, q, cap):
    Q = q[:, None] / np.linalg.norm(q)
    frontier = Q
    while frontier.shape[1]:
        cand = np.hstack([x @ frontier for x in mats])
        cand -= Q @ (Q.T @ cand)
        cand -= Q @ (Q.T @ cand)
        U, sv, _ = np.linalg.svd(cand, full_matrices=False)
        new = U[:, sv > 1e-8 * max(sv.max() if len(sv) else 0, 1)]
        Q = np.hstack([Q, new])
        frontier = new
        if Q.shape[1] > cap:
            return mats, Q, True
    return mats, Q, False


def top_component(T, k):
    mats, Q, _ = _top_space(T, k)
    return np.array([Q.T @ (x @ Q) for x in mats])        # restricted generators (m, N, N)


def choose_k(T):
    """Largest k with top-component dimension <= N_MAX and Sym^k dim <= SYM_MAX."""
    n = T.shape[1]
    best = None
    for k in range(1, K_MAX + 1):
        if len(_monomials(n, k)) > SYM_MAX:
            break
        _, Q, saturated = _top_space(T, k)
        if saturated or Q.shape[1] > N_MAX:
            break
        best = k
    return best


def fuzzy_spectrum(t):
    N = t.shape[1]
    I = np.eye(N)
    D = np.zeros((N * N, N * N))
    for a in t:
        ad = np.kron(I, a) + np.kron(a, I)
        D -= ad @ ad
    return np.sort(np.linalg.eigvalsh((D + D.T) / 2))


def r1_spectral(T) -> dict:
    k = choose_k(T)
    t = top_component(T, k)
    N = t.shape[1]
    if N <= 2:
        return {"k": k, "N": N, "R1": 0.0, "note": "abelian/1-dim irrep: projective orbit is a point"}
    w = fuzzy_spectrum(t)
    nz = w[w > 1e-9 * w.max()]
    lo, hi = nz[N // 2], nz[min(N * N // 4, len(nz) - 1)]
    dW = weyl_dim(nz, (N // 2, min(N * N // 4, len(nz))))
    dK = heat_trace_dim(nz, (3 / hi, 0.3 / lo))
    return {"k": k, "N": N, "weyl": dW, "heat": dK, "R1": (dW + dK) / 2}


# ------------------------------------------------------------ R2: orbit

def r2_orbit(T, seed=0) -> int:
    v = np.random.default_rng(seed).normal(size=T.shape[1])
    M = np.stack([a @ v for a in T], axis=1)
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > 1e-8 * max(s.max(), 1e-300)).sum())


def tensor_generators(blocks):
    """Generators of g1 + g2 + ... acting on V1 (x) V2 (x) ...  (blocks: list of (m_i, n_i, n_i))."""
    dims = [b.shape[1] for b in blocks]
    out = []
    for i, b in enumerate(blocks):
        for a in b:
            mats = [np.eye(d) for d in dims]
            mats[i] = a
            M = mats[0]
            for x in mats[1:]:
                M = np.kron(M, x)
            out.append(M)
    return np.array(out)


# ------------------------------------------------------- R3: entanglement

def generator_graph(gen_mats) -> sp.csr_matrix:
    """Undirected graph on basis elements: i ~ j if some generator maps e_i to a multiple of e_j."""
    n = gen_mats[0].shape[0]
    A = np.zeros((n, n))
    for L in gen_mats:
        A += (np.abs(L) > 1e-9).astype(float).T
    A = ((A + A.T) > 0).astype(float)
    np.fill_diagonal(A, 0)
    return sp.csr_matrix(A)


def _bipartite_sign(A):
    n = A.shape[0]
    col = -np.ones(n, dtype=int)
    for s in range(n):
        if col[s] >= 0:
            continue
        col[s], stack = 0, [s]
        while stack:
            x = stack.pop()
            for y in A[x].indices:
                if col[y] < 0:
                    col[y] = 1 - col[x]
                    stack.append(y)
                elif col[y] == col[x]:
                    return None
    return 1 - 2 * col


def r3_entanglement(G: sp.csr_matrix, seed=0, m=1.0) -> dict:
    n = G.shape[0]
    diam = int(np.nanmax(np.where(np.isinf(D := shortest_path(G, unweighted=True, directed=False)), np.nan, D)))
    if n < 500 or diam < 12:
        return {"nodes": n, "diameter": diam, "R3": None, "note": "undefined (finite graph)"}
    sign = _bipartite_sign(G)
    H = -G.toarray() + (np.diag(m * sign) if sign is not None else 0)
    E, V = np.linalg.eigh(H)
    occ = V[:, E < 0]
    Cm = occ @ occ.T
    perm = np.random.default_rng(seed).permutation(n)
    Cm = Cm[np.ix_(perm, perm)]                       # labels shuffled
    K = knn_graph(mutual_information(Cm), k=4)
    dK = shortest_path(K, unweighted=True, directed=False)
    dK = int(np.nanmax(np.where(np.isinf(dK), np.nan, dK)))
    r1 = max(3, dK // 4)
    nodes = central_nodes(K, 10)
    dH = hausdorff_dim(K, (2, r1), nodes=nodes)
    dS = spectral_dim(K, (5, max(10, r1 * r1)), nodes=nodes)
    return {"nodes": n, "diameter": diam, "mi_graph_diameter": dK, "H": dH, "S": dS, "R3": (dH + dS) / 2}


def group_algebra_generators(shape):
    """Left multiplication by the unit vectors e_1, e_2, ... in the group algebra R[Z_L1 x Z_L2 ...]."""
    sites = list(itertools.product(*[range(L) for L in shape]))
    idx = {s: i for i, s in enumerate(sites)}
    gens = []
    for ax in range(len(shape)):
        L = np.zeros((len(sites), len(sites)))
        for s in sites:
            t = list(s)
            t[ax] = (t[ax] + 1) % shape[ax]
            L[idx[tuple(t)], idx[s]] = 1
        gens.append(L)
    return gens
