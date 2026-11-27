"""Phase 4: signature -> rotations vs boosts -> Lorentz algebra -> '3+1' filters.

Everything is computed from the Clifford tensor or from the metric /
differential equation; closed-form answers appear only in tests.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy.integrate import solve_ivp

from .clifford import _blades, clifford_tensor
from .core import left_mult_matrix, product
from .symmetry import killing_form


def _basis(p, q):
    n = p + q
    blades = sorted(_blades(n), key=lambda b: (len(b), b))
    return blades, {b: k for k, b in enumerate(blades)}


def bivector_census(p: int, q: int) -> dict:
    """Square every basis bivector e_i e_j inside the algebra and count the signs."""
    C = clifford_tensor(p, q)
    blades, idx = _basis(p, q)
    N = len(blades)
    counts = {"rotation": 0, "boost": 0, "other": 0}
    for b in blades:
        if len(b) != 2:
            continue
        v = np.zeros(N)
        v[idx[b]] = 1
        sq = product(C, v, v)
        if np.allclose(sq[1:], 0) and np.isclose(sq[0], -1):
            counts["rotation"] += 1
        elif np.allclose(sq[1:], 0) and np.isclose(sq[0], 1):
            counts["boost"] += 1
        else:
            counts["other"] += 1
    return counts


def bivector_action(p: int, q: int):
    """Matrices of v -> [B, v] on the grade-1 subspace, one per basis bivector."""
    C = clifford_tensor(p, q)
    blades, idx = _basis(p, q)
    N, n = len(blades), p + q
    vec = [idx[(i,)] for i in range(n)]
    mats = []
    for b in blades:
        if len(b) != 2:
            continue
        B = np.zeros(N)
        B[idx[b]] = 1
        M = np.zeros((n, n))
        for j, vj in enumerate(vec):
            e = np.zeros(N)
            e[vj] = 1
            comm = product(C, B, e) - product(C, e, B)
            others = np.delete(comm, vec)
            assert np.allclose(others, 0), "[B, v] left the vector subspace"
            M[:, j] = comm[vec]
        mats.append(M)
    return np.array(mats)


def lorentz_readout(p: int, q: int) -> dict:
    mats = bivector_action(p, q)
    n = p + q
    eta = np.diag([1.0] * p + [-1.0] * q)
    k = len(mats)
    flat = mats.reshape(k, -1).T
    proj = flat @ np.linalg.pinv(flat)  # projector onto span of the bivector matrices

    def in_span(X):
        return np.allclose(proj @ X.ravel(), X.ravel(), atol=1e-10)

    closed = all(in_span(a @ b - b @ a) for a in mats for b in mats)
    preserves = all(np.allclose(M.T @ eta + eta @ M, 0) for M in mats)
    w = np.linalg.eigvalsh(killing_form(mats))
    tol = 1e-9 * max(abs(w).max(), 1)
    return {"dim": k, "closed": bool(closed), "preserves_eta": bool(preserves),
            "killing_neg": int((w < -tol).sum()), "killing_pos": int((w > tol).sum())}


def rotor_check(p: int = 1, q: int = 3, trials: int = 10, seed: int = 0) -> dict:
    """R = exp(B/2) computed inside the algebra; check v -> R v R^-1 is a Lorentz map."""
    C = clifford_tensor(p, q)
    blades, idx = _basis(p, q)
    N, n = len(blades), p + q
    vec = [idx[(i,)] for i in range(n)]
    biv = [idx[b] for b in blades if len(b) == 2]
    eta = np.diag([1.0] * p + [-1.0] * q)
    rng = np.random.default_rng(seed)
    one = np.zeros(N)
    one[0] = 1
    worst = 0.0
    for _ in range(trials):
        B = np.zeros(N)
        B[biv] = rng.normal(size=len(biv)) * 0.7
        LB = left_mult_matrix(C, B / 2)
        R = _expm(LB) @ one                      # exp(B/2) as an algebra element
        R_inv = np.linalg.solve(left_mult_matrix(C, R), one)
        maps = []
        for sign in (1, -1):
            Rs, Rs_inv = sign * R, sign * R_inv
            M = np.zeros((n, n))
            for j, vj in enumerate(vec):
                e = np.zeros(N)
                e[vj] = 1
                img = product(C, product(C, Rs, e), Rs_inv)
                worst = max(worst, np.abs(np.delete(img, vec)).max())
                M[:, j] = img[vec]
            maps.append(M)
        M = maps[0]
        worst = max(worst, np.abs(M.T @ eta @ M - eta).max(), abs(np.linalg.det(M) - 1),
                    np.abs(maps[0] - maps[1]).max())
    return {"max_error": float(worst)}


def _expm(A, terms=60):
    out, term = np.eye(len(A)), np.eye(len(A))
    for k in range(1, terms):
        term = term @ A / k
        out = out + term
    return out


# ----------------------------------------------------------------- filters

def f1_hyperbolic(n_plus: int, n_minus: int, trials: int = 2000, seed: int = 0):
    """Is there a direction tau whose orthogonal complement is definite with the opposite sign?

    Searched over random directions of the metric (no signature formula); returns
    (passes, n_space) where n_space = dimension of that definite complement.
    """
    n = n_plus + n_minus
    eta = np.diag([1.0] * n_plus + [-1.0] * n_minus)
    rng = np.random.default_rng(seed)
    cands = list(np.eye(n)) + list(rng.normal(size=(trials, n)))
    for tau in cands:
        Qt = tau @ eta @ tau
        if abs(Qt) < 1e-9:
            continue
        # basis of eta-orthogonal complement
        w = eta @ tau
        _, _, Vt = np.linalg.svd(w[None, :])
        V = Vt[1:]
        G = V @ eta @ V.T
        ev = np.linalg.eigvalsh((G + G.T) / 2) if len(V) else np.array([])
        if len(ev) and np.all(np.sign(ev) == -np.sign(Qt)) and np.all(abs(ev) > 1e-9):
            return True, n - 1
    return False, None


def f2_stable_orbits(n_space: int) -> bool:
    """Integrate the radial Laplace equation phi'' = -(n-1)/r phi' to get the force f = |phi'|,
    then test the circular-orbit stability condition d ln f / d ln r > -3 at r = 2."""
    sol = solve_ivp(lambda r, y: [y[1], -(n_space - 1) / r * y[1]], (1.0, 4.0), [0.0, -1.0],
                    dense_output=True, rtol=1e-11, atol=1e-13)
    r = np.array([1.9, 2.1])
    f = np.abs(sol.sol(r)[1])
    slope = np.log(f[1] / f[0]) / np.log(r[1] / r[0])
    return bool(slope > -3)


def f3_graviton_polarisations(D: int) -> int:
    """Physical polarisations of a massless symmetric 2-tensor in D dims, by linear algebra:
    symmetric tensors on the (D-2)-dim transverse space, minus the trace constraint."""
    t = D - 2
    if t <= 0:
        return 0
    basis = []
    for i, j in itertools.combinations_with_replacement(range(t), 2):
        h = np.zeros((t, t))
        h[i, j] = h[j, i] = 1
        basis.append(h.ravel())
    B = np.array(basis).T                        # columns span symmetric tensors
    trace = np.eye(t).ravel()[None, :] @ B       # trace constraint as a linear map
    rank = np.linalg.matrix_rank(trace)
    return B.shape[1] - rank


def three_plus_one_filter(max_D: int = 6):
    rows = []
    for D in range(1, max_D + 1):
        for n_minus in range(0, D + 1):
            n_plus = D - n_minus
            f1, n_space = f1_hyperbolic(n_plus, n_minus)
            f2 = f2_stable_orbits(n_space) if f1 else False
            f3 = f3_graviton_polarisations(D) > 0
            rows.append({"n_plus": n_plus, "n_minus": n_minus, "F1": f1, "n_space": n_space,
                         "F2": f2, "F3": f3, "all": f1 and f2 and f3})
    return rows
