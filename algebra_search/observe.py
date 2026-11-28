"""Phase 6 observation dictionary: algebra -> physical quantities (docs/phase6_criteria.md).

All quantities are basis-free: the 'scalar part' is the trace functional
t(x) = tr(L_x)/n (t(1) = 1), conjugation is x* = 2 t(x) 1 - x.
"""
from __future__ import annotations

import numpy as np

from .core import left_mult_matrix, product
from .spacetime import f3_graviton_polarisations
from .symmetry import derivations, killing_form, lie_rank

TOL = 1e-7


def trace_functional(C):
    n = C.shape[0]
    return np.array([np.trace(left_mult_matrix(C, e)) / n for e in np.eye(n)])


def unit_vector(C):
    """The unit element (for tensors from unital_tensor / references it is e_0; verify)."""
    n = C.shape[0]
    one = np.eye(n)[0]
    ok = all(np.allclose(product(C, one, e), e, atol=1e-8) and np.allclose(product(C, e, one), e, atol=1e-8)
             for e in np.eye(n))
    if not ok:
        raise ValueError("e_0 is not a two-sided unit")
    return one


def conj(C, x):
    return 2 * (trace_functional(C) @ x) * unit_vector(C) - x


# ------------------------------------------------------------ OBS-1, 2, 3

def herm2_signature(C):
    """Signature of det on Herm(2, S) = {[[a, x], [x*, b]]}: det = ab - x x*.

    Returns (n_plus, n_minus) or None if x x* is not a scalar for all x.
    """
    n = C.shape[0]
    t, one = trace_functional(C), unit_vector(C)
    G = np.zeros((n, n))
    for i, ei in enumerate(np.eye(n)):
        for j, ej in enumerate(np.eye(n)):
            s = product(C, ei, conj(C, ej)) + product(C, ej, conj(C, ei))
            if not np.allclose(s, (t @ s) * one, atol=TOL):
                return None
            G[i, j] = (t @ s) / 2
    M = np.zeros((n + 2, n + 2))
    M[0, 1] = M[1, 0] = 0.5
    M[2:, 2:] = -G
    w = np.linalg.eigvalsh(M)
    scale = max(abs(w).max(), 1e-300)
    if np.any(abs(w) < 1e-9 * scale):
        return None  # degenerate metric
    return int((w > 0).sum()), int((w < 0).sum())


# ------------------------------------------------------------------ OBS-4

def has_complex_centre(C, trials=20, seed=0):
    """Is there z in the nuclear centre (commutes and associates with everything) with z^2 = -1?"""
    n = C.shape[0]
    if n < 2:
        return False
    A = np.einsum("ijk,klm->ijlm", C, C) - np.einsum("jlk,ikm->ijlm", C, C)
    rows = [(C[:, i, :] - C[i, :, :]).T for i in range(n)]                       # [z, e_i]
    rows += [A[:, i, j, :].T for i in range(n) for j in range(n)]                 # A(z, e_i, e_j)
    rows += [A[i, :, j, :].T for i in range(n) for j in range(n)]                 # A(e_i, z, e_j)
    rows += [A[i, j, :, :].T for i in range(n) for j in range(n)]                 # A(e_i, e_j, z)
    M = np.vstack(rows)
    G = M.T @ M
    w, V = np.linalg.eigh(G)
    Z = V[:, np.sqrt(np.clip(w, 0, None)) < 1e-6 * max(np.sqrt(max(w.max(), 0)), 1)].T
    one, t = unit_vector(C), trace_functional(C)
    Zp = [z - (t @ z) * one for z in Z]
    Zp = [z for z in Zp if np.linalg.norm(z) > 1e-6]
    if not Zp:
        return False
    rng = np.random.default_rng(seed)
    for _ in range(trials):
        z = sum(c * v for c, v in zip(rng.normal(size=len(Zp)), Zp))
        z2 = product(C, z, z)
        B = np.stack([one, z], axis=1)
        coef, res, *_ = np.linalg.lstsq(B, z2, rcond=None)
        if np.allclose(B @ coef, z2, atol=1e-7) and coef[1] ** 2 + 4 * coef[0] < -1e-9:
            return True
    return False


# --------------------------------------------------------------- OBS-5, 6

def _lie_props(mats):
    k = len(mats)
    if k == 0:
        return {"dim": 0}
    K = killing_form(mats)
    w = np.linalg.eigvalsh((K + K.T) / 2)
    scale = max(abs(w).max(), 1e-300)
    return {"dim": k, "compact_semisimple": bool(np.all(w < -1e-9 * scale)), "rank": lie_rank(mats)}


def der_props(C):
    basis, amb = derivations(C)
    p = _lie_props(basis)
    p["ambiguous"] = bool(amb)
    return p, basis


def has_su2(C, der=None):
    p, _ = der or der_props(C)
    return p["dim"] == 3 and p.get("compact_semisimple", False)


def has_su3(C, der=None, trials=6, seed=0):
    """Stabiliser of an imaginary unit inside Der(C) is 8-dim, compact semisimple, rank 2."""
    p, basis = der or der_props(C)
    if p["dim"] < 8:
        return False
    n = C.shape[0]
    t = trace_functional(C)
    _, _, Vt = np.linalg.svd(t[None, :])
    imag = Vt[1:]
    rng = np.random.default_rng(seed)
    for _ in range(trials):
        u = rng.normal(size=len(imag)) @ imag
        Du = np.stack([D @ u for D in basis], axis=1)  # (n, k)
        _, s, Vt2 = np.linalg.svd(Du)
        s = np.concatenate([s, np.zeros(len(basis) - len(s))]) if len(s) < len(basis) else s
        null = Vt2[s < 1e-8 * max(s.max(), 1)]
        stab = np.einsum("ck,kab->cab", null, basis)
        q = _lie_props(stab)
        if q["dim"] == 8 and q.get("compact_semisimple") and q.get("rank") == 2:
            return True
    return False


# ------------------------------------------------------------ the dictionary

def factor_features(C):
    der = der_props(C)
    return {
        "dim": C.shape[0],
        "herm2_signature": herm2_signature(C),
        "complex_centre": has_complex_centre(C),
        "su3": has_su3(C, der),
        "su2": has_su2(C, der),
        "der_dim": der[0]["dim"],
    }


def observables(features: list[dict]) -> dict:
    """features[0] = spacetime factor S, features[1:] = internal factors."""
    S, internal = features[0], features[1:]
    D = S["dim"] + 2
    obs = {
        "OBS-1_3+1_lorentzian": S["herm2_signature"] in ((1, 3), (3, 1)),
        "OBS-2_weyl_spinor_4": 2 * S["dim"] == 4,
        "OBS-3_two_polarisations": (D - 2 == 2) and f3_graviton_polarisations(D) == 2,
        "OBS-4_complex_QM": any(f["complex_centre"] for f in features),
        "OBS-5_su3": any(f["su3"] for f in internal),
        "OBS-6_su2": any(f["su2"] for f in internal),
    }
    return obs


def fitness(features: list[dict]) -> float:
    total_dim = int(np.prod([f["dim"] for f in features]))
    return sum(observables(features).values()) - 0.001 * total_dim / 64


# ------------------------------------------------- Phase 6c: non-circular score
# Only observations whose statement and proof do not define the universe as 4D
# (docs/phase6c_criteria.md). These functions must not touch herm2_signature,
# spinor counts, polarisation counts or any spacetime role.

def noncircular_observables(features: list[dict]) -> dict:
    return {
        "N1_complex_QM": any(f["complex_centre"] for f in features),
        "N2_su3": any(f["su3"] for f in features),
        "N3_su2": any(f["su2"] for f in features),
    }


def noncircular_fitness(features: list[dict]) -> float:
    total_dim = int(np.prod([f["dim"] for f in features]))
    return sum(noncircular_observables(features).values()) - 0.001 * total_dim / 64
