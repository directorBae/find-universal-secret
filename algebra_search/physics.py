"""Phase 5: does the choice of number system have observable consequences?

P5a  Renou et al. (Nature 600, 625, 2021, arXiv:2101.10873) network game T:
     two sources (A-B1, B2-C), Bob: 4-outcome measurement on B1 B2,
     Alice x in {1,2,3}, Charlie z in {1..6}, outcomes +-1.
     T = sum_b T_b with (their Eq. 9)
       T_b = s2(S11+S12) + s1(S21-S22) + s2(S13+S14) - s1 s2(S33-S34)
             + s1(S25+S26) - s1 s2(S35-S36),   s_i = (-1)^{b_i},
       S^b_xz = <Psi| A_x (x) Pi_b (x) C_z |Psi>.
     Complex QM reaches 6 sqrt 2; real QM is bounded by 7.6605 (their NPA bound).
     We optimise qubit strategies over C and over R. Bob's measurement is optimised
     too, so the labelling of b -> (b1, b2) does not matter.

P5b  Smallest complex k x k matrices with {g_mu, g_nu} = 2 eta_mu_nu (blind search).
P5c  Dirac Hamiltonian from the found matrices: spectrum vs sqrt(p^2 + m^2).
"""
from __future__ import annotations

import numpy as np
import torch

CD = torch.complex128
RD = torch.float64

TERMS = [  # (x, z, sign-type, extra sign): sign-type 's2', 's1', 's12'
    (1, 1, "s2", 1), (1, 2, "s2", 1), (2, 1, "s1", 1), (2, 2, "s1", -1),
    (1, 3, "s2", 1), (1, 4, "s2", 1), (3, 3, "s12", -1), (3, 4, "s12", 1),
    (2, 5, "s1", 1), (2, 6, "s1", 1), (3, 5, "s12", -1), (3, 6, "s12", 1),
]

_X = torch.tensor([[0, 1], [1, 0]], dtype=CD)
_Y = torch.tensor([[0, -1j], [1j, 0]], dtype=CD)
_Z = torch.tensor([[1, 0], [0, -1]], dtype=CD)


def _unit(v):
    return v / v.norm()


def _observable(theta, real):
    """+-1 qubit observable n.sigma; real QM: n in the X-Z plane (real symmetric)."""
    if real:
        return torch.cos(theta[0]) * _Z + torch.sin(theta[0]) * _X
    n = _unit(theta)
    return n[0] * _X + n[1] * _Y + n[2] * _Z


def _bob_basis(K, real):
    if real:
        Akh = (K - K.T).to(CD)
    else:
        Akh = K - K.conj().T
    return torch.linalg.matrix_exp(Akh)  # orthogonal / unitary 4x4


def game_value(params, real):
    psi1, psi2, K, a, c = params
    if real:
        s1, s2 = _unit(psi1).to(CD), _unit(psi2).to(CD)
    else:
        s1, s2 = _unit(psi1), _unit(psi2)
    Psi = torch.kron(s1, s2)  # order A, B1, B2, C
    U = _bob_basis(K, real)
    A = [_observable(a[i], real) for i in range(3)]
    C = [_observable(c[i], real) for i in range(6)]
    I2 = torch.eye(2, dtype=CD)
    T = torch.zeros((), dtype=RD)
    for b in range(4):
        b1, b2 = b >> 1, b & 1
        sg = {"s1": (-1) ** b1, "s2": (-1) ** b2, "s12": (-1) ** (b1 + b2)}
        u = U[:, b]
        Pb = torch.outer(u, u.conj())
        for x, z, typ, extra in TERMS:
            Op = torch.kron(torch.kron(A[x - 1], Pb), C[z - 1])
            S = torch.real(Psi.conj() @ (Op @ Psi))
            T = T + sg[typ] * extra * S
    return T


def _init(real, gen):
    """All parameters are real tensors (complex ones as (re, im) pairs) so L-BFGS can be used."""
    r = lambda *s: torch.randn(*s, generator=gen, dtype=RD)
    if real:
        return [r(4), r(4), r(4, 4), r(3, 1), r(6, 1)]
    return [r(2, 4), r(2, 4), r(2, 4, 4), r(3, 3), r(6, 3)]


def _as_game_params(raw, real):
    if real:
        return raw
    psi1, psi2, K, a, c = raw
    z = lambda t: torch.complex(t[0], t[1])
    return [z(psi1), z(psi2), z(K), a, c]


def optimise_game(real: bool, restarts: int = 30, seed: int = 0):
    """Best value over restarts (L-BFGS). Note (re-verification log): Adam with lr 0.05
    stalled at 6.0 for complex strategies although the paper's explicit strategy gives
    6 sqrt 2 in this implementation; L-BFGS replaced it."""
    gen = torch.Generator().manual_seed(seed)
    best = -np.inf
    for _ in range(restarts):
        raw = [p.requires_grad_() for p in _init(real, gen)]
        opt = torch.optim.LBFGS(raw, max_iter=300, tolerance_grad=1e-12, tolerance_change=1e-15,
                                history_size=50, line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            L = -game_value(_as_game_params(raw, real), real)
            L.backward()
            return L

        for _ in range(3):
            opt.step(closure)
        with torch.no_grad():
            best = max(best, float(game_value(_as_game_params(raw, real), real)))
    return best


# ------------------------------------------------------------- P5b / P5c

def complex_realisable(p, q, k, restarts=12, seed=0):
    n = p + q
    eta = torch.diag(torch.tensor([1.0] * p + [-1.0] * q, dtype=RD)).to(CD)
    I = torch.eye(k, dtype=CD)
    gen = torch.Generator().manual_seed(seed * 100 + k)

    def residual(Gr, Gi):
        G = torch.complex(Gr, Gi)
        anti = torch.einsum("iab,jbc->ijac", G, G)
        anti = anti + anti.transpose(0, 1)
        return (torch.abs(anti - 2 * torch.einsum("ij,ac->ijac", eta, I)) ** 2).sum()

    best, bestG = np.inf, None
    for _ in range(restarts):
        Gr = torch.randn(n, k, k, generator=gen, dtype=RD).requires_grad_()
        Gi = torch.randn(n, k, k, generator=gen, dtype=RD).requires_grad_()
        opt = torch.optim.LBFGS([Gr, Gi], max_iter=500, tolerance_grad=1e-16, tolerance_change=1e-24,
                                history_size=50, line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            L = residual(Gr, Gi)
            L.backward()
            return L

        for _ in range(3):
            opt.step(closure)
        L = float(residual(Gr.detach(), Gi.detach()))
        if L < best:
            best, bestG = L, torch.complex(Gr.detach(), Gi.detach()).numpy()
        if best < 1e-20:
            return True, bestG
    return False, bestG


def min_complex_rep_dim(p, q, kmax=6):
    for k in range(1, kmax + 1):
        ok, G = complex_realisable(p, q, k)
        if ok:
            return k, G
    return None, None


def dirac_dispersion_error(G: np.ndarray, trials: int = 20, seed: int = 0) -> float:
    """G = (g0, g1, g2, g3) with g0^2 = +1, gi^2 = -1. H(p) = g0 (gi p_i + m)."""
    rng = np.random.default_rng(seed)
    k = G.shape[1]
    worst = 0.0
    for _ in range(trials):
        pv, m = rng.normal(size=3), abs(rng.normal())
        H = G[0] @ (np.einsum("i,iab->ab", pv, G[1:]) + m * np.eye(k))
        E = np.sort(np.linalg.eigvals(H).real)
        target = np.sqrt(pv @ pv + m * m)
        expected = np.array([-target] * (k // 2) + [target] * (k // 2))
        worst = max(worst, np.abs(E - expected).max(), np.abs(np.linalg.eigvals(H).imag).max())
    return float(worst)
