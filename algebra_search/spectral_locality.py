"""Phase 9: does a spectrum select a local tensor structure? (docs/phase9_criteria.md)

Given only eigenvalues E, search U in U(2^n) so that U diag(E) U^dag is 2-local in
the Pauli basis of n qubits (Cotler-Penington-Ranard, arXiv:1702.06142, toy scale).
"""
from __future__ import annotations

import itertools

import numpy as np
import torch

CD, RD = torch.complex128, torch.float64
_P1 = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]


def pauli_basis(n):
    labels = list(itertools.product(range(4), repeat=n))
    mats = []
    for lab in labels:
        M = np.array([[1.0 + 0j]])
        for a in lab:
            M = np.kron(M, _P1[a])
        mats.append(M)
    support = [tuple(q for q, a in enumerate(lab) if a) for lab in labels]
    return np.array(mats), support


class LocalitySearch:
    def __init__(self, n):
        self.n, self.dim = n, 2 ** n
        P, self.support = pauli_basis(n)
        self.P = torch.as_tensor(P, dtype=CD)
        w = torch.tensor([len(s) for s in self.support])
        self.high = (w > 2).to(RD)
        self.nonid = (w >= 1).to(RD)

    def coefficients(self, H):
        return torch.real(torch.einsum("pij,ji->p", self.P, H)) / self.dim

    def loss_of(self, c):
        c2 = c ** 2
        return (c2 * self.high).sum() / (c2 * self.nonid).sum()

    def run(self, E, restarts=30, seed=0, iters=300, rounds=12):
        """Re-anchored search: U <- U0 exp(K - K^dag), K re-initialised at 0 each round.

        Re-verification 2026-11-28: a single global parametrisation U = exp(K - K^dag)
        from a random K stalled at loss ~7e-5 on the P1 control; re-anchoring keeps
        each L-BFGS problem well conditioned."""
        E = torch.as_tensor(np.asarray(E, dtype=float), dtype=RD)
        D = torch.diag(E.to(CD))
        gen = torch.Generator().manual_seed(seed)
        out = []
        for _ in range(restarts):
            Z = torch.complex(torch.randn(self.dim, self.dim, generator=gen, dtype=RD),
                              torch.randn(self.dim, self.dim, generator=gen, dtype=RD))
            U0, _ = torch.linalg.qr(Z)                     # Haar-like random start
            for _ in range(rounds):
                Kr = torch.zeros(self.dim, self.dim, dtype=RD, requires_grad=True)
                Ki = torch.zeros(self.dim, self.dim, dtype=RD, requires_grad=True)
                opt = torch.optim.LBFGS([Kr, Ki], max_iter=iters, tolerance_grad=1e-15,
                                        tolerance_change=1e-20, history_size=50, line_search_fn="strong_wolfe")

                def U_of():
                    K = torch.complex(Kr, Ki)
                    return U0 @ torch.linalg.matrix_exp(K - K.conj().T)

                def closure():
                    opt.zero_grad()
                    U = U_of()
                    L = self.loss_of(self.coefficients(U @ D @ U.conj().T))
                    L.backward()
                    return L

                opt.step(closure)
                with torch.no_grad():
                    U0 = U_of()
                    lval = float(self.loss_of(self.coefficients(U0 @ D @ U0.conj().T)))
                if lval < 1e-13:
                    break
            with torch.no_grad():
                c = self.coefficients(U0 @ D @ U0.conj().T)
                out.append((float(self.loss_of(c)), c.numpy().copy()))
        return out

    def couplings(self, c):
        W = np.zeros((self.n, self.n))
        for coef, s in zip(c, self.support):
            if len(s) == 2:
                W[s[0], s[1]] += coef ** 2
        W = np.sqrt(W + W.T)
        return W


def graph_signature(W, rel=1e-3):
    import networkx as nx
    n = W.shape[0]
    thr = rel * max(W.max(), 1e-300)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from((i, j) for i in range(n) for j in range(i + 1, n) if W[i, j] > thr)
    weights = np.sort(W[np.triu_indices(n, 1)])
    return nx.weisfeiler_lehman_graph_hash(G), weights, sorted(d for _, d in G.degree())


def analyse(search: LocalitySearch, results, success=1e-10, w_tol=1e-3):
    good = [(l, c) for l, c in results if l < success]
    best = min(l for l, _ in results)
    if not good:
        return {"exists": False, "best_loss": best, "unique": None}
    sigs = [graph_signature(search.couplings(c)) for _, c in good]
    classes = {s[0] for s in sigs}
    norm = [s[1] / max(np.linalg.norm(s[1]), 1e-300) for s in sigs]
    same_weights = all(np.allclose(norm[0], x, atol=w_tol) for x in norm[1:])
    unique = len(classes) == 1 and same_weights
    return {"exists": True, "best_loss": best, "n_success": len(good), "n_graph_classes": len(classes),
            "degree_sequences": sorted({tuple(s[2]) for s in sigs}), "same_weight_multiset": bool(same_weights),
            "unique": bool(unique)}


# ----------------------------------------------------------------- inputs

def random_chain_hamiltonian(n, seed=0):
    rng = np.random.default_rng(seed)
    P, support = pauli_basis(n)
    H = np.zeros((2 ** n, 2 ** n), dtype=complex)
    for M, s in zip(P, support):
        if len(s) == 1 or (len(s) == 2 and s[1] == s[0] + 1):
            H += rng.normal() * M
    return H


def normalise_spectrum(E):
    E = np.sort(np.real(E))
    E = E - E.mean()
    return E / np.linalg.norm(E)


def complexify(J, ops):
    """Matrices of real operators commuting with J (J^2 = -1) on the complex space (+i eigenspace of J)."""
    w, V = np.linalg.eig(J)
    Vp = V[:, np.isclose(w, 1j, atol=1e-8)]
    Q, _ = np.linalg.qr(Vp)
    return [Q.conj().T @ X @ Q for X in ops]


# -------------------------------------------- uniqueness by counting / Jacobian

def counting_free_dimension(n, n_distinct):
    """Lower bound on the dimension of the isospectral 2-local family modulo local unitaries."""
    return 9 * n * (n - 1) // 2 - (n_distinct - 1)


def jacobian_free_dimension(search: LocalitySearch, c, tol=1e-8):
    """At a 2-local solution with coefficients c: local dimension of the isospectral family
    beyond local unitaries = (#2-local params) - rank(d lambda / d theta) - 3n.
    Valid for non-degenerate spectra (first-order eigenvalue perturbation)."""
    idx = [k for k, s in enumerate(search.support) if 1 <= len(s) <= 2]
    P = search.P.numpy()
    H = sum(c[k] * P[k] for k in idx)
    w, V = np.linalg.eigh(H)
    if np.min(np.diff(w)) < 1e-6:
        return None  # degenerate: use the counting bound
    J = np.array([[np.real(V[:, j].conj() @ P[k] @ V[:, j]) for k in idx] for j in range(len(w))])
    r = np.linalg.matrix_rank(J, tol=tol * np.abs(J).max())
    return len(idx) - r - 3 * search.n


def n_distinct(E, tol=1e-8):
    E = np.sort(np.asarray(E))
    return int(1 + np.sum(np.diff(E) > tol * max(np.abs(E).max(), 1)))
