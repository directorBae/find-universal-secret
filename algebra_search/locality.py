"""Phase 8: locality-rule ensemble (docs/phase8_criteria.md).

L2: treat each minimal generator as an infinite-order step and keep only the
commutation relations the algebra itself satisfies (L_a L_b = +-L_b L_a, sign
ignored). The resulting space is the Cayley graph of a right-angled Artin group:
  * complete commutation graph  -> Z^m, polynomial growth of degree m;
  * any non-commuting pair      -> contains a free group, exponential growth,
                                    no finite dimension.
L3: rank (maximal commuting subalgebra) of the symmetry; L4: its dimension.
"""
from __future__ import annotations

from math import comb

import numpy as np

from .symmetry import lie_rank


def signless_commute(A, B, tol=1e-9):
    AB, BA = A @ B, B @ A
    return np.allclose(AB, BA, atol=tol) or np.allclose(AB, -BA, atol=tol)


def commutation_graph(gens):
    m = len(gens)
    G = np.zeros((m, m), dtype=bool)
    for a in range(m):
        for b in range(a + 1, m):
            G[a, b] = G[b, a] = signless_commute(gens[a], gens[b])
    return G


def independent(gens, tol=1e-9):
    """Drop generators equal (up to sign) to an earlier one."""
    out = []
    for g in gens:
        if not any(np.allclose(g, h, atol=tol) or np.allclose(g, -h, atol=tol) for h in out):
            out.append(g)
    return out


def zm_shell(m: int, r: int) -> int:
    """Number of points of Z^m at word distance exactly r (generators +-e_i)."""
    if r == 0:
        return 1
    return sum(2 ** k * comb(m, k) * comb(r - 1, k - 1) for k in range(1, min(m, r) + 1))


def l2_raag_dimension(gens, r_window=(50, 200)) -> dict:
    gens = independent(gens)
    m = len(gens)
    G = commutation_graph(gens)
    complete = bool(np.all(G | np.eye(m, dtype=bool)))
    if not complete:
        missing = [(a, b) for a in range(m) for b in range(a + 1, m) if not G[a, b]]
        return {"generators": m, "complete": False, "L2": None,
                "note": f"non-commuting pairs {missing[:5]}: free subgroup, exponential growth"}
    r = np.arange(r_window[0], r_window[1] + 1)
    S = np.array([float(zm_shell(m, int(x))) for x in r])
    slope = np.polyfit(np.log(r), np.log(S), 1)[0]
    return {"generators": m, "complete": True, "L2": float(1 + slope)}


def l3_rank(symmetry_blocks) -> int:
    return int(sum(lie_rank(T) for T in symmetry_blocks))


def l4_dimension(symmetry_blocks) -> int:
    return int(sum(len(T) for T in symmetry_blocks))
