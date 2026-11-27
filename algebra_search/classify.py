"""Read off what the search found, without being told what to look for.

Given a raw structure tensor in an arbitrary (rotated, sign-flipped) basis,
measure basis-independent properties and test isomorphism with R, C, H, O.
"""
from __future__ import annotations

import numpy as np

from .core import left_mult_matrix, product, residuals

TOL = 1e-8


def imaginary_basis(C):
    """Orthonormal basis of the complement of the unit e_0."""
    n = C.shape[0]
    return [np.eye(n)[k] for k in range(1, n)]


def rotation_angle_deg(C, u):
    """Rotation angle of the linear map y -> u*y, read from its eigenvalues.

    If the map is a rotation its eigenvalues are e^{+-i theta}; we return
    theta in degrees. Basis independent, and not built in: an arbitrary
    algebra's left multiplication need not be a rotation at all.
    """
    ev = np.linalg.eigvals(left_mult_matrix(C, u))
    return float(np.degrees(np.max(np.abs(np.angle(ev)))))


def multiplication_is_rotation(C, trials=200, seed=0):
    """For random unit-norm a = cos t + sin t * v, is y -> a*y a rotation by t?

    This is the general form of "multiplying by i turns by 90 degrees":
    the angle of a relative to the unit equals the turning angle of a*.
    Returns the worst mismatch in degrees.
    """
    rng = np.random.default_rng(seed)
    n = C.shape[0]
    one = np.eye(n)[0]
    worst = 0.0
    for _ in range(trials):
        a = rng.normal(size=n)
        a /= np.linalg.norm(a)
        M = left_mult_matrix(C, a)
        if not np.allclose(M.T @ M, np.eye(n), atol=1e-7):
            return float("inf")
        t = np.degrees(np.arccos(np.clip(a @ one, -1, 1)))
        worst = max(worst, abs(rotation_angle_deg(C, a) - t))
    return worst


def profile(C):
    """Invariant description of an algebra found by search."""
    n = C.shape[0]
    laws = residuals(C)
    out = {"dim": n, **{k: v < TOL for k, v in laws.items()}}
    if n == 1:
        return out
    ims = imaginary_basis(C)
    squares = [product(C, u, u) for u in ims]
    one = np.eye(n)[0]
    out["every_imaginary_unit_squares_to_-1"] = all(np.allclose(s, -one, atol=1e-7) for s in squares)
    mats = [left_mult_matrix(C, u) for u in ims]
    out["left_mult_by_imaginary_unit_is_orthogonal"] = all(
        np.allclose(M.T @ M, np.eye(n), atol=1e-7) for M in mats)
    out["rotation_angle_deg"] = sorted({round(rotation_angle_deg(C, u), 6) for u in ims})
    out["order_of_rotation"] = _order(mats[0])
    out["max_angle_error_deg_for_random_unit_elements"] = multiplication_is_rotation(C)
    out["isomorphic_to"] = identify(C)
    return out


def _order(M, max_k=12):
    P = np.eye(len(M))
    for k in range(1, max_k + 1):
        P = P @ M
        if np.allclose(P, np.eye(len(M)), atol=1e-7):
            return k
    return None


def identify(C):
    """Test isomorphism by constructing an explicit map to the textbook algebra."""
    n = C.shape[0]
    if n == 1:
        return "R"
    if n == 2:
        u = np.array([0.0, 1.0])
        return "C" if np.allclose(product(C, u, u), [-1, 0], atol=1e-7) else "?"
    if n == 4:
        return "H" if _hamilton_triple(C) is not None else "?"
    if n == 8:
        r = residuals(C, ["alternative", "associative", "composition"])
        if r["composition"] < TOL and r["alternative"] < TOL and r["associative"] > 1e-3:
            return "O (8-dim composition algebra; unique up to iso by Hurwitz)"
    return "?"


def _hamilton_triple(C):
    """Find i, j, k = ij in the found algebra with i^2=j^2=k^2=ijk=-1."""
    n = C.shape[0]
    one = np.eye(n)[0]
    i = np.eye(n)[1]
    # j: any unit imaginary orthogonal to i
    j = np.eye(n)[2] - np.dot(np.eye(n)[2], i) * i
    j /= np.linalg.norm(j)
    k = product(C, i, j)
    checks = [product(C, i, i), product(C, j, j), product(C, k, k),
              product(C, product(C, i, j), k)]
    if all(np.allclose(c, -one, atol=1e-7) for c in checks) and abs(np.dot(k, one)) < 1e-7:
        return i, j, k
    return None
