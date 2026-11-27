"""Exact (SymPy) classification of every 2-dimensional unital real algebra.

Start from nothing but a unit 1 and one more basis element e with
    e*e = a + b e        (a, b arbitrary real numbers)
and ask what the algebra can be. The answer splits on D = b^2 + 4a:

    D < 0  ->  complex numbers   (u^2 = -1, unit circle, rotations)
    D = 0  ->  dual numbers      (u^2 =  0, shears / Galilean boosts)
    D > 0  ->  split-complex     (u^2 = +1, hyperbola, Lorentz boosts)

so "i with i^2 = -1" is not postulated: it is the only option once we also
ask for no zero divisors. The split-complex case is worth noting for later
phases: its unit "circle" x^2 - y^2 = 1 is exactly 1+1-dim Minkowski space.
"""
from __future__ import annotations

import sympy as sp

a, b = sp.symbols("a b", real=True)
x0, x1, y0, y1 = sp.symbols("x0 x1 y0 y1", real=True)


def mul(p, q, sq=(a, b)):
    """(p0 + p1 e)(q0 + q1 e) with e^2 = sq[0] + sq[1] e."""
    A, B = sq
    c0 = p[0] * q[0] + p[1] * q[1] * A
    c1 = p[0] * q[1] + p[1] * q[0] + p[1] * q[1] * B
    return (sp.expand(c0), sp.expand(c1))


def derive():
    steps = {}
    # 1. commutativity and associativity are automatic in dimension 2
    p, q, r = (x0, x1), (y0, y1), sp.symbols("z0 z1", real=True)
    steps["commutative"] = all(sp.simplify(s - t) == 0 for s, t in zip(mul(p, q), mul(q, p)))
    steps["associative"] = all(sp.simplify(s - t) == 0
                               for s, t in zip(mul(mul(p, q), r), mul(p, mul(q, r))))

    # 2. complete the square: u = (e - b/2)/s  =>  u^2 = (a + b^2/4)/s^2
    D = b**2 + 4 * a
    s = sp.symbols("s", positive=True)
    u = (-b / (2 * s), 1 / s)                       # coordinates of u in {1, e}
    u2 = mul(u, u)
    u2_scalar = sp.simplify(u2[0] + u2[1] * (b / 2))  # rewrite u^2 in the {1, u} basis
    u2_u = sp.simplify(u2[1] * s)
    steps["u_squared_in_basis_1_u"] = (u2_scalar, u2_u)  # (D/(4 s^2), 0)
    steps["D"] = D

    # 3. zero divisors: (x0 + x1 e)(y0 + y1 e) = 0 with both factors nonzero
    #    happens iff the norm form N(x) = x0^2 + b x0 x1 - a x1^2 is indefinite
    #    or degenerate, i.e. iff D >= 0.
    N = sp.expand(sp.Matrix([[x0, x1 * a], [x1, x0 + x1 * b]]).det())
    steps["norm_form"] = N
    steps["norm_discriminant"] = sp.simplify(sp.discriminant(N.subs(x1, 1), x0))  # = b^2+4a = D

    # 4. the three normal forms
    steps["classes"] = {
        "D<0": "u^2 = -1  -> complex numbers C (no zero divisors)",
        "D=0": "u^2 =  0  -> dual numbers (u is a zero divisor)",
        "D>0": "u^2 = +1  -> split-complex (1+u)(1-u) = 0",
    }
    return steps


def rotation_from_i():
    """With u^2 = -1: multiplying by cos t + u sin t is the rotation matrix R(t)."""
    t = sp.symbols("t", real=True)
    c = (sp.cos(t), sp.sin(t))
    col0 = mul(c, (1, 0), (-1, 0))
    col1 = mul(c, (0, 1), (-1, 0))
    M = sp.Matrix([[col0[0], col1[0]], [col0[1], col1[1]]])
    return M  # [[cos t, -sin t], [sin t, cos t]]


def boost_from_split():
    """With u^2 = +1: multiplying by cosh r + u sinh r is a Lorentz boost."""
    r = sp.symbols("r", real=True)
    c = (sp.cosh(r), sp.sinh(r))
    col0 = mul(c, (1, 0), (1, 0))
    col1 = mul(c, (0, 1), (1, 0))
    return sp.Matrix([[col0[0], col1[0]], [col0[1], col1[1]]])


if __name__ == "__main__":
    for k, v in derive().items():
        print(f"{k}: {v}")
    print("multiplication by cos t + i sin t =", rotation_from_i())
    print("multiplication by cosh r + j sinh r =", boost_from_split())
