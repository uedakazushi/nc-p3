#!/usr/bin/env python3
"""Exact identities for residual-plane smooth roots of two-quadric projection.

The universal dimension and exclusion statements use the manuscript's
integrality and degree hypotheses; this script checks their algebraic input.
No parameter specialization or finite-degree search is used as a proof.
"""

from sympy import Matrix, cancel, symbols


def check(name, lhs, rhs=0):
    difference = lhs - rhs
    entries = list(difference) if isinstance(difference, Matrix) else [difference]
    assert all(cancel(entry) == 0 for entry in entries), name
    print(f"PASS {name}")


def main():
    u, v, a, b, c, d, e, f = symbols("u v a b c d e f")
    q1 = u**2 + a * u + b * v + c
    q2 = u * v + d * u + e * v + f
    monic = u**3 + (a + e) * u**2 + (c + a * e - b * d) * u + c * e - b * f
    check("monic generic-fibre cubic", (u + e) * q1 - b * q2, monic)
    check("elimination of v", -b * q2.subs(v, -(u**2 + a * u + c) / b), monic)

    q, c1, c2 = symbols("q c1 c2")
    substitution = {u: -c1 / q, v: -c2 / q}
    p1 = c1**2 - a * c1 * q - b * c2 * q + c * q**2
    p2 = c1 * c2 - d * c1 * q - e * c2 * q + f * q**2
    check("first degree-six graph equation", q**2 * q1.subs(substitution), p1)
    check("second degree-six graph equation", q**2 * q2.subs(substitution), p2)

    lam, ap, bp, cp = symbols("lambda ap bp cp")
    aa = d * e - f
    bb = b * d + e**2 - a * e + c
    cc = d * c - a * f + e * f
    critical = b * v**2 + aa * u + bb * v + cc
    cubic = lam * b * v**2 + ap * u + bp * v + cp
    normalized = (ap - lam * aa) * u + (bp - lam * bb) * v + cp - lam * cc
    check("linear normalization of a zero jet", cubic - lam * critical, normalized)
    check("first support preserved", b * ap - lam * b * aa, b * (ap - lam * aa))
    check("second support preserved", b * bp - lam * b * bb, b * (bp - lam * bb))

    A, B, C, D, E, F = symbols("A B C D E F")
    first = A * B + C * D
    second = C * E + D * F
    chart_c = {C: 1, D: -A * B, E: A * B * F}
    check("C-unit chart first quadric", first.subs(chart_c, simultaneous=True))
    check("C-unit chart second quadric", second.subs(chart_c, simultaneous=True))
    phi_c = Matrix([A, -A * B, -A * F])
    check("C-unit chart differential on R_C",
          phi_c.jacobian([A, B, F]).subs(A, 0),
          Matrix([[1, 0, 0], [-B, 0, 0], [-F, 0, 0]]))

    chart_bf = {B: 1, D: -C * E / F, A: C**2 * E / F}
    check("BF-unit chart first quadric", first.subs(chart_bf, simultaneous=True))
    check("BF-unit chart second quadric", second.subs(chart_bf, simultaneous=True))
    phi_bf = Matrix([C * E / F, -E / F, -E])
    check("BF-unit boundary differential on R_C",
          phi_bf.jacobian([C, E, F]).subs({C: 0, E: 0}),
          Matrix([[0, 0, 0], [0, -1 / F, 0], [0, -1, 0]]))
    check("BF-unit fourth reflexive section", (-A * F / C**2).subs(chart_bf), -E)

    interchange = {C: D, D: C, E: F, F: E}
    check("plane exchange preserves first quadric", first.subs(interchange, simultaneous=True), first)
    check("plane exchange preserves second quadric", second.subs(interchange, simultaneous=True), second)
    check("plane exchange negates fourth section modulo Y",
          A * F / C + A * E / D, A * second / (C * D))
    print("Verified exact identities and complete local charts; geometric conclusions are proved in the manuscript.")


if __name__ == "__main__":
    main()
