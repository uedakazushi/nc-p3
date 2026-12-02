#!/usr/bin/env python3
"""Exact identities for low-centre-rank projections of two quadrics.

The general dimension argument and the degree > 4 hypothesis are proved in
sections/sectional_seventeen_two_quadric_low_rank_projection.tex.  This script
checks only the elimination identities, including the repeated-root boundary;
it does not test or assert existence of a finite Frobenius/AS window.
"""

from sympy import expand, symbols


def check(name, lhs, rhs):
    assert expand(lhs - rhs) == 0, name
    print(f"PASS {name}")


def main():
    u, v = symbols("u v")
    l1, l2, m1, m2, q1, q2 = symbols("l1 l2 m1 m2 q1 q2")
    q_first = l1 * u + m1 * v + q1
    q_second = l2 * u + m2 * v + q2
    delta = l1 * m2 - l2 * m1
    check("rank-zero u elimination", m2 * q_first - m1 * q_second,
          delta * u + m2 * q1 - m1 * q2)
    check("rank-zero v elimination", l1 * q_second - l2 * q_first,
          delta * v + l1 * q2 - l2 * q1)

    l, m, q, a, b, c, a20, a11, a02 = symbols("l m q a b c a20 a11 a02")
    q_zero = l * u + m * v + q
    q_one = a20 * u**2 + a11 * u * v + a02 * v**2 + a * u + b * v + c
    leading = a20 * m**2 - a11 * m * l + a02 * l**2
    middle = -a11 * m * q + 2 * a02 * l * q + a * m**2 - b * m * l
    constant = a02 * q**2 - b * m * q + c * m**2
    quotient = a11 * m * u + a02 * (m * v - l * u - q) + b * m
    check("rank-one quadratic restriction", m**2 * q_one,
          q_zero * quotient + leading * u**2 + middle * u + constant)
    check("rank-one leading form", leading,
          (a20 * u**2 + a11 * u * v + a02 * v**2).subs({u: m, v: -l}, simultaneous=True))

    ell, alpha, beta = symbols("ell alpha beta")
    q_zero = ell * u + q
    q_one = alpha * u**2 + beta * u * v + a * u + b * v + c
    obstruction = ell * b - beta * q
    remainder = alpha * q**2 - a * q * ell + c * ell**2
    quotient = alpha * (ell * u - q) + beta * ell * v + a * ell
    check("constant-direction elimination", ell**2 * q_one,
          q_zero * quotient + ell * obstruction * v + remainder)
    check("repeated-root boundary beta=0", (ell**2 * q_one).subs(beta, 0),
          (q_zero * quotient + ell * obstruction * v + remainder).subs(beta, 0))
    d, e, f = symbols("d e f")
    q_first = u**2 + a * u + c
    q_second = u * v + d * u + e * v + f
    singular_obstruction = e**2 - a * e + c
    check("singular common-root affine elimination",
          (v + d) * q_first - (u + a - e) * q_second,
          (d * e - f) * u + singular_obstruction * v + d * c - a * f + e * f)
    check("singular common-root zero-obstruction factorization",
          q_first.subs(c, a * e - e**2), (u + e) * (u + a - e))
    print("Verified 8 exact symbolic identities; no AS existence claim.")


if __name__ == "__main__":
    main()
