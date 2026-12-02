#!/usr/bin/env python3
"""Exact algebra for smooth-root projection and the residual cubic map.

This verifies polynomial/rational identities only.  The dimension arguments,
Weil-divisor regularity and universal exclusion are proved in the manuscript.
"""

from sympy import cancel, expand, symbols


def check(name, lhs, rhs):
    assert cancel(lhs - rhs) == 0, name
    print(f"PASS {name}")


def main():
    u, v, a, b, c, d, e, f = symbols("u v a b c d e f")
    q1 = u**2 + a * u + b * v + c
    q2 = u * v + d * u + e * v + f
    aa = d * e - f
    bb = b * d + e**2 - a * e + c
    cc = d * c - a * f + e * f
    critical = b * v**2 + aa * u + bb * v + cc
    check("smooth-root critical relation", (v + d) * q1 - (u + a - e) * q2, critical)
    ell, p2, q2c, r3 = symbols("ell p2 q2c r3")
    cubic = ell * v**2 + p2 * u + q2c * v + r3
    uu = b * p2 - ell * aa
    vv = b * q2c - ell * bb
    tt = b * r3 - ell * cc
    check("support cubic identity", b * cubic, ell * critical + uu * u + vv * v + tt)
    check("boundary constant relation", cc, d * bb - b * d**2 + (a - e) * aa)
    check("boundary root factorization", q1.subs({b: 0, c: a * e - e**2}),
          (u + e) * (u + a - e))

    alpha, gamma, delta, eta = symbols("alpha gamma delta eta")
    point = [alpha**2, -gamma * delta, alpha * gamma, alpha * delta,
             eta * delta, -eta * gamma]
    pa, pb, pc, pd, pe, pf = point
    check("residual inverse first quadric", pa * pb + pc * pd, 0)
    check("residual inverse second quadric", pc * pe + pd * pf, 0)
    check("residual fourth section inverse", pa * pe / pd, alpha * eta)

    source_b, source_c, source_e, source_f = symbols("B C E F")
    source_d = -source_c * source_e / source_f
    source_a = source_c**2 * source_e / (source_b * source_f)
    aa_chart = source_c * source_e / (source_b * source_f)
    dd_chart = -source_e / source_f
    gg_chart = -source_e / source_b
    scale = source_b * source_f / source_e
    inv = [aa_chart**2, -dd_chart, aa_chart, aa_chart * dd_chart,
           gg_chart * dd_chart, -gg_chart]
    source = [source_a, source_b, source_c, source_d, source_e, source_f]
    for index, (actual, expected) in enumerate(zip(inv, source)):
        check(f"Pi-prime local inverse coordinate {index}", scale * actual, expected)
    print("Verified 13 exact identities; geometric hypotheses remain manuscript obligations.")


if __name__ == "__main__":
    main()
