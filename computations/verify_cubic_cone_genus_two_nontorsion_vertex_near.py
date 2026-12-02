#!/usr/bin/env python3
"""Exact identities for non-torsion vertex-near / proper-partner pairs.

Parameters r and mu remain symbolic.  The manuscript proves coverage, base
resolution, complete-intersection height, kernel pushforward and exclusion.
This script verifies the polynomial and local identities used there.
"""

from sympy import Poly, cancel, diff, expand, limit, symbols


def main():
    t, u, z, eta, zeta = symbols("t u z eta zeta")
    r, mu = symbols("r mu", nonzero=True)
    v, w, j = -mu * r, mu / r**2, -r / mu
    n, m, k = t - v, t - w, t - j
    aa = n * u * (u - t / w)
    bb = n * m * k * u
    cc, dd, ee, ff = t * m, t**2 * m, t**3 * m, (t**4 - r) * m
    count = 0

    def check(name, lhs, rhs=0):
        nonlocal count
        assert cancel(lhs - rhs) == 0, name
        count += 1
        print(f"PASS {name}")

    check("root product w*j", w * j, -1 / r)
    check("root product v*j", v * j, r**2)
    check("root product v*w*j^2", v * w * j**2, -r)
    b_part = -n * t / w
    b_homogeneous = n * m * k
    for name, poly in (("UV particular descent", b_part), ("UV homogeneous descent", b_homogeneous)):
        pp = Poly(expand(poly), t)
        check(name, pp.coeff_monomial(t**0), -mu * pp.coeff_monomial(t**3))
        check(name + " vertex-near condition", poly.subs(t, v))
    check("proper-partner UV condition", b_part.subs(t, w), -(w - v))
    check("proper-partner homogeneous condition", b_homogeneous.subs(t, w))
    for index, poly in enumerate((cc, dd, ee, ff)):
        pp = Poly(expand(poly), t)
        check(f"V2 descent {index}", pp.coeff_monomial(t**0), (mu / r) * pp.coeff_monomial(t**5))
        check(f"partner V2 value {index}", poly.subs(t, w))

    ell = ff - (v + w + 2 * j) * ee + (v * w + 2 * j * (v + w) + j**2) * dd \
        - (2 * v * w * j + j**2 * (v + w)) * cc
    jj = (ee - (v + j) * dd + r**2 * cc) / w
    check("L pullback", ell, n * m**2 * k**2)
    check("J pullback", jj, n * m * k * t / w)
    check("quartic curve first quadric", cc * ee - dd**2)
    check("quartic curve second quadric", dd * ff - ee**2 + r * cc**2)
    check("third quadric", aa * ell - bb**2 + bb * jj)
    check("birational t inverse", dd / cc, t)
    check("birational u inverse", t * bb / (n * k * cc), u)
    check("L/C divisor", ell / cc, n * m * k**2 / t)
    check("J/C divisor", jj / cc, n * k / w)
    check("open fibre coordinate", bb / ell, u / (m * k))

    # Vertex-near coordinates U=1,V=eta: remove exactly one exceptional factor twice.
    aa_vertex = n * (1 - t * eta / w)
    bb_vertex = n * m * k * eta
    cc_vertex = t * m * eta**2
    check("vertex second blowup A", cancel(aa_vertex.subs(t, v + eta**2 * zeta) / eta**2).subs(eta, 0), zeta)
    check("vertex second blowup B", cancel(bb_vertex.subs(t, v + eta**2 * zeta) / eta**2).subs(eta, 0))
    check("vertex second blowup C", cancel(cc_vertex.subs(t, v + eta**2 * zeta) / eta**2).subs(eta, 0), v * (v - w))
    for rho in (0, 1):
        a_local = cancel(aa.subs({t: w + z, u: rho + z * zeta}, simultaneous=True) / cc.subs(t, w + z))
        b_local = cancel(bb.subs({t: w + z, u: rho + z * zeta}, simultaneous=True) / cc.subs(t, w + z))
        expected_a = -(w - v) * zeta / w if rho == 0 else (w - v) * (zeta - 1 / w) / w
        check(f"proper exceptional A/C root {rho}", a_local.subs(z, 0), expected_a)
        check(f"proper exceptional B/C root {rho}", b_local.subs(z, 0), rho * (w - v) * (w - j) / w)
    print(f"Verified {count} exact identities with symbolic r, mu; no AS existence claim.")


if __name__ == "__main__":
    main()
