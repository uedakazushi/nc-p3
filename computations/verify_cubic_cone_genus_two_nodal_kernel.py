#!/usr/bin/env python3
"""Exact chart identities for the non-two-torsion nodal kernel pushforward.

The geometry and the all-degree Hilbert formula are proved in
sections/sectional_seventeen_cubic_cone_genus_two_nodal_kernel.tex.
This script checks the rational identities and nonvanishing factors used by
that proof over Q(r, mu); it does not certify AS regularity or formalize it.
"""

import sympy as sp


def zero(expression):
    assert sp.cancel(expression) == 0, sp.factor(expression)


def main():
    t, u, r, mu, eta, zeta, X, Y = sp.symbols("t u r mu eta zeta X Y")
    v = -mu * r
    w = mu / r**2
    c = 1 + r**3
    theta = (mu**2 - (mu**2 + 1) * r**3) / r**2
    m, n = t - w, t - v
    s = t**2 + w * t + r**2

    # Six sections on V=1, including their common factor at the four centres.
    x, y, z = n * u**2 - c * t * u, t * m * u, m * s * u
    p, q, h = t * m * n, t**2 * m * n, (1 - mu * t**3) * m * n
    zero(p**3 - mu * q**3 - p * q * h)
    zero(p * q * z - y * (q**2 + w * p * q + r**2 * p**2))
    zero(n**2 * (y / p)**2 - m * t * (x / p) - c * t * y / p)
    zero(z / p - (s / t) * y / p)

    # The contracted v-fibre has the exact point P_+ in the manuscript.
    zero(s.subs(t, v) / v - theta / mu)
    zero(-c / (v - w) - r**2 / mu)
    zero(w - v - c * w)
    fibre_equation = n**2 * Y**2 - m * t * X - c * t * Y
    zero(fibre_equation.subs(t, w) - (w - v)**2 * Y * (Y - 1 / (w - v)))
    for root, sign in [(0, -1), (1 / (w - v), 1)]:
        zero(sp.diff(fibre_equation, Y).subs({t: w, Y: root}) - sign * c * w)

    # The blowup chart at the vertex centre, before and after normalizing y.
    t_blow = v + eta * zeta
    x_over_y = (zeta - c * t_blow) / (t_blow * (t_blow - w))
    z_over_y = t_blow + w + r**2 / t_blow
    jacobian = sp.Matrix([
        [sp.diff(x_over_y, zeta), sp.diff(x_over_y, eta)],
        [sp.diff(z_over_y, zeta), sp.diff(z_over_y, eta)],
    ]).det().subs(eta, 0)
    expected = zeta * (1 - mu**-2) / (v * (v - w))
    zero(jacobian - expected)

    # Nonzero coefficients in the two node charts, with the correct degrees.
    zero((m * s).subs(t, 0) + mu)
    zero(h.subs(t, 0) + mu**2 / r)
    zero(sp.Poly(m * s, t).LC() - 1)
    zero(sp.Poly(h, t).LC() + mu)

    # These specializations stay in the proven parameter range.  The second
    # has omega=r and the third has -r/mu=omega; no division by either
    # corresponding difference is used in the chart argument.
    samples = [(sp.Rational(2), sp.Rational(3)),
               (sp.Rational(2), sp.Rational(8)),
               (sp.Rational(-4), sp.Rational(8))]
    for r0, mu0 in samples:
        assert r0 * mu0 * (1 + r0**3) * (mu0**2 - 1) != 0
        factor = expected.subs({r: r0, mu: mu0, zeta: 1})
        assert factor != 0
    assert w.subs({r: 2, mu: 8}) == 2
    assert (-r / mu - w).subs({r: -4, mu: 8}) == 0

    print("PASS: exact nodal kernel charts, two exceptional points and retained specializations")


if __name__ == "__main__":
    main()
