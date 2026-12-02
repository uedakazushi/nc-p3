#!/usr/bin/env python3
"""Exact all-parameter algebra for the cuspidal proper-vertex two-pair models.

The homogeneous base formulas retain alpha=2 and alpha=-1 (infinite centres).
The geometric and cohomological conclusions are proved in the manuscript;
this script checks the equations and first jets used in those proofs.
"""

import sympy as sp


COUNT = 0


def check(name, lhs, rhs=0):
    global COUNT
    difference = lhs - rhs
    entries = list(difference) if isinstance(difference, sp.MatrixBase) else [difference]
    assert all(sp.cancel(entry) == 0 for entry in entries), name
    COUNT += 1
    print(f"PASS {name}")


def main():
    r = sp.symbols("r", nonzero=True)
    alpha, eps, s, t, U, V = sp.symbols("alpha epsilon s t U V")
    n, m, ell = r + (alpha - 2) * t, r + (alpha + 1) * t, r - alpha * t
    g, carrier = r + (1 - alpha) * t, r - 2 * t
    ns, ms = r * s + (alpha - 2) * t, r * s + (alpha + 1) * t
    sections_hom = [ns * U * (U - eps * t**2 * V),
                    ms * s * (r * s - 2 * t) * U * V, ms * t**2 * U * V,
                    ms * ns * s**2 * (r * s + (1 - alpha) * t) * V**2,
                    ms * ns * s * t**2 * V**2, ms * ns * t**3 * V**2]
    sections = [f.subs(s, 1) for f in sections_hom]
    v_point, w_point = {s: 2 - alpha, t: r}, {s: -(alpha + 1), t: r}
    qbasis = [r * s**2 + s * t, t**2]
    evaluation = sp.Matrix([[f.subs(point, simultaneous=True) for f in qbasis]
                            for point in (v_point, w_point)])
    check("homogeneous two-centre evaluation determinant", evaluation.det(), 6 * r**3 * (1 - alpha))
    check("vertex centre lies on n", ns.subs(v_point, simultaneous=True))
    check("partner centre lies on m", ms.subs(w_point, simultaneous=True))
    check("distinct centre directions", ms.subs(v_point, simultaneous=True), 3 * r)
    check("inverse centre on vertex fibre", (t - r * s).subs(v_point, simultaneous=True), r * (alpha - 1))
    check("inverse centre on partner fibre", (t - r * s).subs(w_point, simultaneous=True), r * (alpha + 2))

    for index, section in enumerate(sections):
        poly = sp.Poly(sp.expand(section), U, V)
        aa, bb, dd = [poly.coeff_monomial(mon) for mon in (U**2, U * V, V**2)]
        check(f"cuspidal descent of section {index}", sp.Matrix([
            sp.diff(aa, t).subs(t, 0) - (alpha - 2) * aa.subs(t, 0) / r,
            sp.diff(bb, t).subs(t, 0) - (alpha - 1) * bb.subs(t, 0) / r,
            sp.diff(dd, t).subs(t, 0) - alpha * dd.subs(t, 0) / r,
        ]), sp.zeros(3, 1))

    sigma, u, eta, zeta, m1 = sp.symbols("sigma u eta zeta m1")
    NN, MM = r * sigma + alpha - 2, r * sigma + alpha + 1
    base_g, base_carrier = sigma**2 * (r * sigma + 1 - alpha), r * sigma**2 - 2 * sigma
    uniform = sp.Matrix([NN * u * (u - eps), MM * base_carrier * u, MM * u,
                         MM * NN * base_g, MM * NN * sigma, MM * NN])
    actual_uniform = sp.Matrix([sp.cancel(f.subs({s: t * sigma, U: t**2 * u, V: 1}, simultaneous=True) / t**5)
                                for f in sections_hom])
    check("uniform smooth-base chart includes infinity", actual_uniform, uniform)
    check("cusp fibre has a complete conic", sp.Matrix(sections).subs(t, 0),
          sp.Matrix([r * U**2, r**2 * U * V, 0, r**3 * V**2, 0, 0]))
    sv, sw = (2 - alpha) / r, -(alpha + 1) / r
    vertex_finite = sp.Matrix([uniform[2], uniform[5]])
    check("vertex finite simple base", vertex_finite.jacobian([u, sigma]).det().subs({u: 0, sigma: sv}), 9 * r)
    vertex_infinite = sp.Matrix([NN * (1 - eps * eta), MM * eta])
    check("vertex infinite simple base", vertex_infinite.jacobian([sigma, eta]).det().subs({eta: 0, sigma: sv}), 3 * r)
    partner_proper = sp.Matrix([uniform[0], uniform[5]]).subs(eps, 1)
    for root in (0, 1):
        check(f"partner proper simple base {root}",
              partner_proper.jacobian([u, sigma]).det().subs({sigma: sw, u: root}), 9 * r * (2 * root - 1))
    check("partner near square generator", (uniform[0].subs(eps, 0) / u**2).subs(sigma, sw), -3)
    check("partner near transverse generator", (uniform[5] / MM).subs(sigma, sw), -3)
    weak = sp.Matrix([(u * m1 - 3) * u, (u * m1 - 3) * m1])
    check("near partner first weak transform", weak.jacobian([u, m1]).det().subs({u: 0, m1: 0}), 9)
    check("birational recovery of base", uniform[4] / uniform[5], sigma)
    check("birational recovery of fibre", NN * uniform[2] / uniform[5], u)

    x, y, z, h, p, q = sp.symbols("x y z h p q")
    pullback = dict(zip((x, y, z, h, p, q), sections))
    k0 = alpha * (2 - alpha)
    CC = r * y + k0 * z
    LL = r**2 * h - r * alpha * (alpha + 2) * p + alpha**2 * (alpha + 1) * q
    D0 = r * p + (3 - alpha) * q
    E0 = r * (-r * h + 2 * (3 - alpha) * p) - k0 * D0
    TT = r * p - alpha * q
    Q1, Q2 = x * LL - CC**2 + eps * CC * TT, CC * D0 + z * E0
    check("binary root factor", r * carrier + k0 * t**2, n * ell)
    check("residual C pullback", CC.subs(pullback, simultaneous=True), m * n * ell * U * V)
    check("residual L pullback", LL.subs(pullback, simultaneous=True), m**2 * n * ell**2 * V**2)
    check("residual D0 pullback", D0.subs(pullback, simultaneous=True), m * n * t**2 * (r + (3 - alpha) * t) * V**2)
    check("residual E0 pullback", E0.subs(pullback, simultaneous=True),
          -m * n**2 * ell * (r + (3 - alpha) * t) * V**2)
    check("residual T pullback", TT.subs(pullback, simultaneous=True), m * n * t**2 * ell * V**2)
    check("first quadric for both configurations", Q1.subs(pullback, simultaneous=True))
    check("second quadric for both configurations", Q2.subs(pullback, simultaneous=True))
    check("last-three-coordinate determinant", sp.Matrix([LL, D0, E0]).jacobian([h, p, q]).det(),
          18 * r**3 * (alpha - 1))
    delta = 1 / (6 * (1 - alpha))
    check("linear identity for the proper canonical form", TT, delta * (LL + E0))
    canonical = (x + delta * CC, LL, CC, -CC + delta * E0, D0 + z / delta, z / delta)
    A, B, C, D, E, F = canonical
    check("proper canonical first quadric", A * B + C * D, Q1.subs(eps, 1))
    check("proper canonical second quadric", C * E + D * F, Q2)

    GG = h * q**2 - (1 - alpha) * p**2 * q - r * p**3
    G1 = q**2 * y - z * (r * p**2 - 2 * p * q)
    check("cuspidal direction cubic", GG.subs(pullback, simultaneous=True))
    check("direction-ratio cubic", G1.subs(pullback, simultaneous=True))
    check("cubic divisor syzygy", q**2 * Q2, r * D0 * G1 - r**2 * z * GG)
    qdir = {h: -2 * (alpha - 3)**2, p: r * (alpha - 3), q: r**2}
    check("residual quadric direction", sp.Matrix([D0, E0, GG]).subs(qdir), sp.zeros(3, 1))
    check("nonzero L on residual quadric direction", LL.subs(qdir), 18 * r**2 * (alpha - 1))
    pidir = {h: alpha**2, p: alpha * r, q: r**2}
    check("double plane direction", sp.Matrix([LL, E0, GG]).subs(pidir), sp.zeros(3, 1))
    check("double plane D0 is invertible", D0.subs(pidir), 3 * r**2)
    base_sub = {h: q * base_g, p: q * sigma, y: base_carrier * z}
    check("double-plane divisor factor", Q1.subs(base_sub, simultaneous=True),
          (r * sigma - alpha)**2 * (MM * q * x - NN**2 * z**2 + eps * NN * q * z))
    check("complete q-chart equation", MM * uniform[0] / uniform[5]
          - NN**2 * (uniform[2] / uniform[5])**2 + eps * NN * uniform[2] / uniform[5])

    for name, coefficient in (
        ("cusp linear fibre ratio", t**2 / carrier),
        ("cusp quadratic fibre coefficient", n**2 * g / (m * carrier**2)),
        ("cusp mixed fibre coefficient", -eps * n * t**2 / (m * carrier)),
        ("cusp base coordinate p", t**2 / g),
        ("cusp base coordinate q", t**3 / g),
    ):
        check(f"zero first jet: {name}", sp.diff(coefficient, t).subs(t, 0))
    check("cuspidal normalization leading order two", sp.diff(t**2 / g, t, 2).subs(t, 0), 2 / r)
    check("cuspidal normalization leading order three", sp.diff(t**3 / g, t, 3).subs(t, 0), 6 / r)
    gamma_sigma = (eta * zeta + 2 - alpha) / r
    gamma_coordinates = sp.Matrix([zeta * (1 - eps * eta) / (eta * zeta + 3),
                                   r * gamma_sigma**2 - 2 * gamma_sigma])
    check("Gamma immersion at all interior points", gamma_coordinates.jacobian([zeta, eta]).det().subs(eta, 0),
          2 * (1 - alpha) * zeta / (3 * r))
    print(f"Verified {COUNT} exact identities retaining r, alpha and both epsilon values; geometric conclusions require the manuscript proofs.")


if __name__ == "__main__":
    main()
