#!/usr/bin/env python3
"""Exact identities for non-two-torsion proper-vertex/near-partner centres.

All checks retain the two independent parameters r and mu.  Completeness of
the section space, integrality, divisor multiplicities, sheaf descent and
the universal projection statements are manuscript proofs, not numerical
consequences of this verifier.
"""

import sympy as sp


CHECKS = 0


def check(name, lhs, rhs=0):
    global CHECKS
    difference = lhs - rhs
    entries = list(difference) if isinstance(difference, sp.MatrixBase) else [difference]
    assert all(sp.cancel(entry) == 0 for entry in entries), name
    CHECKS += 1
    print(f"PASS {name}")


def main():
    r, mu, t, U, V = sp.symbols("r mu t U V", nonzero=True)
    c = 1 + r**3
    v, w = -mu * r, mu / r**2
    m, n, s = t - w, t - v, t**2 + r**2
    j, k = -r / mu, -r * (mu + 1 / mu)
    sections = [n * U**2, t * m * U * V, m * s * U * V,
                t * m * n * V**2, t**2 * m * n * V**2,
                (1 - mu * t**3) * m * n * V**2]
    check("two-centre evaluation determinant", (v - w) * (v * w + 1 / r),
          mu * c * (mu**2 - 1) / r**3)
    for index, section in enumerate(sections):
        poly = sp.Poly(sp.expand(section), U, V)
        aa = sp.Poly(poly.coeff_monomial(U**2), t)
        bb = sp.Poly(poly.coeff_monomial(U * V), t)
        dd = sp.Poly(poly.coeff_monomial(V**2), t)
        check(f"nodal descent of section {index}", sp.Matrix([
            aa.nth(0) - mu * r * aa.nth(1),
            bb.nth(0) + mu * bb.nth(3),
            dd.nth(0) - mu * dd.nth(5) / r,
        ]), sp.zeros(3, 1))

    u, delta, eta, m1 = sp.symbols("u delta eta m1")
    finite = [section.subs({U: u, V: 1}) for section in sections]
    check("partner root values", sp.Matrix([f.subs({t: w, u: 0}) for f in finite]), sp.zeros(6, 1))
    check("partner fibre derivatives", sp.Matrix([sp.diff(f, u).subs({t: w, u: 0})
                                                   for f in finite]), sp.zeros(6, 1))
    infinity_v = sp.Matrix([sections[0], sections[1]]).subs({U: 1, V: eta, t: v + delta})
    check("vertex infinity simple base", infinity_v.jacobian([delta, eta]).det().subs({delta: 0, eta: 0}),
          v * (v - w))
    finite_v = sp.Matrix([finite[1], finite[3]]).subs(t, v + delta)
    check("vertex finite simple base", finite_v.jacobian([u, delta]).det().subs({u: 0, delta: 0}),
          v**2 * (v - w)**2)
    check("partner square generator", (finite[0] / u**2).subs(t, w), w - v)
    check("partner transverse generator", sp.diff(finite[3], t).subs(t, w), w * (w - v))
    first_weak = sp.Matrix([sp.cancel(finite[i].subs(t, w + u * m1) / u) for i in (0, 3)])
    check("first weak transform unique simple base",
          first_weak.jacobian([u, m1]).det().subs({u: 0, m1: 0}), w * (w - v)**2)
    check("inverse kernel centre is generated", sections[0].subs({t: r, U: 1, V: 0}), r * (1 + mu))
    check("birational recovery of t", sections[4] / sections[3], t)
    check("birational recovery of fibre coordinate", n * sections[1] / sections[3], U / V)

    x, y, z, p, q, h = sp.symbols("x y z p q h")
    ambient = (x, y, z, p, q, h)
    pullback = dict(zip(ambient, sections))
    LL = (j**2 + 2 * w * j) * p - (w + 2 * j) * q - h / mu
    D0 = p - mu * r**2 * q
    E0 = mu * r**4 * p - q - r**2 * h + k * D0
    K0 = z - k * y
    Q1 = x * LL - K0**2
    Q2 = K0 * D0 + y * E0
    check("binary quadratic double root", s - k * t, n * (t - j))
    check("top relation satisfies descent", -w * j**2, -1 / mu)
    check("pullback of L", LL.subs(pullback, simultaneous=True), m**2 * n * (t - j)**2 * V**2)
    check("pullback of D0", D0.subs(pullback, simultaneous=True), t * m * n * (1 - mu * r**2 * t) * V**2)
    check("pullback of E0", E0.subs(pullback, simultaneous=True),
          -m * n**2 * (t - j) * (1 - mu * r**2 * t) * V**2)
    check("first quadratic relation", Q1.subs(pullback, simultaneous=True))
    check("second quadratic relation", Q2.subs(pullback, simultaneous=True))
    change = sp.Matrix([LL, D0, E0]).jacobian([p, q, h])
    check("canonical coordinate determinant", change.det(), -(mu**2 - 1) * c**2 / mu)
    check("unique mixed-degree relation identity",
          t * (mu * r**4 * t - t**2 - r**2 * (1 - mu * t**3))
          + s * (t - mu * r**2 * t**2))

    C0 = p**3 - mu * q**3 - p * q * h
    C1 = p * q * z - y * (q**2 + r**2 * p**2)
    check("direction cubic", C0.subs(pullback, simultaneous=True))
    check("fibre-ratio cubic", C1.subs(pullback, simultaneous=True))
    check("cubic divisor syzygy", p * q * Q2, D0 * C1 + r**2 * y * C0)
    quadric_point = {p: mu * r**4, q: r**2, h: mu**2 * r**6 - 1}
    check("residual quadric lies on direction cubic", C0.subs(quadric_point))
    check("residual quadric has D0=E0=0", sp.Matrix([D0, E0]).subs(quadric_point), sp.zeros(2, 1))
    pi_point = {p: j, q: j**2, h: 1 - mu * j**3}
    check("double plane direction", sp.Matrix([LL, E0, C0]).subs(pi_point), sp.zeros(3, 1))
    check("double plane uses the D0-unit chart", D0.subs(pi_point), j * c)
    cubic_chart = {q: p * t, h: p * (1 / t - mu * t**2), z: (t + r**2 / t) * y}
    check("double-plane factor with all parameters", Q1.subs(cubic_chart, simultaneous=True),
          (t - j)**2 * (m * p * t * x - n**2 * y**2) / t**2)

    chart_x, chart_y = sections[0] / sections[3], sections[1] / sections[3]
    check("complete p-chart surface equation", m * t * chart_x - n**2 * chart_y**2)
    check("ordinary node transverse coordinate", sp.diff(m * t, t).subs(t, w), w)
    pw = {x: 0, y: 0, z: 0, p: 1, q: w, h: 1 / w - mu * w**2}
    check("near exceptional image satisfies the equations", sp.Matrix([Q1, Q2, C0, C1]).subs(pw), sp.zeros(4, 1))
    zeta = sp.symbols("zeta")
    chart_t = v + eta * zeta
    gamma_coordinates = sp.Matrix([zeta / (chart_t * (chart_t - w)),
                                   chart_t + r**2 / chart_t])
    check("Gamma immersion away from its endpoints",
          gamma_coordinates.jacobian([zeta, eta]).det().subs(eta, 0),
          zeta * (1 - mu**(-2)) / (v * (v - w)))
    print(f"Verified {CHECKS} exact identities over Q(r,mu); universal geometric statements use the manuscript proofs.")


if __name__ == "__main__":
    main()
