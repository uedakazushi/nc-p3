#!/usr/bin/env python3
"""Universal identities for the matched-root common-factor exclusion.

2026-12-02 / v1. The manuscript proves coverage and the invertible-centre
contradiction. These exact polynomial checks verify its algebraic identities;
no random samples, geometric existence or all-degree AS claim is used.
"""
from __future__ import annotations

import sympy as s


def zero(expr):
    assert s.cancel(expr) == 0, s.factor(expr)


def verify(kind):
    t, U, V, r, tau, beta, a, b, c, p, d = s.symbols(
        "t U V r tau beta a b c p d"
    )
    e = 1 if kind == "node" else 2
    gamma = 1 + t**3 if e == 1 else s.Integer(1)
    k = s.Matrix([(t-r)*U, gamma*V, t**e*V, t**(e+1)*V])
    P = s.Matrix([
        [tau**e, 0, -beta*(tau-r), 0],
        [0, tau**e, -gamma.subs(t, tau), 0],
        [0, 0, -tau**(e+1), tau**e],
    ])
    zero(P.extract(range(3), [0, 1, 3]).det() - tau**(3*e))
    sections = [s.expand(U*q) for q in P*k]
    G = s.Matrix([[1 if e == 1 else 0, p], [0, d]])
    for f in sections:
        poly = s.Poly(f, U, V)
        aa = poly.coeff_monomial(U**2)
        bb = poly.coeff_monomial(U*V)
        dd = s.cancel(poly.coeff_monomial(V**2)/t**e)
        target = 3 if e == 1 else 1
        left = s.Matrix([s.expand(bb).coeff(t, target), s.expand(dd).coeff(t, target)])
        right = G*s.Matrix([bb.subs(t, 0), dd.subs(t, 0)])
        for q in left-right:
            zero(q)
        zero(f.subs({t: tau, U: 0, V: 1}))
        zero(f.subs({t: tau, U: beta, V: 1}))
        zero(r**e*dd.subs(t, r)-a*aa.subs(t, r))

    # Coordinate change, without specializing the gluing or the five inputs.
    coeff = s.symbols("a0:2 b0:4 d0:4")
    aa = coeff[0]+coeff[1]*t
    bb = sum(coeff[2+i]*t**i for i in range(4))
    dd = sum(coeff[6+i]*t**i for i in range(4))
    f = aa*U**2+bb*U*V+t**e*dd*V**2
    bp, dp = bb+2*c*t**e*aa, dd+c*bb+c**2*t**e*aa
    zero(f.subs(U, U+c*t**e*V)-(aa*U**2+bp*U*V+t**e*dp*V**2))
    Sc = s.Matrix([[1, 0], [c, 1]])
    for degree in (0, 3 if e == 1 else 1):
        before = s.Matrix([s.expand(bb).coeff(t, degree), s.expand(dd).coeff(t, degree)])
        after = s.Matrix([s.expand(bp).coeff(t, degree), s.expand(dp).coeff(t, degree)])
        for q in after-Sc*before:
            zero(q)
    delta = c*r**e
    ap, bpar = a-2*b*delta-delta**2, b+delta
    zero(ap+bpar**2-a-b**2)
    old = r**e*dd.subs(t, r)-a*aa.subs(t, r)-b*bb.subs(t, r)
    new = r**e*dp.subs(t, r)-ap*aa.subs(t, r)-bpar*bp.subs(t, r)
    zero(new-old)
    zero(ap.subs(c, -b/r**e)-(a+b**2))
    zero(bpar.subs(c, -b/r**e))
    alpha = -b*tau**e/r**e
    zero(alpha-(-b/r**e)*tau**e)
    for q in Sc.inv()*s.Matrix([1, 0])-s.Matrix([1, -c]):
        zero(q)
    zero((t-r)*(U+c*t**e*V)-((t-r)*U+c*(t**(e+1)-r*t**e)*V))
    print(f"PASS {kind}: three independent common-factor sections, all five conditions and all coordinate identities")


def verify_formal_syzygies():
    q1, q2, q3 = s.symbols("q1 q2 q3")
    v12 = s.Matrix([-q2, q1, 0, 0])
    v13 = s.Matrix([-q3, 0, q1, 0])
    v23 = s.Matrix([0, -q3, q2, 0])
    for x in q1*v23-q2*v13+q3*v12:
        zero(x)
    fourth = s.Matrix(s.symbols("z0:4"))
    zero(s.Matrix.hstack(v12, v13, v23, fourth).det())
    coefficient_matrix = s.Matrix([
        [v[i].coeff(q) for v in (v12, v13, v23)]
        for i in range(4) for q in (q1, q2, q3)
    ])
    assert coefficient_matrix.rank() == 3
    print("PASS formal polynomial syzygies: constant independence, rational dependence and identically zero determinant")


if __name__ == "__main__":
    verify("node")
    verify("cusp")
    verify_formal_syzygies()
