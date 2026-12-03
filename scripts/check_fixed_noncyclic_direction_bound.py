#!/usr/bin/env python3
"""2026-12-03 / v1. A conic-section control and a sharp ambient four-point control."""

from itertools import combinations, product

import sympy as sp

from check_finite_edge_completion_search import fixed_input
from check_rank_z_one_boundary_family import mixed_window


def conic():
    s, t = sp.symbols("s t")
    l = sp.Matrix([s*s+t*t, s*s+2*t*t, s*s+s*t+3*t*t])
    monomials = (s*s, s*t, t*t)
    coordinates = sp.Matrix([[sp.Poly(x, s, t).coeff_monomial(m) for m in monomials] for x in l])
    inv = coordinates.inv()
    u, rho = sp.Matrix([s, 0, t]), sp.Matrix([[s, t, 0]])
    rank_one = u*rho
    X = rank_one-sp.trace(rank_one)*sp.eye(3)/3
    coeffs = [X.applyfunc(lambda f: sp.Poly(f, s, t).coeff_monomial(m)) for m in monomials]
    Q = tuple(sum((inv[i, j]*coeffs[i] for i in range(3)), sp.zeros(3)) for j in range(3))
    p, q, r = l
    Y = sp.Matrix([r*(p*r-q*q), q*r*r, p*(2*p*r-q*q)])
    assert sp.gcd_list([sp.expand(f) for f in Y]) == 1
    divisor = sp.expand((rho*Y)[0])
    assert sp.Poly(divisor, s, t).total_degree() == 7
    first = sp.Matrix.vstack(sp.Matrix([sp.trace(rank_one)/3]), l)
    second = sp.Matrix.vstack(sp.Matrix([-p*r*r]), Y)
    actual = (sp.kronecker_product(first, second).T*mixed_window(fixed_input(), Q)).T
    assert (actual-sp.Matrix.vstack(sp.zeros(3, 1), u*divisor)).applyfunc(sp.expand) == sp.zeros(6, 1)
    print("PASS full-rank direction conic, row degree one and genuine degree-seven graph intersection.")


def contact_orders():
    t, sigma, c3, c4 = sp.symbols("t sigma c3 c4")
    r = sigma*t**2+c3*t**3+c4*t**4
    first = sp.Poly(r*(r-t**2), t)
    third = sp.Poly(2*r-t**2, t)
    assert third.coeff_monomial(t**2) == 2*sigma-1
    assert first.coeff_monomial(t**4).subs(sigma, sp.Rational(1, 2)) == -sp.Rational(1, 4)
    p1, r1 = sp.symbols("p1 r1")
    p, r = p1*t, r1*t
    assert sp.Poly(r*(p*r-1), t).coeff_monomial(t) == -r1
    assert sp.Poly(p*(2*p*r-1), t).coeff_monomial(t) == -p1
    print("PASS exceptional conic contact orders and limiting first coordinate after fourth-order cancellation.")


def finite_section():
    a, b, c, t = variables = sp.symbols("a b c t")
    M = sp.diag(a, b, c)+t*sp.ones(3)
    pairs = tuple(combinations(range(3), 2))
    minors = [M.extract(i, j).det() for i, j in product(pairs, repeat=2)]
    reference = [x*y for x, y in combinations(variables, 2)]
    assert sp.groebner(minors, *variables) == sp.groebner(reference, *variables)
    print("PASS four independent reduced rank-one points in an ambient P3 containing I (no window claim).")


if __name__ == "__main__":
    conic()
    contact_orders()
    finite_section()
