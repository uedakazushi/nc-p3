#!/usr/bin/env python3
"""2026-12-03 / v1. Universal physical cubic incidence and pencil coefficients."""

import sympy as sp

from check_finite_edge_completion_search import fixed_input


def combine(F, y):
    return sum((c*M for c, M in zip(y, F)), sp.zeros(3))


def main():
    D, N, R = F = fixed_input()
    p, q, r = sp.symbols("p q r")
    l = sp.Matrix([[p, q, r]])
    Y = sp.Matrix([r*(p*r-q**2), q*r**2, p*(2*p*r-q**2)])
    assert (l*combine(F, Y)-p*r**2*l).applyfunc(sp.expand) == sp.zeros(1, 3)
    d, n, h = sp.symbols("d n h")
    U = combine(F, (d, n, h))
    assert l*U == sp.Matrix([[r*h-p*d, p*n, r*d+q*n]])
    for i, forbidden in enumerate((1, 1, 2)):
        M = (sp.eye(3)[i, :]*U)
        coords = [M[j] for j in range(3) if j != i]
        assert sp.Matrix(coords).jacobian((d, n, h)).rowspace() == [sp.eye(3)[forbidden, :]]
    J = sp.eye(3)[:, ::-1]
    assert J*U.T*J == combine(F, (-d, n, h))
    print("PASS physical cubic eigendirection, left axes, and left/right transpose symmetry.")
    a, b, c = sp.symbols("a b c")
    p0, q0, p1, q1, s = sp.symbols("p0 q0 p1 q1 s")
    f = (sp.Matrix([[a, b, c]])*Y)[0]
    assert f.subs(r, 0) == -c*p*q**2
    straight = sp.Poly(f.subs({p: p0*s+p1*r, q: q0*s+q1*r, c: 0}), s, r)
    assert straight.coeff_monomial(s**2*r) == -a*q0**2
    linear = straight.coeff_monomial(s*r**2)
    assert linear.subs(a, 0) == b*q0
    assert linear.subs(q0, 0) == a*p0
    print("PASS all lines at infinity, including both coordinate-axis intersection cases.")


if __name__ == "__main__":
    main()
