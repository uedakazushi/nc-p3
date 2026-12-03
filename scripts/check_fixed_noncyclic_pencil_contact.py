#!/usr/bin/env python3
"""2026-12-03 / v1. Binary contact divisors and the original six relation forms."""

import sympy as sp

from check_finite_edge_completion_search import fixed_input
from check_rank_z_one_boundary_family import mixed_window


def test_contact(l, rho, Y, lam, contact):
    u = sp.Matrix([1, 2, -1])
    p, q, r = l
    coord = next(x for x in (p, q) if x.is_Symbol)
    t1, t2 = coord, r
    # Realize the prescribed rank-one pencil using only its two free coordinates.
    coefficients = [sp.zeros(1, 3) for _ in range(3)]
    coefficients[list(l).index(coord)] = rho.diff(t1)
    coefficients[2] = rho.diff(t2)
    Q = tuple(u*row-(row*u)[0]*sp.eye(3)/3 for row in coefficients)
    shift = -(rho*u)[0]/3
    at_l = sp.Matrix.vstack(sp.Matrix([-shift]), l)
    at_y = sp.Matrix.vstack(sp.Matrix([-lam]), Y)
    edge = mixed_window(fixed_input(), Q)
    equations = (sp.kronecker_product(at_l, at_y).T*edge).T
    target = sp.Matrix.vstack(sp.zeros(3, 1), u*contact)
    assert (equations-target).applyfunc(sp.expand) == sp.zeros(6, 1)


def main():
    p, q, r, h, j = sp.symbols("p q r h j")
    Y = sp.Matrix([r*(p*r-q**2), q*r**2, p*(2*p*r-q**2)])
    # Nonvertex lines p=h*q+j*r with h*j nonzero.
    left = sp.Matrix([h*q+j*r, q, r])
    section = Y.subs(p, left[0])
    rho = sp.Matrix([[r, q-h*r, 0]])
    assert sp.expand((rho*section)[0]-j*r**4) == 0
    test_contact(left, rho, section, left[0]*r**2, j*r**4)
    # Lines through e1 (q=h*r). Remove the full common factor first.
    through_first = sp.Matrix([p, h*r, r])
    quadratic = Y.subs(q, h*r).applyfunc(lambda x: sp.cancel(x/r))
    assert quadratic.subs(r, 0) == sp.Matrix([0, 0, 2*p**2])
    rho = sp.Matrix([[p+h**2*r/2, r, -r/2]])
    contact = sp.expand((rho*quadratic)[0])
    assert sp.expand(contact-h*r**3*(2-h**3)/2) == 0
    test_contact(through_first, rho, quadratic, p*r, contact)
    # Lines through e2 (p=h*r) have the qualitatively different limiting point.
    forbidden = Y.subs(p, h*r).applyfunc(lambda x: sp.cancel(x/r))
    assert forbidden.subs(r, 0) == -q**2*sp.Matrix([1, 0, h])
    print("PASS physical quartic and cubic graph contacts, six relation forms, excluded second-axis limit.")


if __name__ == "__main__":
    main()
