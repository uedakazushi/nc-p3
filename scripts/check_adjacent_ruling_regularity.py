#!/usr/bin/env python3
"""2026-12-03 / v1. Two-ruling incidence on the two physical neighboring edges.

These restrictions test the scheme equations; the input rulings need not extend
to any four-finite completion. One product-intersection control is nonreduced.
"""

from itertools import product

import sympy as sp

from check_rank_z_one_boundary_family import mixed_window


def pencil(u, rho, coordinates):
    # The direction coordinates are (s,t,0). Matrices away from the tested
    # pencil do not enter this restriction.
    x, y = coordinates
    rank_one = u*rho
    eigenvalue = -sp.trace(rank_one)/3
    family = rank_one+eigenvalue*sp.eye(3)
    matrices = tuple(family.applyfunc(lambda value: sp.Poly(value, x, y).coeff_monomial(t))
                     for t in (x, y))+(sp.diag(1, -1, 0),)
    assert (family-x*matrices[0]-y*matrices[1]).applyfunc(sp.expand) == sp.zeros(3)
    return matrices, eigenvalue


def main():
    s, t, a, b = sp.symbols("s t a b")
    l, y = sp.Matrix([s, t, 0]), sp.Matrix([a, b, 0])
    for e, f in product(range(2), repeat=2):
        rho_q = sp.Matrix([[t, -s, s+t]]) if e else sp.Matrix([[1, 0, 0]])
        u_q = sp.Matrix([1, -1, 1]) if e else sp.Matrix([s, t, s+t])
        u_f = sp.Matrix([-b, a+b, a]) if f else sp.Matrix([1, 0, 0])
        rho_f = sp.Matrix([[1, 1, -1]]) if f else sp.Matrix([[a, b, b-a]])
        Q, c = pencil(u_q, rho_q, (s, t))
        F, lam = pencil(u_f, rho_f, (a, b))
        left = sp.Matrix.vstack(sp.Matrix([-c]), l)
        right = sp.Matrix.vstack(sp.Matrix([-lam]), y)
        first = (rho_q*y)[0]
        second = (l.T*u_f)[0]
        actual = (sp.kronecker_product(left, right).T*mixed_window(F, Q)).T
        expected = (rho_f.T*second).col_join(u_q*first)
        assert (actual-expected).applyfunc(sp.expand) == sp.zeros(6, 1)
        # Transposing F makes the right-incidence test use the same two
        # factors and placing P=Q at the rotated edge reverses both blocks.
        outgoing = (sp.kronecker_product(right, left).T*
                    mixed_window(tuple(M.T for M in Q), tuple(M.T for M in F))).T
        assert (outgoing-(u_q*first).col_join(rho_f.T*second)).applyfunc(sp.expand) == sp.zeros(6, 1)
        if not e:
            # a=0, so working on y=[0:1] leaves one nonzero linear equation.
            assert first == a
            assert sp.Poly(second.subs({a: 0, b: 1}), s, t).total_degree() == 1
        elif not f:
            assert second == s and first.subs({s: 0, t: 1}) == a
        else:
            # The first divisor is the diagonal. Its intersection with the
            # second has homogeneous equation t² and hence one double point.
            assert first == a*t-b*s
            assert sp.expand(second.subs({a: s, b: t})-t**2) == 0
        assert 1+e*f < 3+e
        print(f"PASS ruling degrees ({e},{f}): physical restrictions in both orientations; "
              f"intersection length {1+e*f} versus required {3+e}.")


if __name__ == "__main__":
    main()
