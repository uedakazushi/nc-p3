#!/usr/bin/env python3
"""2026-12-03 / v1. Physical determinant for repeated eigenvalue incidence.

Both orientations are checked against the original 16-by-6 edge matrix.
The degree and contact examples test local incidence, without asserting the
existence of a four-finite completion for the example triples.
"""

import sympy as sp

from check_finite_edge_completion_moment import unit
from check_rank_z_one_boundary_family import mixed_window


def determinant_matrix(F, l, rho, outgoing):
    # Use the physical order (*,1,2,3). At R1, F_y acts on a row;
    # at R2 it acts on a column after fixing the right endpoint.
    images = [f*l if outgoing else f.T*l for f in F]
    return sp.Matrix.hstack(l, *images).col_join(sp.Matrix.hstack(sp.zeros(1), rho))


def original_equations(F, other, l, shift, outgoing):
    fixed = sp.Matrix.vstack(sp.Matrix([-shift]), l)
    if outgoing:
        edge = mixed_window(tuple(M.T for M in other), F)
        return (sp.kronecker_product(sp.eye(4), fixed).T*edge).T
    edge = mixed_window(F, other)
    return (sp.kronecker_product(fixed, sp.eye(4)).T*edge).T


def check_physical(F, other, l, shift, u, rho, outgoing):
    M = determinant_matrix(F, l, rho, outgoing)
    first_three, last = M[:3, :], u*M[3:, :]
    target = last.col_join(first_three) if outgoing else first_three.col_join(last)
    actual = original_equations(F, other, l, shift, outgoing)
    assert (actual-target).applyfunc(sp.expand) == sp.zeros(6, 4)
    return M


def generic_chart():
    p, q = sp.symbols("p q")
    u, rho = sp.Matrix(sp.symbols("u0:3")), sp.Matrix([sp.symbols("r0:3")])
    F = tuple(sp.Matrix(3, 3, sp.symbols(f"f{i}_0:9")) for i in range(3))
    tails = tuple(sp.Matrix(3, 3, sp.symbols(f"x{i}_0:9")) for i in (1, 2))
    shift = -(rho*u)[0]/3
    l = sp.Matrix([1, p, q])
    other = (shift*sp.eye(3)+u*rho-p*tails[0]-q*tails[1], *tails)
    for outgoing in (False, True):
        check_physical(F, other, l, shift, u, rho, outgoing)
    print("PASS full symbolic physical six equations in both orientations.")


def pencil_or_conic(kind, s, t):
    N = unit(0, 1)+unit(1, 2)
    if kind == "common kernel":
        F = unit(0, 2)+unit(1, 0), unit(0, 1), unit(2, 0)
        return F, sp.Matrix([s, t, 0]), sp.Matrix([s, t, 0]), sp.Matrix([[0, 0, 1]]), -s**3, 3
    if kind == "common image":
        F = N, unit(0, 2), unit(2, 0)
        return F, sp.Matrix([s, t, 0]), sp.Matrix([1, -1, 0]), sp.Matrix([[0, t, s]]), s**4, 4
    F = N, unit(0, 2), unit(1, 2)
    return (F, sp.Matrix([s**2, t**2, s*t]), sp.Matrix([s, 0, t]),
            sp.Matrix([[0, t, s]]), s**4*(s**3-t**3), 4)


def local_contacts():
    s, t = sp.symbols("s t")
    for kind in ("common kernel", "common image", "conic"):
        F, l, u, rho, expected, order = pencil_or_conic(kind, s, t)
        shift = -(rho*u)[0]/3
        central = shift*sp.eye(3)+u*rho
        other = tuple(central.applyfunc(lambda f: sp.Poly(f, s, t).coeff_monomial(m))
                      if m != 0 else sp.diag(1, -1, 0) for m in l)
        assert (sum((x*M for x, M in zip(l, other)), sp.zeros(3))-central).applyfunc(sp.expand) == sp.zeros(3)
        for outgoing in (False, True):
            oriented = tuple(f.T for f in F) if outgoing else F
            M = check_physical(oriented, other, l, shift, u, rho, outgoing)
            determinant = sp.expand(M.det())
            assert sp.expand(determinant-expected) == 0
            # A nonvanishing cofactor recovers the lifted physical point over
            # the *whole* divisor ring, including the nilpotent at s=0.
            A = M.subs(t, 1)
            adj = A.adjugate()
            row, col = next((i, j) for i in range(4) for j in range(4) if adj[i, j].subs(s, 0) != 0)
            graph = adj[:, col]
            assert any(x.subs(s, 0) for x in graph[1:, :])
            assert graph[row].subs(s, 0) != 0
            assert (A*graph-sp.eye(4)[:, col]*expected.subs(t, 1)).applyfunc(sp.expand) == sp.zeros(4, 1)
            assert all(sp.rem(f, s**order, s) == 0 for f in A*graph)
            assert any(sp.rem(f, s**(order+1), s) != 0 for f in A*graph)
            assert M.subs({s: 1, t: 0}).det() != 0
        print(f"PASS {kind}: degree {sp.Poly(expected, s, t).total_degree()}, "
              f"closed contact of length {order} at [0:1] in both orientations.")


if __name__ == "__main__":
    generic_chart()
    local_contacts()
