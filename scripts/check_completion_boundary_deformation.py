#!/usr/bin/env python3
"""Exact tangent and second-order checks at the fixed-F nonfinite boundary.

2026-12-02 / v1. Run: python3 scripts/check_completion_boundary_deformation.py
The general
Frobenius criterion turns the verified common-centralizer identity into
an obstruction for exact affine lines only, not for nonlinear arcs.
"""
from itertools import product

import sympy as sp

from check_finite_edge_completion_moment import (
    INDEX, ROW, SL3, commutator, companion_operator, unit,
)


def check_boundary_tangent():
    F = (sp.diag(-1, 0, 1), unit(0, 1) + unit(1, 2), unit(2, 0))
    H, J0 = sp.diag(1, 1, -2), sp.diag(1, -2, 1)
    G0 = (H, sp.zeros(3), sp.zeros(3))
    Q0 = (sp.zeros(3), J0, H)
    P0 = (unit(0, 2), sp.zeros(3), -unit(0, 1))
    assert all(commutator(G0[a], F[c])[b, d] + commutator(Q0[b], P0[d])[a, c] == 0
               for a, b, c, d in INDEX)
    M = companion_operator(F, Q0)
    swap = [ROW[a, d, c, b] for a, b, c, d in INDEX]
    derivative_Q = -companion_operator(tuple(f.T for f in F), P0)[swap, 24:]
    J = M[:, :24].row_join(derivative_Q).row_join(M[:, 24:])
    pivots = J.rref()[1]
    free = [i for i in range(72) if i not in pivots]
    assert J.shape == (81, 72) and len(pivots) == 54
    assert free == [24, 25, 32, 33, 40, 41, 47, 48, 49,
                    51, 54, 55, 62, 63, 64, 65, 70, 71]
    N = sp.Matrix.hstack(*J.nullspace())
    assert N.shape == (72, 18) and N[free, :] == sp.eye(18)
    assert J * N == sp.zeros(81, 18)
    z = sp.symbols('z0:18')
    direction = N * sp.Matrix(z)

    def triple(offset):
        return tuple(sum((direction[offset + 8*i+j] * SL3[j] for j in range(8)),
                         sp.zeros(3)) for i in range(3))

    dG, dQ, dP = triple(0), triple(24), triple(48)
    alpha, beta = z[6]/2 + z[8], z[9]
    assert dG == (alpha*H - 3*beta*unit(1, 2), beta*H, sp.zeros(3))
    assert N[:24, :].rank() == 2
    assert all(commutator(unit(1, 0), X) == sp.zeros(3) for X in G0 + dG)
    assert all(X[i, j] == 0 for X in P0 + dP for i in range(3) for j in range(i))
    # Explicit tangent realizing the second G-direction in the hand proof.
    at_beta = dict.fromkeys(z, 0)
    at_beta[z[9]] = 1
    assert tuple(X.subs(at_beta) for X in dQ) == (J0, H + 3*unit(1, 0), sp.zeros(3))
    assert tuple(X.subs(at_beta) for X in dP) == (unit(1, 2), sp.zeros(3), sp.zeros(3))
    print('PASS boundary tangent: rank(J)=54, nullity=18; G-image dimension 2; '
          'E21 commutes with G along every affine line through the boundary.')
    return J, z, dQ, dP


def check_boundary_second_order(J, z, dQ, dP):
    brackets = {(b, d): commutator(dQ[b], dP[d])
                for b, d in product(range(3), repeat=2)}
    quadratic = sp.Matrix([brackets[b, d][a, c] for a, b, c, d in INDEX])
    cokernel = sp.Matrix.hstack(*J.T.nullspace()).T
    assert cokernel.shape == (27, 81) and cokernel * J == sp.zeros(27, 72)
    projected = cokernel * quadratic
    u0, v0, w0, x0 = z[1], z[3], z[15], z[7]
    a0, b0 = z[10] - 2*z[11], z[12] - 2*z[13]
    c0, d0 = -z[16] + 2*z[17] + z[9], z[12] + z[13]
    coordinates = [u0, v0, w0, x0, a0, b0, c0, d0]
    free_ten = [z[i] for i in (0, 2, 4, 5, 6, 8, 9, 11, 14, 17)]
    assert sp.Matrix(coordinates + free_ten).jacobian(z).rank() == 18
    expected = [u0*d0, v0*d0, w0*a0, w0*b0, w0*c0, x0*(c0-a0-b0)]
    monomials = [z[i]*z[j] for i in range(18) for j in range(i, 18)]

    def coefficients(polynomials):
        polys = [sp.Poly(f, *z) for f in polynomials]
        return sp.Matrix([[p.coeff_monomial(m) for m in monomials] for p in polys])

    actual, desired = coefficients(projected), coefficients(expected)
    assert actual.rank() == desired.rank() == actual.col_join(desired).rank() == 6

    u, v, w, x, a, b, c, d = variables = sp.symbols('u v w x a b c d')
    generators = [u*d, v*d, w*a, w*b, w*c, x*(c-a-b)]
    basis = sp.groebner(generators, *variables, order='lex', domain=sp.QQ)
    assert set(basis) == {u*d, v*d, w*a, w*b, w*c, x*a + x*b - x*c}
    assert all(max(poly.LM(order='lex').exponents) == 1 for poly in basis.polys)
    branches = [(w, d, c-a-b), (w, d, x), (a, b, c, d),
                (u, v, w, c-a-b), (u, v, w, x), (u, v, a, b, c)]
    assert [18-sp.linear_eq_to_matrix(branch, variables)[0].rank()
            for branch in branches] == [15, 15, 14, 14, 14, 13]
    intersection = list(branches[0])
    h = sp.Symbol('h')
    for branch in branches[1:]:
        elimination = sp.groebner([h*f for f in intersection]
                                  + [(1-h)*f for f in branch],
                                  h, *variables, order='lex', domain=sp.QQ)
        intersection = [f for f in elimination if not f.has(h)]
    assert sp.groebner(intersection, *variables, order='lex', domain=sp.QQ) == basis
    print('PASS second-order directions: exact cokernel quadrics span the six displayed forms; '
          'radical ideal with six linear components of dimensions 15,15,14,14,14,13.')
    print('SCOPE: this is liftability modulo t^3, not the actual tangent cone or formal deformation space.')


if __name__ == '__main__':
    check_boundary_second_order(*check_boundary_tangent())
