#!/usr/bin/env python3
"""Exact checks for the residual gauge of F=(diag(-1,0,1),E12+E23,E31).

2026-12-02 / v1. The exhaustive normalizer argument uses the unique double
rank-one point and its tangent in research/notes/finite_edge_completion_search.tex.
Here the resulting coefficient equations, normalizer, and rank-T chart are
checked symbolically over QQ. No finite-window existence or AS claim is made.
"""

import sympy as sp

from check_finite_edge_completion_moment import unit


def main():
    D = sp.diag(-1, 0, 1)
    N = unit(0, 1) + unit(1, 2)
    R = unit(2, 0)
    a, c, f = sp.symbols('a c f', nonzero=True)
    b, d, e, rho = sp.symbols('b d e rho')
    B = sp.Matrix([[a, 0, 0], [b, c, 0], [d, e, f]])
    residual = B * D - (D + rho * R) * B
    assert residual == sp.Matrix([[0, 0, 0], [-b, 0, 0], [-2*d-a*rho, -e, 0]])
    B = sp.Matrix([[a, 0, 0], [0, c, 0], [d, 0, f]])
    conjugate = B * N * B.inv()
    expected = sp.Matrix([[0, a/c, 0], [-c*d/(a*f), 0, c/f], [0, d/c, 0]])
    assert sp.simplify(conjugate - expected) == sp.zeros(3)
    # Membership in span(D,N,R) forces d=0 and a*f=c**2.
    assert sp.simplify(conjugate.subs({d: 0, f: c*c/a}) - (a/c)*N) == sp.zeros(3)

    t, scale_b, scale_s = sp.symbols('t scale_b scale_s', nonzero=True)
    J = sp.diag(1, t, t**-2)
    B = scale_b * sp.diag(t, 1, t**-1)
    A = scale_s * J
    for index, matrix in enumerate((D, N, R)):
        assert sp.simplify(scale_s * (B*matrix*B.inv()) / A[index, index] - matrix) == sp.zeros(3)

    X = sp.Matrix(3, 3, sp.symbols('x0:9'))
    Y = sp.Matrix(3, 3, sp.symbols('y0:9'))
    changed_x = scale_b*t*J*X*J.inv()
    changed_y = scale_b*J*Y*J.inv()
    T = sp.Matrix([[X[0, 2], Y[0, 2]], [X[1, 2], Y[1, 2]]])
    changed_T = sp.Matrix([[changed_x[0, 2], changed_y[0, 2]],
                           [changed_x[1, 2], changed_y[1, 2]]])
    assert changed_T == scale_b * sp.Matrix([[t**3*T[0, 0], t**2*T[0, 1]],
                                            [t**4*T[1, 0], t**3*T[1, 1]]])
    assert sp.factor(changed_T.det()) == scale_b**2*t**6*T.det()
    normalized = changed_T.subs({scale_b: T[1, 0]**3/T[0, 0]**4,
                                 t: T[0, 0]/T[1, 0]}, simultaneous=True)
    assert sp.simplify(normalized - sp.Matrix([[1, T[1, 0]*T[0, 1]/T[0, 0]**2],
                                              [1, T[1, 1]/T[0, 0]]])) == sp.zeros(2)
    print('PASS normalizer equations: d=0, a*f=c^2; fixed-F residual group has three scalar parameters.')
    print('PASS exact rank-T weights, determinant covariance, and the alpha*beta != 0 rational chart.')
    print('The chart X*v=e1, Y*v=e2 does not cover general rank T=2 inputs.')


if __name__ == '__main__':
    main()
