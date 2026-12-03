#!/usr/bin/env python3
"""Specialization-safe original quadratic kernels for the two free H6 charts."""
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_free_two_six as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel


LINEAR_PIVOTS = [
    (0, 0), (6, 1), (10, 2), (12, 6), (15, 4), (18, 3), (16, 7),
    (28, 15), (19, 11), (20, 9), (21, 8), (23, 13), (24, 10),
    (25, 12), (26, 18), (27, 16), (29, 19), (31, 20), (30, 17),
]
SQUARE_PIVOTS = [
    (33, 19), (34, 20), (0, 0), (6, 1), (10, 2), (12, 6), (15, 3),
    (16, 7), (29, 16), (31, 17), (19, 11), (20, 8), (25, 5),
    (23, 12), (24, 9), (26, 15), (27, 10), (30, 14),
]


def quadrics(chart):
    A, B, C, D, E, F = source.Y
    b, n, r, c = source.b, source.nu, source.rho, source.c
    m, p = b + 1, b**2 + b + 1
    if chart == 'linear':
        X, S, T = E - r*F, B + c*E, C + b*r*E + m*c*F
        quadric = (
            b*A*F - T**2 + p*S*D - b*m*S*X
            + 2*b*r*(T*D + b*S*F)/m - b*r**2*D**2 - b*m*r*S*F
            - b*m*c*X**2 - b*(n - 2*c)*X*D - 2*b*c*r*D*F
            - b*(c**2 - n*c)*F**2
        )
        return [T*F - m*X*D + b*X**2, sp.cancel(m*quadric)]
    s = 2*b**2 + 3*b + 2
    lift = (
        b*A*E - r*s*A*F - b*m*B*D + 2*b*m*r*B*E
        - b*(2*m*r**2 + n)*B*F - C**2 - 2*r*m**2*C*D
        + 2*r*(m*n + b*r**2)*C*F - b*r**2*s*D**2
        + 2*b*r*(m*n + b*r**2)*D*E
    )
    return [E**2 - D*F, C*(E + r*F) + b*D*(D + r*E) - m*B*F, lift]


def verify_chart(chart):
    data = source.model(chart)
    operator, powers, _, monomials = source.relation_operator(data, 2, False)
    b, r = source.b, source.rho
    p = b**2 + b + 1
    quadrics_in_order = quadrics(chart)
    products = [sp.prod(source.Y[i] for i in pair) for pair in powers]
    coefficients = sp.Matrix([
        [sp.Poly(q, *source.Y).coeff_monomial(x) for x in products]
        for q in quadrics_in_order
    ])
    evaluated = (operator * coefficients.T).applyfunc(sp.expand)
    if chart == 'linear':
        _, cert = prescribed_kernel(operator, data['parameters'], LINEAR_PIVOTS)
        assert sp.factor(cert['determinant']) == -b**10*(b + 1)
        assert evaluated.is_zero_matrix
        assert sp.factor(coefficients[:, [14, 5]].det()) == b*(b+1)
        return
    expected = sp.zeros(operator.rows, 3)
    expected[monomials.index((4, 2, 2)), 2] = -p
    expected[monomials.index((6, 2, 2)), 2] = r**2*p
    assert (evaluated - expected).applyfunc(sp.expand).is_zero_matrix
    selected = [i for i, _ in SQUARE_PIVOTS]
    _, even = prescribed_kernel(operator[selected, :], data['parameters'],
                                [(k, j) for k, (_, j) in enumerate(SQUARE_PIVOTS)])
    assert sp.factor(even['determinant']) == -b**10*(b + 1)
    assert sp.factor(coefficients[:, [18, 13, 4]].det()) == b
    # This block has rank 18 over the entire base. These three polynomials
    # form its kernel even before restricting to p=0.
    assert evaluated[selected, :].is_zero_matrix
    _, odd = prescribed_kernel(operator, data['parameters'], SQUARE_PIVOTS + [(21, 4)])
    assert sp.expand(odd['determinant'] - b**9*(b+1)*p) == 0


if __name__ == '__main__':
    source.verify_normalization()
    for name in ('linear', 'square'):
        verify_chart(name)
        print(f'{name} complete scalar quadratic specialization strata PASS')
