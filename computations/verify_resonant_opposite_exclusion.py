#!/usr/bin/env python3
"""Exact opposite-kernel certificates for resonant Q exclusions.

B is normalized by C=1 on C!=0 and q=Y/2.  The paper uses two proper
incidence conditions: a rank-at-most-two kernel pencil, and a length-two
subscheme of the Segre rank-one locus in the opposite kernel.  This code
verifies their algebraic inputs; it does not prove Q membership on the
remaining locus Y=0,p*X*Z=0.
"""
import json
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_ore_resonant_double_pair import (
    A_ROOT, PARAMETERS, FIELD, WORDS, compact_formula, coefficient_reduce,
    field_scalar, field_expression, exact_matrix, ExactCut, cut,
)


def opposite_flatten(tensor):
    matrix = sp.zeros(16)
    for word, value in tensor.items():
        matrix[4*word[0]+word[2], 4*word[1]+word[3]] = value
    return matrix


def eliminate_field_units(matrix, parameters):
    rows = matrix.tolist()
    count = 0
    while rows and rows[0]:
        candidates = [(sp.count_ops(v), i, j, v) for i, row in enumerate(rows)
                      for j, v in enumerate(row) if v != 0 and
                      not set(parameters).intersection(v.free_symbols)]
        if not candidates:
            break
        _, i, j, pivot = min(candidates, key=lambda item: item[:3])
        inverse = field_expression(FIELD.one / field_scalar(pivot))
        rows[0], rows[i] = rows[i], rows[0]
        for row in rows:
            row[0], row[j] = row[j], row[0]
        rows = [[coefficient_reduce(rows[i][j]-rows[i][0]*inverse*rows[0][j])
                 for j in range(1, len(rows[0]))] for i in range(1, len(rows))]
        count += 1
    return count, sp.Matrix(rows)


def normalized_b_tensor():
    p, q, A, B, C, X, Y, Z = PARAMETERS
    return {word: coefficient_reduce(value.subs({C: 1, q: Y/2}))
            for word, value in compact_formula('B').items()}


def matrix_vector(matrix):
    return sp.Matrix(list(matrix))


def verify_b():
    a = A_ROOT
    p, q, A, B, C, X, Y, Z = PARAMETERS
    matrix = opposite_flatten(normalized_b_tensor())
    count, residual = eliminate_field_units(matrix, [p, X, Y, Z])
    assert count == 12 and residual.shape == (4, 4)
    assert {(i, j): sp.factor(residual[i, j]) for i, j in product(range(4), repeat=2)
            if residual[i, j] != 0} == {(1, 0): a**2*Y, (3, 1): a**2*Y}

    e = sp.zeros(4)
    e[0, 0] = 1
    b = sp.zeros(4)
    b[0, 3] = b[3, 0] = -p
    b[1, 2] = b[2, 1] = 1
    for vector in (e, b):
        assert all(coefficient_reduce(v) == 0 for v in matrix*matrix_vector(vector))
    left_b = b.copy()
    left_b[0, 3] = left_b[3, 0] = -p-a*Y
    for vector in (e, left_b):
        assert all(coefficient_reduce(v) == 0 for v in matrix.T*matrix_vector(vector))
    s, z = sp.symbols('s z')
    pencil = s*e+z*b
    left_pencil = s*e+z*left_b
    assert sp.expand(pencil.extract([0, 1, 2], [0, 1, 2]).det()) == -s*z**2
    assert sp.expand(pencil.det()-p**2*z**4) == 0
    assert sp.expand(left_pencil.det()-(p+a*Y)**2*z**4) == 0

    # At Y=0 the four displayed vectors are a full kernel basis, all parameters retained.
    kx = sp.zeros(4)
    kx[1, 1] = 1
    kx[0, 3], kx[3, 0] = a*X/2, -a*X/2
    ky = sp.zeros(4)
    ky[2, 2] = 1
    ky[0, 3], ky[3, 0] = -a**3*Z/2, a**3*Z/2
    for vector in (e, kx, b, ky):
        assert all(coefficient_reduce(v) == 0 for v in matrix.subs(Y, 0)*matrix_vector(vector))
    # The coordinate entries 00,11,12,22 prove basis independence without parameter division.
    frame = sp.Matrix.hstack(*(matrix_vector(v) for v in (e, kx, b, ky)))
    assert frame.extract([0, 5, 6, 10], [0, 1, 2, 3]).det() == 1

    t, v, w = sp.symbols('t v w')
    kernel_matrix = s*e+t*kx+v*b+w*ky
    ell = (a*X*t-a**3*Z*w)/2
    expected = sp.Matrix([[s, 0, 0, ell-p*v], [0, t, v, 0],
                          [0, v, w, 0], [-ell-p*v, 0, 0, 0]])
    assert kernel_matrix == expected
    # On the s=1 chart of the Segre intersection these minors force t=v=w=0.
    assert kernel_matrix.extract([0, 1], [0, 1]).det().subs(s, 1) == t
    assert kernel_matrix.extract([0, 1], [0, 2]).det().subs(s, 1) == v
    assert kernel_matrix.extract([0, 2], [0, 2]).det().subs(s, 1) == w
    assert kernel_matrix.subs({t: 0, v: 0, w: 0}) == s*e
    # For pXZ!=0, every other rank-one point would require v=0, tw=0, ell=0.
    # On t=0, ell=-a^3 Z w/2 forces w=0; on w=0, ell=a X t/2 forces t=0.
    assert ell.subs(t, 0) == -a**3*Z*w/2
    assert ell.subs(w, 0) == a*X*t/2
    return {'normalization': 'C=1,q=Y/2', 'opposite_rank': '14 if Y!=0; 12 if Y=0',
            'rank_certificate': '12 coefficient-field unit pivots and two residual entries a^2*Y',
            'Y_nonzero_kernel': 'span(E_uu,B), B_ut=B_tu=-p, B_xy=B_yx=1',
            'pencil_minor': '-s*z^2',
            'Y_nonzero_left_kernel': 'span(E_uu,B_left), B_left_ut=B_left_tu=-p-a*Y, B_left_xy=B_left_yx=1',
            'kernel_pencil_determinants': ['p^2*z^4', '(p+a*Y)^2*z^4'],
            'Y_zero_rank_one_scheme': 'exactly the reduced point [E_uu] when p*X*Z!=0',
            'necessary_Q_locus': 'Y=0 and p*X*Z=0; sufficiency not claimed'}


def verify_a_generic():
    a = A_ROOT
    p, q, A, B, C, X, Y, Z = PARAMETERS
    tensor = {word: coefficient_reduce(value.subs(q, 0))
              for word, value in compact_formula('A').items()}
    matrix = opposite_flatten(tensor)
    count, residual = eliminate_field_units(matrix, [p, A, B, C, X])
    assert count == 10 and residual.shape == (6, 6)
    assert all(residual[0, j] == residual[j, 0] == 0 for j in range(6))
    determinant = coefficient_reduce(residual[1:, 1:].det())
    assert sp.expand(determinant+16*a*A**3*X**2*p**3) == 0
    # Every A tensor contains at most one y, so the yy kernel vector always persists.
    assert all(matrix[i, 10] == 0 for i in range(16))
    return {'chart': 'A,q=0', 'opposite_rank': '15 when p*A*X!=0',
            'residual_determinant': '-16*a*A^3*X^2*p^3',
            'Q_excluded_open': 'p*A*X!=0', 'remaining_locus': 'p*A*X=0; not classified'}


def verify_a_b_bridge():
    """One common A/B point; its tangent rank suffices for component transfer."""
    p, q, A, B, C, X, Y, Z = PARAMETERS
    values = {p: 0, q: 0, A: 0, B: 0, C: 1, X: 1, Y: 0, Z: 0}
    tensors = [{word: coefficient_reduce(value.subs(values))
                for word, value in compact_formula(chart).items()} for chart in ('A', 'B')]
    assert all(tensors[0].get(word, 0) == tensors[1].get(word, 0) for word in WORDS)
    tensor = tensors[0]
    rows = {}
    for side in range(2):
        equation = ExactCut(tensor, side)
        assert equation.residual(tensor).is_zero_matrix
        left = [[field_scalar(v) for v in equation.left.row(j)] for j in range(10)]
        right = [[field_scalar(v) for v in equation.right.row(j)] for j in range(16)]
        for i, j in product(range(10), repeat=2):
            row = {}
            for n, word in enumerate(WORDS):
                u, v = cut(word, side)
                value = left[i][u]*right[v][j]
                if value:
                    row[n] = value
            rows[100*side+10*i+j] = row
    jacobian = DomainMatrix(rows, (200, 256), FIELD)
    rank = len(jacobian.rref()[1])
    assert rank == 191
    return {'point': 'p=q=A=B=Y=Z=0,C=X=1', 'charts': 'A and B agree exactly',
            'schur_jacobian_rank': rank, 'ambient_projective_tangent': 255-rank,
            'use': 'A q=0 and B 2q=CY have a common point with tangent dimension64'}


def main():
    b = verify_b()
    a = verify_a_generic()
    bridge = verify_a_b_bridge()
    print(json.dumps({'status': 'PASS', 'coefficient_field': 'Q[a]/(a^4+1)',
                      'B': b, 'A': a, 'A_B_bridge': bridge,
                      'scope': 'Exact ranks, kernels, minors and reduced Segre-point certificate. Closed-incidence necessity and any positive Q-membership require the paper proof.'},
                     separators=(',', ':')))


if __name__ == '__main__':
    main()
