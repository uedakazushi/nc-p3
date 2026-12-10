#!/usr/bin/env python3
"""A resonant order-four half-period certificate from supplied rational relations.

Input: six rational 16-entry relations and optional prime (default 97).
The complete 480-equation highest line is recovered; no source coefficients
are stored. All-degree AS and source irreducibility are separate inputs.
The manuscript proves closure membership from the exact relative derivative.
"""
import argparse
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import sympy as s

from verify_external_relation_families import K as FIELD, mat, null, top_equations
from verify_external_finite_window import certificate as finite_certificate

WORDS = list(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}


def blocks(a, b, c, d):
    return a.row_join(b).col_join(c.row_join(d))


def verify_universal_transfer():
    h0, h1, h2, j0, j1, j2, q, scalar = s.symbols('h0 h1 h2 j0 j1 j2 q scalar', nonzero=True)
    h = [h0, h1, h2, (q+h1*h2)/h0]
    j = [j0, j1, j2, (q+j1*j2)/j0]
    B = s.Matrix(4, 4, lambda a, b: int(b == 2*(a % 2)+a//2))
    C = s.Matrix(4, 4, lambda a, b: int(a+b == 3))
    K = s.diag(1, -1, -1, 1)*C
    I, Z = s.eye(4), s.zeros(4)
    H, J = s.diag(*h)*C*B, s.diag(*j)*B
    t = (h0*h[3]-j0*j[3])/scalar
    F = (blocks(I, Z, -scalar*K, I)*blocks(Z, J.T.inv(), -J, Z)
         *blocks(I, Z, t*K, I)*blocks(Z, H.inv(), H.T, Z)).applyfunc(s.factor)
    omega = blocks(Z, I, -I, Z)
    assert (F**2-s.eye(8)).applyfunc(s.factor) == s.zeros(8)
    assert (F.T*omega*F+omega).applyfunc(s.factor) == s.zeros(8)


def verify(data):
    verify_universal_transfer()
    relations = s.Matrix(data['relations']).applyfunc(s.sympify)
    assert relations.shape == (6, 16)
    assert all(v.is_Rational for v in relations)
    r = mat(relations.tolist())
    assert r.rank() == 6
    equations = top_equations(null(r).to_Matrix())
    top = null(equations)
    assert equations.shape == (480, 256) and top.shape == (256, 1)
    w = [FIELD.to_sympy(row[0]) for row in top.to_list()]
    scale = next(v for v in w if v)
    w = [s.cancel(v/scale) for v in w]
    assert all(v.is_Rational for v in w)
    assert (equations*mat([[v] for v in w])).is_zero_matrix
    nu = [1, 1, -1, -1]
    assert all(w[INDEX[q[-1:]+q[:-1]]] == -nu[q[-1]]*v
               for q, v in zip(WORDS, w))
    prime = data.get('prime', 97)
    reduced = [int(v.p)*pow(int(v.q), -1, prime) % prime for v in w]
    finite = finite_certificate({'prime': prime, 'tensor': reduced})
    assert finite['opposite_rank_lower_bound'] == 16
    assert finite['affine_tangent_dimension_upper_bound'] == 76
    assert finite['affine_orbit_dimension_lower_bound'] == 61

    # Fixed, invertible slot change; preserve all 256 coefficients.
    permutation = (1, 0, 2, 3)
    w = [w[INDEX[a, permutation[b], c, permutation[d]]]
         for a, b, c, d in WORDS]
    m = s.Matrix(16, 16, w)
    n = s.Matrix(16, 16, [nu[c]*w[INDEX[c, b, a, d]]
                         for a, b, c, d in WORDS])
    for a, b, c, d in WORDS:
        assert m[4*a+b, 4*c+d] == nu[a]*nu[b]*m[4*c+d, 4*a+b]
        if nu[a]*nu[b] != nu[c]*nu[d]:
            assert not m[4*a+b, 4*c+d]
    assert m.rank() == n.rank() == 6
    pos, neg = [0, 1, 4, 5], [10, 11, 14, 15]
    left, right = [2, 3, 6, 7], [8, 9, 12, 13]
    S, T, H, J = m[pos, pos], m[neg, neg], m[pos, neg], n[pos, neg]
    B = s.Matrix(4, 4, lambda a, b: int(b == 2*(a % 2)+a//2))
    C = s.Matrix(4, 4, lambda a, b: int(a+b == 3))
    K = s.diag(1, -1, -1, 1)*C
    I, Z = s.eye(4), s.zeros(4)
    h = [(H*B*C)[a, a] for a in range(4)]
    j = [(J*B)[a, a] for a in range(4)]
    assert H == s.diag(*h)*C*B and J == s.diag(*j)*B
    assert all(h+j)
    alpha, beta = m[left[0], left[3]], m[right[0], right[3]]
    wedge = s.zeros(4); wedge[0, 3], wedge[3, 0] = 1, -1
    assert m[left, left] == alpha*wedge and m[right, right] == beta*wedge
    q = alpha*beta
    assert q and h[0]*h[3]-h[1]*h[2] == j[0]*j[3]-j[1]*j[2] == q
    scalar = S[1, 2]-S[0, 3]
    assert scalar and T[1, 2]-T[0, 3] == 0
    assert h[0]*h[3]-j[0]*j[3] == 0
    assert S.det() and (S+scalar*K).det()
    assert n[pos, pos] == S+scalar*K
    assert n[neg, neg] == -T
    assert T == H.T*S.inv()*H == -J.T*(S+scalar*K).inv()*J

    def transfer(first, second, t):
        return (blocks(I, Z, -scalar*K, I)*blocks(Z, second.T.inv(), -second, Z)
                *blocks(I, Z, t*K, I)*blocks(Z, first.inv(), first.T, Z))
    F = transfer(H, J, s.S.Zero)
    omega = blocks(Z, I, -I, Z)
    assert F**2 == s.eye(8) and F.T*omega*F == -omega
    graph = I.col_join(S)
    restriction = F[:4, :]*graph
    assert F*graph == graph*restriction
    assert (restriction-I).rank() == (restriction+I).rank() == 2
    assert (F-s.eye(8)).rank() == (F+s.eye(8)).rank() == 4

    pairs = list(combinations_with_replacement(range(4), 2))
    variables = s.symbols('x0:10'); X = s.zeros(4)
    for (a, b), v in zip(pairs, variables):
        X[a, b] = X[b, a] = v
    tangent = F[4:, 4:]*X-X*restriction-S*F[:4, 4:]*X
    A = s.linear_eq_to_matrix(list(tangent), variables)[0]
    kernel = A.nullspace(); assert len(kernel) == 4
    dT = -H.T*S.inv()*X*S.inv()*H
    derivative = s.Matrix([[s.diff(dT[1, 2]-dT[0, 3], v) for v in variables]])
    values = [s.factor((derivative*v)[0]) for v in kernel]
    assert any(values) and A.col_join(derivative).rank() == A.rank()+1

    # Two independent multiplier directions, both with fixed determinant q.
    u, v = s.symbols('u v')
    hh = [h[0], h[1], h[2]+u, h[3]+h[1]*u/h[0]]
    jj = [j[0], j[1], j[2]+v, j[3]+j[1]*v/j[0]]
    t = (hh[0]*hh[3]-jj[0]*jj[3])/scalar
    family = transfer(s.diag(*hh)*C*B, s.diag(*jj)*B, t).applyfunc(s.factor)
    assert (family**2-s.eye(8)).applyfunc(s.factor) == s.zeros(8)
    assert (family.T*omega*family+omega).applyfunc(s.factor) == s.zeros(8)
    assert s.diff(t, u) and s.diff(t, v)
    return {'status': 'PASS', 'top_intersection_dimension': 1,
            'all_256_twisted_rotation': True, 'finite_window': finite,
            'scalar_deltaS': str(scalar), 'alpha_beta': str(q),
            'det_S': str(S.det()), 'det_Sgamma': str((S+scalar*K).det()),
            'resonant_deltaT_and_multiplier_difference': [0, 0],
            'graph_eigen_dimensions': [2, 2], 'relative_grassmann_tangent_dimension': 4,
            'deltaT_derivative_on_exact_kernel': list(map(str, values)),
            'two_parameter_involution_and_antisymplectic_identity': True,
            'scope': 'Exact boundary transversality and checked finite reduction. '
                     'All-degree AS, source irreducibility and closure argument are separate.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(verify(json.loads(Path(args.input).read_text())), indent=2))
