#!/usr/bin/env python3
"""A public Walsh AS anchor with a four-fixed positive two-shift.

Constructed from the public Walsh formula; no external source data are used.
The all-degree AS conclusion uses the signed-square rank-two theorem, not
the finite-window computations made here.
"""
from itertools import product, combinations
import json
import sympy as s
from flint import nmod_mat

from verify_external_finite_window import certificate as finite_certificate
from verify_external_four_fixed_frame import verify as frame_certificate

WORDS = list(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}


def tensor():
    matrix = s.Matrix([[4*s.I/3, -s.Rational(4, 3), 0],
                       [0, -1, 1], [4*s.I/3, s.Rational(5, 3), 1]])
    gauges = [
        [-2*s.sqrt(6)*s.I/9, 16*s.I/9, 4*s.sqrt(6)*s.I/9, -8*s.I/9],
        [-s.sqrt(6)*s.I/4, 2*s.I, -s.sqrt(6)/2, 1],
        [s.sqrt(6)*s.I/4, 2*s.I, s.sqrt(6)/2, 1],
        [s.sqrt(6)/4, 2, s.sqrt(6)/2, 1],
    ]
    assert all(v for row in gauges for v in row)
    signed = s.Matrix(3, 3, lambda i, j:
        (-1)**(((int(i)+1) ^ (int(j)+1)).bit_count()) * matrix[i, j]**2)
    assert signed * s.ones(3, 1) == s.zeros(3, 1)
    assert s.ones(1, 3) * signed == s.zeros(1, 3)
    assert signed.rank() == 2
    assert all(any(matrix[i, j] for j in range(3)) for i in range(3))
    assert all(any(matrix[i, j] for i in range(3)) for j in range(3))
    w = [s.S.Zero] * 256
    for i, b, e in product(range(4), range(1, 4), range(1, 4)):
        q = (i, i ^ b, i ^ b ^ e, i ^ e)
        w[INDEX[q]] = s.simplify((-1)**((i >> 1)*((b ^ e) & 1))
            * matrix[b-1, e-1] / s.prod(gauges[j][q[j]] for j in range(4)))
    assert all(v.is_Rational for v in w)
    assert all(w[INDEX[q]] == w[INDEX[q[2:]+q[:2]]] for q in WORDS)
    assert all(not value for q, value in zip(WORDS, w)
               if any(q[j] == q[(j+1) % 4] for j in range(4)))
    m = s.Matrix(16, 16, w)
    n = s.Matrix(16, 16, [w[INDEX[c, b, a, d]] for a, b, c, d in WORDS])
    assert m.rank() == n.rank() == 6
    assert (m-n).rank() == 10 and m.col_join(n).rank() == 11
    h = []
    for a, c in combinations(range(4), 2):
        b, d = (j for j in range(4) if j not in (a, c))
        h.append((m-n)[4*a+b, 4*c+d] / s.LeviCivita(a, b, c, d))
    assert h == [2, 1, 1, 1, 1, 2]
    return w, signed


def positive_fold(w):
    """A usual positive-cyclic presentation (Nakayama -I, not CY)."""
    permutations = [(0, 1, 2, 3), (0, 1, 3, 2)]*2
    scales = [[-s.sqrt(6)/2, s.sqrt(6)/2, -s.Rational(3, 2), 1],
              [1, -1, -1, 1],
              [s.sqrt(6)/2, s.sqrt(6)/2, s.Rational(3, 2), 1],
              [1, 1, 1, 1]]
    folded = [s.simplify(w[INDEX[tuple(permutations[j][q[j]] for j in range(4))]]
                        * s.prod(scales[j][q[j]] for j in range(4))) for q in WORDS]
    assert all(folded[INDEX[q]] == folded[INDEX[q[1:]+q[:1]]] for q in WORDS)
    return folded


def certificate():
    w, signed = tensor()
    positive_fold(w)
    prime = 97
    reduced = [int(s.numer(v))*pow(int(s.denom(v)), -1, prime) % prime for v in w]
    data = {'prime': prime, 'tensor': reduced}
    finite = finite_certificate(data)
    frame = frame_certificate(data, {'tensor': list(map(str, w))}, 22)
    assert frame['positive_two_tangent_dimension'] == 38
    assert frame['four_fixed_frame_tangent_dimension'] == 14
    assert frame['exact_local_dimensions_mod_m2_m3_m4'] == [[1, 1, 1]]*4
    m = nmod_mat(16, 16, reduced, prime)
    n = nmod_mat(16, 16, [reduced[INDEX[c, b, a, d]] for a, b, c, d in WORDS], prime)
    equations = []
    for cut, reverse in ((m, False), (n, True)):
        kernel, dim = cut.nullspace()
        assert dim == 10
        for j, k in product(range(10), repeat=2):
            equations.append([int(kernel[4*(c if reverse else a)+b, j]
                                  * kernel[4*(a if reverse else c)+d, k])
                              for a, b, c, d in WORDS])
    negative = []
    for i, j in combinations(range(16), 2):
        column = [0]*256
        column[16*i+j], column[16*j+i] = 1, -1
        negative.append(column)
    assert 120-(nmod_mat(equations, prime)*nmod_mat(negative, prime).transpose()).rank() == 38
    return {'status': 'PASS', 'source': 'public Walsh formula only',
            'signed_square_matrix': [[str(v) for v in row] for row in signed.tolist()],
            'signed_square_rank': 2, 'difference_coefficients': [2, 1, 1, 1, 1, 2],
            'full_256_positive_cyclic_fold': True,
            'finite_window': finite, 'four_fixed_frame': frame,
            'positive_negative_tangent_dimensions_mod97': [38, 38],
            'scope': 'Walsh rank-two AS criterion is the all-degree input. Exact frame and finite-window checks; no C5bal/CP identification.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
