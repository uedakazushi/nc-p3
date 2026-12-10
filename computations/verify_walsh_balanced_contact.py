#!/usr/bin/env python3
"""A public Walsh point in the balanced scalar-minus source closure.

All coefficients are derived from the public Walsh construction. The exact
source-recognition test is over Q(sqrt(6)); no private source tensor or table
is included. The all-degree AS input is the Walsh signed-square theorem.
The external zero-cross confluence and the already proved smoothness of
this Walsh point are separate manuscript inputs, not inferred from ranks.
"""
import json
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix as DM

from verify_four_fixed_walsh_anchor import tensor, positive_fold, WORDS, INDEX


def certificate():
    field = s.QQ.algebraic_field(s.sqrt(6))

    def exact(value):
        return field.to_sympy(field.from_sympy(s.expand(value)))

    def rank(matrix):
        return DM.from_Matrix(matrix).convert_to(field).rank()

    original, _ = tensor()
    folded = positive_fold(original)
    gauge = s.Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                      [0, 0, s.sqrt(6)/6, s.Rational(1, 2)],
                      [0, 0, -s.sqrt(6)/6, s.Rational(1, 2)]])
    assert exact(gauge.det()) == s.sqrt(6)/6
    w = folded
    for slot in range(4):
        w = [exact(sum(gauge[q[slot], j]*w[INDEX[q[:slot]+(j,)+q[slot+1:]]]
                       for j in range(4))) for q in WORDS]
    assert all(w[INDEX[q]] == w[INDEX[q[1:]+q[:1]]] for q in WORDS)
    m = s.Matrix(16, 16, w)
    assert rank(m) == 6
    symmetrizer = s.Matrix(16, 16, lambda i, j:
        s.Rational(int(i == j)+int(4*(i % 4)+i//4 == j), 2))
    c = (symmetrizer*m*symmetrizer).applyfunc(exact)
    assert rank(c) == 6
    # The symmetric projection is injective on the six relation directions.
    assert rank(symmetrizer*m) == 6
    anti = s.zeros(16, 6)
    for j, (a, b) in enumerate(combinations(range(4), 2)):
        anti[4*a+b, j], anti[4*b+a, j] = 1, -1
    assert rank(symmetrizer*m*anti) == 5

    # Six symmetric forms: xp,xq,yp,yq,pq and
    # Q6 = -2 sqrt(6) xy + p^2 + q^2 (off-diagonal entries have no halves).
    forms = []
    for a, b in [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        f = s.zeros(4)
        f[a, b] = f[b, a] = 1
        forms.append(f)
    last = s.Matrix([[0, -s.sqrt(6), 0, 0], [-s.sqrt(6), 0, 0, 0],
                     [0, 0, 1, 0], [0, 0, 0, 1]])
    forms.append(last)
    basis = s.Matrix.hstack(*(s.Matrix(list(f)) for f in forms))
    pivots = list(DM.from_Matrix(basis.T).convert_to(field).rref()[1])
    assert len(pivots) == 6
    pivot_inverse = basis[pivots, :].inv()
    gram = (pivot_inverse*c.extract(pivots, pivots)*pivot_inverse.T).applyfunc(exact)
    assert (basis*gram*basis.T-c).applyfunc(exact) == s.zeros(16)
    assert gram == gram.T
    assert list(gram[5, :]) == [0, 0, 0, 0, 0, s.Rational(1, 8)]
    assert last[:2, :2].det() == -6 and last[2:, 2:].det() == 1

    # Recover and verify the complete odd summand, fixing scalar ambiguity
    # by assigning the repeated eigenvalue zero. Its two other eigenvalues
    # have ratio -3. This also checks the signs in the source convention.
    odd_operator = -s.sqrt(6)*s.diag(0, 0, 1, -3)/32
    assert rank(odd_operator+s.sqrt(6)*s.eye(4)/32) == 3
    for q in WORDS:
        a, b, d, e = q
        odd = s.LeviCivita(*q)*sum((-1)**j*odd_operator[q[j], q[j]]
                                         for j in range(4))
        reconstructed = (c[4*a+b, 4*d+e]+c[4*a+e, 4*b+d]
                         -c[4*a+d, 4*b+e]+odd)
        assert exact(reconstructed-w[INDEX[q]]) == 0
    return {
        'status': 'PASS', 'coefficient_field': 'Q(sqrt(6))',
        'construction': 'public Walsh anchor, positive fold, common gauge',
        'cyclic_sign': 1, 'usual_Nakayama': '-I',
        'relation_rank': 6, 'commutator_dimension': 0, 'mixed_rank': 5,
        'odd_operator': list(map(str, odd_operator.diagonal())),
        'normalized_eigenvalues': [0, 0, 1, -3],
        'sixth_form_blocks_determinants': [-6, 1],
        'four_mixed_pairings': [0]*4, 'cross_pairing': 0,
        'self_pairing': '1/8', 'gram': [[str(v) for v in row] for row in gram.tolist()],
        'all_256_reconstruction_identities': True,
        'scope': 'Exact recognition in the all-AS zero-cross confluence locus. '
                 'AS, source-closure containment and ambient uniqueness use the cited theorems.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
