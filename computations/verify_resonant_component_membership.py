#!/usr/bin/env python3
"""Certificates for the exact resonant Ore membership loci.

Three exact anchor ranks over Q[a]/(a^4+1), and all-parameter diagonal
orbit contractions.  Smoothness propagation and positive Ore membership
are proved in thm:central-pbw-resonant-ore-membership, not inferred from
finite-degree tests for AS regularity.
"""
import json
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_ore_resonant_double_pair import (
    A_ROOT, PARAMETERS, FIELD, WORDS, PAIRS, compact_formula,
    coefficient_reduce, field_scalar, ExactCut, cut, flatten,
)
from verify_resonant_period_two import clean, difference, diagonal, invol, red

a = A_ROOT
p, q, A, B, C, X, Y, Z = PARAMETERS
e = sp.Symbol('e', nonzero=True)


def tensor(chart, substitutions):
    return clean({word: value.subs(substitutions, simultaneous=True)
                  for word, value in compact_formula(chart).items()})


def anchor_rank(parameter):
    values = dict.fromkeys(PARAMETERS, 0)
    values.update({parameter: 1, X: 1})
    t = tensor('A', values)
    rows = {}
    for side in range(2):
        equation = ExactCut(t, side)
        assert equation.residual(t).is_zero_matrix
        left = [[field_scalar(v) for v in equation.left.row(j)] for j in range(10)]
        right = [[field_scalar(v) for v in equation.right.row(j)] for j in range(16)]
        for i, j in product(range(10), repeat=2):
            row = {}
            for n, word in enumerate(WORDS):
                u, v = cut(word, side)
                value = left[i][u] * right[v][j]
                if value:
                    row[n] = value
            rows[100*side+10*i+j] = row
    rank = len(DomainMatrix(rows, (200, 256), FIELD).rref()[1])
    assert rank == 191
    return {'F_coordinate': str(parameter), 'X': 1,
            'schur_rank': rank, 'projective_tangent': 255-rank}


def verify_contractions():
    # Coordinates are ordered (u,x,y,t); every action is divided by its
    # background volume character.  The normalized tensors extend to e=0.
    cases = [
        ('A', {q: 0}, [1, e, 1/e, e**2],
         {p: e**2*p, q: 0, B: e**2*B, C: e**4*C}),
        ('A', {q: 0, A: 0}, [1/e, 1, 1, e],
         {p: e**2*p, q: 0, A: 0, C: e**2*C}),
        ('A', {q: 0, A: 0, B: 0}, [1/e**2, 1/e, e, 1],
         {p: e**2*p, q: 0, A: 0, B: 0}),
        ('B', {q: C*Y/2}, [1/e**2, 1/e, e, 1],
         {p: e**2*p, q: C*Y*e**2/2, Y: e**2*Y, Z: e**4*Z}),
        ('B', {C: 0}, [1, e, e, 1],
         {C: 0, X: e**2*X, Y: e**2*Y, Z: e**2*Z}),
    ]
    for chart, source, weights, target in cases:
        original = tensor(chart, source)
        result = tensor(chart, target)
        assert not difference(diagonal(original, weights), result)
        for coefficient in result.values():
            assert sp.denom(sp.cancel(coefficient)).free_symbols.isdisjoint({e})
    # Nonzero endpoint coefficients normalize to 1 by explicit diagonals.
    for parameter in (A, B, C):
        source = dict.fromkeys(PARAMETERS, 0)
        source.update({parameter: parameter, X: X})
        # Use s=t=1, alpha^2=X^-1,
        # alpha*beta=F.  A common square root is allowed over kbar.
        z = sp.Symbol('z', nonzero=True)
        weights = [1, z, parameter/z, 1]
        expected = dict(source)
        expected.update({parameter: 1, X: z**2*X})
        assert not difference(diagonal(tensor('A', source), weights),
                              tensor('A', expected))
    # Exchange the two outer letters on the entire Y=0 boundary.
    source = tensor('B', {q: 0, Y: 0})
    target = tensor('B', {p: -p, q: 0, X: -a**2*Z, Y: 0, Z: a**2*X})
    assert not difference(invol(source), target)
    return {'A_limits': ['(A,0,0;X)', '(0,B,0;X)', '(0,0,C;X)'],
            'B_limit': '(p,q,C,X,Y,Z) -> (0,0,C,X,0,0)',
            'normalization': 'diag(1,z,F/z,1), z^2*X=1',
            'boundary_exchange': '(p,X,Z) -> (-p,-a^2*Z,a^2*X)'}


def verify_positive_relations():
    # The q=X=0 A tensor is the matrix Ore family even at a^4=-1.
    t = tensor('A', {q: 0, X: 0})
    relations = [
        {(3,0): 1, (0,3): -1},
        {(1,3): 1, (3,1): -a},
        {(2,3): 1, (3,2): -1/a},
        {(1,0): 1, (0,1): -a, (3,1): -a**2*p},
        {(2,0): 1, (0,2): -1/a, (3,2): p},
        {(2,1): 1, (1,2): -a**2,
         (0,0): -a**2*A, (0,3): -a**2*B, (3,3): -a**2*C},
    ]
    r = sp.Matrix([[red(rel.get(pair, 0))
                    for rel in relations] for pair in PAIRS])
    leading = [PAIRS.index(pair) for pair in [(3,0),(1,3),(2,3),(1,0),(2,0),(2,1)]]
    assert r[leading, :] == sp.eye(6)
    for side in range(2):
        m = flatten(t, side)
        assert all(coefficient_reduce(v) == 0 for v in m-r*m[leading, :])
        pivots = m[leading, :].subs({p: 0, A: 0, B: 0, C: 0}).rref()[1]
        determinant = red(m[leading, list(pivots)].det())
        assert determinant != 0 and determinant.free_symbols <= {a}
    return 'All-parameter two-cut images equal the six matrix Ore relations; unit leading block'


def main():
    contractions = verify_contractions()
    positive = verify_positive_relations()
    anchors = [anchor_rank(parameter) for parameter in (A, B, C)]
    print(json.dumps({'status': 'PASS', 'field': 'Q[a]/(a^4+1)',
                      'anchors': anchors, 'contractions': contractions,
                      'positive_relations': positive,
                      'scope': 'Exact inputs to the structural proof; no sampling-based all-point claim'},
                     separators=(',', ':')))


if __name__ == '__main__':
    main()
