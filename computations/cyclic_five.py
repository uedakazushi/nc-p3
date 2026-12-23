"""Recognize the symmetric AS locus with finite stabilizer divisible by five.

The input is an unmarked rational 6 by 16 relation matrix. The parameter is
computed inside a finite algebra. No splitting field or choice of eigenbasis
is needed. See sections/cyclic_five_classes.tex.
"""
from __future__ import annotations

import argparse
from itertools import combinations, permutations
import json
from pathlib import Path

from flint import fmpq, fmpq_poly
from sympy import Matrix, eye, kronecker_product

from edge_comparison import RATIONAL, _dimension, _inner
from edge_etale import _symmetrizers, finite_maps
from edge_field import I, ONE, ZERO
from edge_sites import load_rows


class Outside(ValueError):
    """The given six-plane belongs to none of the AS orbits in this chart."""


def _symmetric(rows):
    lines = _symmetrizers(_inner(rows))
    if len(lines) != 1 or not lines[0].det():
        raise Outside('no unique invertible symmetrizer')
    return rows*kronecker_product(lines[0], eye(4)).T


def _web(rows):
    basis = eye(16)
    alternating = Matrix.vstack(*(basis[4*i+j, :]-basis[4*j+i, :] for i, j in combinations(I, 2)))
    forms = rows.col_join(alternating).nullspace()
    assert len(forms) == 4
    return [{divmod(i, 4): fmpq(int(c.p), int(c.q)) for i, c in enumerate(q) if c}
            for q in forms]


def _trace(g):
    return sum((g[5*i] for i in I), ZERO)


def _matrix_product(g, h, p):
    return [sum((g[4*i+k]*h[4*k+j] for k in I), ZERO) % p for i in I for j in I]


def _order_five(record):
    """Restrict to eigenvalues proportional to all four primitive fifth roots."""
    def poly(entries):
        return fmpq_poly([fmpq(x) for x in entries])

    p = poly(record['polynomial'])
    g = list(map(poly, record['left']))
    k = -_trace(g)
    p //= p.gcd(k)
    # Newton sums of g/k are -1 for powers 1,2,3,4.
    power = g
    for i in range(2, 5):
        if not p.degree():
            break
        power = _matrix_product(power, g, p)
        p = p.gcd(_trace(power)+k**i)
    if not p.degree():
        raise Outside('no element with four distinct weights of order five')
    gcd, inv, _ = k.xgcd(p)
    assert gcd == 1
    return [x*inv % p for x in g], p


def _determinant(rows, p):
    det = ZERO
    for perm in permutations(I):
        term = ONE
        for i in I:
            term = (term*rows[i][perm[i]]) % p
        det += (-1)**sum(perm[i] > perm[j] for i, j in combinations(I, 2))*term
    return det


def _parameters(forms, g, p):
    def step(v):
        return [sum((g[4*i+j]*v[j] for j in I), ZERO) % p for i in I]

    def values(v, w):
        return [sum((c*v[i]*w[j] for (i, j), c in q.items()), ZERO) % p for q in forms]

    for t in range(12*p.degree()+1):
        orbit = [[ONE*t**i for i in I]]
        for _ in range(4):
            orbit.append(step(orbit[-1]))
        square, mixed = [], []
        for i in I:
            pairs = [values(orbit[(i+j) % 5], orbit[(i-j) % 5]) for j in range(5)]
            diag = [sum(col, ZERO)/5 for col in zip(*pairs)]
            square.append(diag)
            mixed.append([a-b for a, b in zip(diag, pairs[0])])
        den = _determinant(square, p)
        gcd, inv, _ = den.xgcd(p)
        if gcd == 1:
            return (_determinant(mixed, p)*inv) % p
    raise Outside('the four diagonal coefficients do not span')


def recognize(rows):
    if rows.shape != (6, 16) or not all(x.is_Rational for x in rows) or rows.rank() != 6:
        raise ValueError('Expected a rational six by sixteen matrix of rank six')
    symmetric = _symmetric(rows)
    edge = _inner(symmetric)
    # These checks require no AS hypothesis. Symmetry forces both projective
    # factors to coincide and the orbit rank test gives a finite reduced group.
    if _dimension(edge) != 30:
        raise Outside('positive-dimensional stabilizer')
    space = [[ONE if i == j else ZERO for i in range(16)] for j in range(16)]
    group = finite_maps(edge, edge, RATIONAL, space, space)
    if group.count not in (5, 20, 120):
        raise Outside('group order')
    g, p = _order_five(group.record())
    s = _parameters(_web(symmetric), g, p)
    if s.degree() > 0 or s == 1:
        raise Outside('inconsistent parameter or singular complete intersection')
    s = s[0]
    order = 5 if not s else 120 if s in (16, fmpq(-16, 9)) else 20
    if group.count != order or p.degree() != (24 if order == 120 else 4):
        raise ArithmeticError('Unexpected order for the recovered parameter')
    return dict(cyclic_five_as=True, parameter=str(s), indexed_projective_order=order,
                projective_group={5: 'C5', 20: 'C5:C4', 120: 'S5'}[order],
                order_five_elements=p.degree(), graded_classes=7 if order == 120 else 5,
                linear_lift=s != fmpq(-16, 9), stable=bool(s), minimum_period=1,
                site_lengths=[20] if not s else [2]*10 if s == -4 else [1]*20,
                components=['B'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('edge', type=Path)
    args = parser.parse_args()
    try:
        out = recognize(load_rows(args.edge))
    except Outside as exc:
        out = dict(cyclic_five_as=False, failed_test=str(exc))
    except (OSError, KeyError, TypeError, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    print(json.dumps(out))


if __name__ == '__main__':
    main()
