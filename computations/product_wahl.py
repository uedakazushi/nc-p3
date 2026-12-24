"""Normal sections from restricted Segre minors, over a prime field.

The first order equations come from contractions of two equal rows or
two equal columns against a triple. We use only necessary equations.
The parameterization of their kernel by constant vectors is checked
separately. No smoothness or genericity inference is made from the ranks.
"""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp
from flint import nmod_mat

from product_sections import POLAR, symmetric_forms

PAIRS = list(combinations(range(4), 2))
MINORS = list(product(PAIRS, repeat=2))


def right_kernel(matrix):
    m, n = matrix.nullspace()
    return [[int(m[i, j]) for j in range(n)] for i in range(m.nrows())]


def contractions():
    """List [(minor index, matrix entry, sign), ...] for each syzygy."""
    for reverse in (False, True):
        for pair, triple in product(PAIRS, combinations(range(4), 3)):
            for row in pair:
                terms = []
                for h, col in enumerate(triple):
                    other = triple[:h]+triple[h+1:]
                    minor = (other, pair) if reverse else (pair, other)
                    var = 4*col+row if reverse else 4*row+col
                    terms.append((MINORS.index(minor), var, (-1)**h))
                yield terms


def rank_test(forms, prime=1009):
    """Compute dimensions in the order (quadrics, constants, linear, ambient)."""
    if not sp.isprime(prime) or prime == 2:
        raise ValueError("choose an odd prime")
    if len(forms) != 5 or any(q.shape != (4, 4) or
                              any(not isinstance(x, sp.Integer) for x in q) for q in forms):
        raise ValueError("expected five integral four by four matrices")
    coords = right_kernel(nmod_mat([list(map(int, f)) for f in forms], prime))
    if len(coords[0]) != 11:
        raise ValueError("dependent linear section")
    n = 11
    degree_two = {p: i for i, p in enumerate(combinations_with_replacement(range(n), 2))}
    quadrics = []
    polar = []
    for (a, b), (c, d) in MINORS:
        row = [0]*len(degree_two)
        der = [[0]*16 for _ in range(n)]
        for x, y, sign in ((4*a+c, 4*b+d, 1), (4*a+d, 4*b+c, -1)):
            for i in range(n):
                der[i][x] += sign*coords[y][i]
                der[i][y] += sign*coords[x][i]
                for j in range(n):
                    row[degree_two[min(i, j), max(i, j)]] += sign*coords[x][i]*coords[y][j]
        quadrics.append(row)
        polar.extend(der)
    q = nmod_mat(quadrics, prime)
    if q.rank() != 36:
        raise ValueError("dependent quadrics")
    dual = right_kernel(q)
    # Dual rows p give the coefficients of x_ij times the unknown linear form
    # in Sym^2(U*) modulo all 36 restricted minors.
    multiplication = []
    for p in range(30):
        lifted = nmod_mat([[dual[degree_two[min(i, j), max(i, j)]][p] for j in range(n)]
                           for i in range(n)], prime)
        multiplication.append((nmod_mat(coords, prime)*lifted).tolist())
    constants, linear = [], []
    for rel in contractions():
        for i in range(n):
            row = [0]*36
            for m, k, sign in rel:
                row[m] = sign*coords[k][i]
            constants.append(row)
        for data in multiplication:
            row = [0]*(36*n)
            for m, k, sign in rel:
                row[m*n:(m+1)*n] = [sign*int(x) for x in data[k]]
            linear.append(row)
    test = nmod_mat(linear, prime)
    ambient = nmod_mat(polar, prime)
    if (test*ambient).rank():
        raise ArithmeticError("the first derivatives violate the syzygies")
    return (q.rank(), 36-nmod_mat(constants, prime).rank(), 36*n-test.rank(),
            ambient.rank())


if __name__ == "__main__":
    for p in (1009, 1013):
        print(p, rank_test([POLAR, *symmetric_forms()], p))
