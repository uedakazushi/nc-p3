"""Exact determinant pencils in eight and twelve letters on y^2=x^3-25x.

The marks occur in opposite pairs. The sum of the marks is zero.
Use the four bundles dO, (d-1)O+T for the three nonzero 2-torsion points
T and one bundle of the same degree outside the four branch values.
"""

from functools import cache
from itertools import combinations
from math import comb, lcm

from flint import fmpz_mat
import sympy as sp


@cache
def point(i):
    if i == 0:
        raise ValueError('The identity is outside the affine chart')
    if i < 0:
        x, y = point(-i)
        return x, -y
    if i == 1:
        return sp.Integer(-4), sp.Integer(6)
    x, y = point(i-1)
    a = (3*x*x-25)/(2*y) if i == 2 else (y-6)/(x+4)
    u = a*a-x+4
    v = a*(x-u)-y
    assert v*v == u**3-25*u
    return u, v


def marks(d):
    return [point(j) for i in range(1, d+1) for j in (i, -i)]


def basis(x, y, m):
    return [x**a for a in range(1+m//2)]+[y*x**a for a in range((m-1)//2)]


def evaluate(d, q):
    if d < 4:
        raise ValueError('Use at least eight marks')
    E = []
    for x, y in marks(d):
        if q is None:
            row = basis(x, y, d)
        else:
            u, v = q
            row = basis(x, y, d-1)+[(y+v)/(x-u)]
        scale = lcm(*(int(t.q) for t in row))
        E.append([int(scale*t) for t in row])
    return E


def plucker_products(E):
    """Coefficients up to fixed signs for the two complementary minors."""
    d = len(E[0])
    sets = list(combinations(range(2*d), d))
    minors = [int(fmpz_mat([E[i] for i in a]).det()) for a in sets]
    # Complementation reverses lexicographic order.
    return [x*y for x, y in zip(minors, reversed(minors))]


def corank(E, values):
    F = sp.Matrix(E)
    return len(E)-F.row_join(sp.diag(*values)*F).rank()


def quadratic_rank(E, values):
    """Compute the rank of the transverse quadric via two kernels."""
    F = sp.Matrix(E)
    A = F.row_join(sp.diag(*values)*F)
    left, right = A.T.nullspace(), A.nullspace()
    assert len(left) == len(right) == 2
    d = F.cols
    rows = [sp.diag(*x)*F*y[d:, :] for x in left for y in right]
    B = sp.Matrix.hstack(*rows)
    D = sp.Matrix([[0, 0, 0, 1], [0, 0, -1, 0],
                   [0, -1, 0, 0], [1, 0, 0, 0]])
    return (B*D*B.T).rank()


@cache
def pencil(d):
    p = marks(d)
    choices = [None, (-5, 0), (0, 0), (5, 0), point(d+1)]
    mats = [evaluate(d, t) for t in choices]
    C = fmpz_mat([plucker_products(E) for E in mats])
    assert C.ncols() == comb(2*d, d) and C.rank() == 2
    # Distinct members can be distinguished by two suitable coefficients.
    cols = [(int(C[0, j]), int(C[1, j])) for j in range(C.ncols())]
    a = next(j for j, col in enumerate(cols) if any(col))
    b = next(j for j, (x, y) in enumerate(cols) if x*cols[a][1]-y*cols[a][0])
    lines = [(int(C[i, a]), int(C[i, b])) for i in range(C.nrows())]
    assert all(x*v != y*u for (x, y), (u, v) in combinations(lines, 2))
    vals = [x if d == 4 else x*x+y for x, y in p]
    ranks = tuple(quadratic_rank(E, vals) for E in mats)
    orders = tuple(corank(E, [x for x, y in p]) for E in mats)
    return C.ncols(), C.rank(), ranks, orders


def secant_degree(n, k):
    if not 0 < 2*k < n:
        raise ValueError('The secant is required to be proper')
    return comb(n-k, k)+comb(n-k-1, k-1)


def main():
    for d in (4, 6):
        print('marks, coefficients, span, quadratic ranks, coranks', 2*d, *pencil(d))
    print('odd and even multiplicities',
          [(secant_degree(2*k+1, k), secant_degree(2*k+2, k)) for k in range(1, 7)])


if __name__ == '__main__':
    main()
