#!/usr/bin/env python3
"""Compute the fixed-mark minors on a quantum coordinate line, before quotient."""
from itertools import combinations
from sympy import Add, Matrix, cancel, eye, kronecker_product, symbols, zeros

s, a, b, c = symbols('s a b c')


def reduce_units(m):
    """Split all invertible Laurent monomial pivots by elementary operations."""
    rows = [dict() for _ in range(m.rows)]
    for (i, j), value in m.todok().items():
        rows[i][j] = value
    rank = 0
    while True:
        choices = [(len(row), i, j) for i, row in enumerate(rows)
                   for j, x in row.items()
                   if not x.has(s) and not x.has(Add)]
        if not choices:
            return rank, [x for row in rows for x in row.values()]
        _, i, j = min(choices)
        base = rows.pop(i)
        p = base.pop(j)
        assert cancel(p.subs({a: 1, b: 1, c: 1})) != 0
        for row in rows:
            t = row.pop(j, 0)
            if t:
                for col, x in base.items():
                    y = cancel(row.get(col, 0) - t*x/p)
                    if y:
                        row[col] = y
                    else:
                        row.pop(col, None)
        rank += 1


def fixed_line():
    # R has columns ij - q_ij ji. The two evaluations are (1,s,0,0).
    R = zeros(16, 6)
    for j, ((i, k), q) in enumerate(zip(combinations(range(4), 2), (1, 1, 1, a, b, c))):
        R[4*i+k, j] = 1
        R[4*k+i, j] = -q
    E = eye(6)
    D1 = R * Matrix.hstack(E[:, 3]-s*E[:, 1], E[:, 4]-s*E[:, 2], E[:, 5])
    D2 = R * Matrix.hstack(E[:, 3]-s*a*E[:, 1], E[:, 4]-s*b*E[:, 2], E[:, 5])
    p = Matrix([[1, s, 0, 0]])
    assert kronecker_product(p, eye(4))*D1 == zeros(4, 3)
    assert kronecker_product(eye(4), p)*D2 == zeros(4, 3)
    L = Matrix(12, 3, lambda r, j: D2[4*(r % 4)+j+1, r//4])
    M = Matrix(12, 3, lambda r, j: D1[4*(j+1)+r//3, r % 3])

    def quotient(image):
        pivots = next(inds for inds in combinations(range(12), 3)
                      if image[list(inds), :].det().subs(s, 0) != 0)
        P = eye(12)[list(pivots), :]
        A = P*image
        assert not A.det().has(s) and not A.det().has(Add)
        rest = [i for i in range(12) if i not in pivots]
        return (eye(12)-image*A.inv()*P)[rest, :]

    mat = kronecker_product(quotient(L), quotient(M))*kronecker_product(eye(3), R, eye(3))
    assert mat.shape == (81, 54)
    rank, tail = reduce_units(mat)
    assert rank == 47
    # After those pivots, the maximal minors generate the ideal of entries.
    # Compare ideals over Q[s,a^±1,b^±1,c^±1], using one explicit unit multiple.
    target = s*(a*b-1)
    assert tail and any(cancel(x*b*c-target) == 0 for x in tail)
    for x in tail:
        _, denominator = cancel(x/target).as_numer_denom()
        assert not denominator.has(s, Add)
    print("PASS: 47 unit pivots, rank 48 ideal (s*(a*b-1)).")


if __name__ == '__main__':
    assert __debug__
    fixed_line()
