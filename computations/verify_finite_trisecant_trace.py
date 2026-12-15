"""Five-bracket orbit differential over QQ and a four-slot modular control."""
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sp

from verify_quintic_failure_divisors import common_quadric_data, edge, mat, p, reduced, two


def unit(n, i, j):
    a = sp.zeros(n)
    a[i, j] = 1
    return a


def rank(values):
    return sp.Matrix.hstack(*(a.reshape(len(a), 1) for a in values)).to_DM().rank()


def bracket_orbit():
    x, y, a, b = sp.symbols("x y a b")
    expr = sp.expand((x-y)*(x-a)*(x-b)*(y-a)*(y-b))
    f = sp.Matrix(12, 12, lambda i, j: expr.coeff(x, i//3).coeff(y, j//3)
                  .coeff(a, i % 3).coeff(b, j % 3))
    mul = sp.Matrix(6, 12, lambda i, j: int(j//3+j % 3 == i))
    assert f + f.T == sp.zeros(12) and mul*f == sp.zeros(6, 12)
    assert mul.rank() == f.rank() == 6
    k = mul.T
    forms = (sp.kronecker_product(unit(4, i, j)-unit(4, j, i), unit(3, u, v)+unit(3, v, u))
             for i, j in combinations(range(4), 2)
             for u, v in combinations_with_replacement(range(3), 2))
    gl = [sp.kronecker_product(unit(4, i, j), sp.eye(3))
          for i in range(4) for j in range(4)]
    gl += [sp.kronecker_product(sp.eye(4), unit(3, i, j))
           for i in range(3) for j in range(3)]
    assert rank(k.T*d*k for d in forms) == 15
    assert rank(d*f+f*d.T for d in gl) == 21
    print("QQ: bracket rank 6, restriction 15, orbit 21")


def middle(a, b):
    # U tensor Sym^2 V tensor W. The last block multiplies by v_0.
    eye = np.eye(4, dtype=int)
    pairs = list(combinations_with_replacement(range(4), 2))
    mul = np.array([[[tuple(sorted((i, j))) == pair for pair in pairs]
                     for j in range(4)] for i in range(4)], dtype=int)
    left = np.einsum("rij,jlt,km->rlmitk", a, mul, eye).reshape(-1, 160)
    right = np.einsum("rjk,jlt,im->rlmitk", b, mul, eye).reshape(-1, 160)
    rows = np.vstack([left, right])
    extra = np.einsum("im,jt,kn->mjnitk", eye, mul[:, 0], eye).reshape(-1, 160)
    return mat(rows).rank(), mat(np.vstack([rows, extra])).rank()


def control():
    old = two.p
    try:
        two.p = p
        assert p == 1009
        w = reduced(common_quadric_data()[0]).reshape([4]*4)
        sides = [edge(w, w[None], i)[0] for i in range(4)]
        ranks = [middle(sides[i], sides[(i+1) % 4]) for i in range(4)]
        assert ranks == [(140, 159)] + [(140, 160)]*3
        print("F1009: middle presentations and added columns", ranks)
    finally:
        two.p = old


if __name__ == "__main__":
    bracket_orbit()
    control()
