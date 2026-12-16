"""Second derivative of the degree-twelve determinant at the alternating edge.

An integral transverse chart and 1036 evaluations over F_1009 witness
the lower bound 1035 in characteristic zero. No rank upper bound is
inferred by reduction. Run with requirements-symbolic.txt installed.
"""
from itertools import combinations, combinations_with_replacement
from random import Random

from flint import nmod_mat
import numpy as np

P = 1009


def mod(m):
    return nmod_mat(m.tolist(), P)


def chart():
    pairs = list(combinations(range(4), 2))
    squares = list(combinations_with_replacement(range(4), 2))
    w = np.zeros((6, 4, 4), dtype=np.int64)
    h = np.zeros((60, 6, 4, 4), dtype=np.int64)
    for r, (i, j) in enumerate(pairs):
        w[r, i, j], w[r, j, i] = 1, -1
        for s, (k, l) in enumerate(squares):
            h[10*r+s, r, k, l] = h[10*r+s, r, l, k] = 1
    # Twice the symmetric part of w_r times each matrix unit on the right.
    v = w @ np.eye(16, dtype=np.int64).reshape(16, 1, 4, 4)
    v = v + v.transpose(0, 1, 3, 2)
    orbit = mod(np.stack([v[:, r, i, j] for r in range(6)
                          for i, j in squares], axis=1))
    echelon, rank = orbit.rref()
    assert rank == 15
    pivots = [next(j for j in range(60) if echelon[i, j]) for i in range(rank)]
    assert pivots == list(range(7)) + list(range(10, 14)) + list(range(20, 24))
    return w, np.delete(h, pivots, axis=0)


def evaluation(t, w):
    # t[i,j] is x_i or y_i. Stack three 4 by 12 rows of blocks.
    return np.einsum('ijk,...lkm->...imjl', t, w).reshape(*w.shape[:-3], 12, 12)


def hessian(seed, w, directions):
    rng = Random(seed)
    for _ in range(32):
        t = np.array([rng.randrange(P) for _ in range(24)], dtype=np.int64).reshape(3, 2, 4)
        m = mod(evaluation(t, w))
        if m.det():
            break
    else:
        raise AssertionError(seed)
    # Integer matrix products before reduction have absolute value
    # at most 144*(P-1)^2. Each direction has entries 0 or 1.
    b = np.array(m.inv().tolist(), dtype=np.int64) @ evaluation(t, directions) % P
    assert not (b.trace(axis1=1, axis2=2) % P).any()
    # Minus the Hessian divided by the constant determinant.
    c = b.reshape(45, 144) @ b.transpose(0, 2, 1).reshape(45, 144).T % P
    return c[np.triu_indices(45)]


def main():
    w, directions = chart()
    rows = np.array([hessian(i, w, directions) for i in range(1036)])
    differences = mod(rows[1:] - rows[0])
    assert differences.rank() == 1035
    print('F_1009: outer tangent 15, slice 45, projective Hessian rank 1035')


if __name__ == '__main__':
    main()
