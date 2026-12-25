"""Differentials of two Enriques webs over an elliptic pencil."""
from itertools import combinations_with_replacement, product

from sympy import Matrix, eye, zeros


PAIRS = list(combinations_with_replacement(range(4), 2))


def products(t, torsion):
    """Multiply sections of 4O or 3O+T into sections of 8O."""
    c, x, xx, xxx, xxxx, y, xy, xxy = eye(8).columnspace()
    q = xx + t*x - c
    r = xxx + t*xx - x
    s = xxxx + t*xxx - xx
    if torsion:
        return Matrix.hstack(x, xx, xy, y, xxx, xxy, xy, s, r, q)
    return Matrix.hstack(c, x, y, xx, xx, xy, xxx, r, xxy, xxxx)


def infinitesimal(a, b):
    """Action of e_ab on the symmetric square."""
    d = zeros(10)
    for k, (i, j) in enumerate(PAIRS):
        for u, v in [(i, j), (j, i)]:
            if u == b:
                d[PAIRS.index(tuple(sorted((a, v)))), k] += 1
    return d


def flatten(matrix):
    return matrix.reshape(matrix.rows * matrix.cols, 1)


def differential(t, graph, torsion):
    mu = products(t, torsion)
    derivative = products(t+1, torsion) - mu
    quotient = (-graph).row_join(eye(6))
    projection = quotient * mu
    web = Matrix.hstack(*projection.nullspace())
    assert web.shape == (10, 4)
    pencil = (mu * web)[:2, :]
    moves = [flatten(-quotient * derivative * web)]
    for h in eye(12).columnspace():
        moves.append(flatten(h.reshape(6, 2) * pencil))
    orbit = [flatten(projection * infinitesimal(i, j) * web)
             for i, j in product(range(4), repeat=2) if (i, j) != (3, 3)]
    return Matrix.hstack(*moves), Matrix.hstack(*orbit)


def example(t=1):
    graph = Matrix(6, 2, [pow(i, 7, 17) for i in range(1, 13)])
    a, b = differential(t, graph, False)
    c, d = differential(t, graph, True)
    return a.row_join(b).row_join(zeros(24, 15)).col_join(
        c.row_join(zeros(24, 15)).row_join(d))


if __name__ == "__main__":
    m = example()
    for a in [m[:24, :], m[24:, :]]:
        print("orbit, single", a[:, 13:].to_DM().rank(), a.to_DM().rank())
    print("joint", m.shape, m.to_DM().rank())
    print("first 43 rows", m[:43, :].to_DM().det())
