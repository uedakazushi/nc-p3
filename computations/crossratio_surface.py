"""Intersection and infinitesimal tests for plane sevens in the pointed space."""

from itertools import combinations

import sympy as sp

from crossratio_plane import configurations

letters = tuple(range(7))
pairs = tuple(combinations(letters, 2))


def matchings(indices):
    if not indices:
        yield ()
    else:
        for j, b in enumerate(indices[1:], 1):
            for tail in matchings(indices[1:j]+indices[j+1:]):
                yield ((indices[0], b),)+tail


def intersection_table():
    """Recover a basis from the intersection numbers, using all 105 formulas."""
    gram = sp.Matrix([[2]+[-1]*21]+[
        [-1]+[1-len(set(a) & set(b)) for b in pairs] for a in pairs])
    basis = sp.eye(22)
    K = basis[:, 0]
    D = {p: basis[:, j] for j, p in enumerate(pairs, 1)}
    E = []
    for i in letters:
        es = [K+D[a]+D[b]+D[c] for a, b, c in matchings(tuple(j for j in letters if j != i))]
        assert len(es) == 15
        assert all(gram*(e-es[0]) == sp.zeros(22, 1) for e in es)
        E.append(es[0])
    h = [D[i, j]+E[i]+E[j] for i, j in pairs]
    assert all(gram*(a-h[0]) == sp.zeros(22, 1) for a in h)
    M = sp.Matrix.hstack(h[0], *E)
    assert M.T*gram*M == sp.diag(1, *([-1]*7))
    assert gram*(K+3*h[0]-sum(E, sp.zeros(22, 1))) == sp.zeros(22, 1)
    return gram.rank(), M.T*gram*M


def triple_tangent(points):
    """Jacobian rows for all collinear triples before quotient by scalings."""
    if len(points) != 7:
        raise ValueError('Expected seven points')
    p = list(map(sp.Matrix, points))
    rows = []
    for a, b, c in combinations(letters, 3):
        x, y, z = p[a], p[b], p[c]
        if x.dot(y.cross(z)):
            continue
        blocks = [sp.zeros(3, 1)]*7
        blocks[a], blocks[b], blocks[c] = y.cross(z), z.cross(x), x.cross(y)
        rows.append(sp.Matrix.vstack(*blocks).T)
    return len(rows), sp.Matrix.vstack(*rows).rank() if rows else 0


def projection_kernel(points, center):
    """Matrices A' for which Ax and A'x are dependent at all seven points."""
    a = sp.Matrix([center]).nullspace()
    if len(a) != 2:
        raise ValueError('The center must be a projective point')
    A = sp.Matrix.hstack(*a).T
    rows = []
    for x in map(sp.Matrix, points):
        u, v = A*x
        rows.append(sp.Matrix.vstack(-v*x, u*x).T)
    C = sp.Matrix.vstack(*rows)
    assert C*A.reshape(6, 1) == sp.zeros(7, 1)
    return len(C.nullspace())


def main():
    rank, form = intersection_table()
    print('rank and determinant', rank, form.det())
    for pts in configurations():
        k, r = triple_tangent(pts)
        assert k == r
        dims = [projection_kernel(pts, z) for z in pts+[(3, 7, 8)]]
        assert set(dims) == {1}
        print('triples, tangent dimension, projection kernel', k, 6-r, max(dims))


if __name__ == '__main__':
    main()
