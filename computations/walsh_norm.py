"""Tangent cones to the Grassmannian projection and ranks of possible limits."""

from itertools import combinations

import sympy as sp

from walsh_projection import GRAM, PROJECTION, Q, V, coordinate_plane, pole


def cone(q, s):
    """Equation on g for the pencil of s and g to be tangent to the quadric."""
    return (s.T*q*s)[0]*q - q*s*s.T*q


def projected_tangency(w):
    """Pull the Plücker quadratic form back along the tangent hyperplane."""
    section = GRAM.inv()*PROJECTION.T*Q
    a = pole(w)
    if not a:
        raise ValueError("the projection point is in the tangent hyperplane")
    lift = section - V*w.T*GRAM*section/a
    return lift, (lift.T*GRAM*lift).applyfunc(sp.cancel)


def specialization_table():
    """Representatives for kernels of dimension one or two and each radical rank."""
    e = [sp.eye(6)[:, j] for j in range(6)]
    for v in ([V], [e[0]], [e[0], e[5]], [V, e[1]], [e[0], e[1]]):
        k = sp.Matrix.hstack(*v)
        u = sp.Matrix.hstack(*k.T.nullspace())
        a = u.T.col_join(sp.zeros(5-u.cols, 6))
        yield k, a, a*GRAM.inv()*a.T


def coordinate_ranks():
    """Ranks on the coordinate subspaces, also including totally isotropic ones."""
    return {(r, gram.rank()) for r in (4, 5)
            for cols in combinations(range(6), r)
            for gram in [GRAM.extract(cols, cols)]}


if __name__ == '__main__':
    w = coordinate_plane()[-1]
    s = PROJECTION*w
    c = cone(Q, s)
    print('Tangency and vertex:', c.rank(), (c*s).expand() == sp.zeros(5, 1))
    print('Projection rank and base rank:', [(a.rank(), q.rank()) for k, a, q in specialization_table()])
