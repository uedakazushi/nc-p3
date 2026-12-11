#!/usr/bin/env python3
"""Exact QQ permutation transport on the saved symmetric twenty-point AS edge.

The general theorem uses complete reduced twenty-point configurations with
invertible cubic evaluation. A specified permutation is tested by a60-by16
linear system; no search over S20 or floating-point point reconstruction is
performed. Completeness of the example's S5 follows from its ten seven-point
planes and their K5 triangle incidence, not from testing120 candidates alone.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
import json

import sympy as sp

from verify_finite_square_chart import frame


def normalize(vector):
    values = tuple(vector)
    first = next(x for x in values if x)
    return tuple(x/first for x in values)


def cubic_matrix(points):
    monomials = list(combinations_with_replacement(range(4), 3))
    return sp.Matrix(20, 20, lambda i, j: sp.prod(points[i, c] for c in monomials[j]))


def validate_points(points):
    if points.shape != (20, 4) or any(not x.is_Rational for x in points):
        raise ValueError('Supply20 nonzero point rows over QQ in four coordinates.')
    if cubic_matrix(points).to_DM().rank() != 20:
        raise ValueError('The full cubic evaluation must have rank20.')


def projective_transport(source, target, permutation, *, validated=False):
    """Return the unique projective matrix, or None, for one exact permutation.

    validated=True is for repeated calls after validate_points on both inputs.
    This QQ implementation does not replace the algebraically closed field
    statement by a finite-field calculation or certify AS regularity.
    """
    if not validated:
        validate_points(source)
        validate_points(target)
    if sorted(permutation) != list(range(20)):
        raise ValueError('The permutation must biject all20 labels.')
    rows = []
    for i in range(20):
        p, q = source.row(i), target.row(permutation[i])
        h = next(j for j in range(4) if q[j])
        for j in range(4):
            if j == h:
                continue
            row = [sp.Integer(0)]*16
            for c in range(4):
                row[4*j+c] += q[h]*p[c]
                row[4*h+c] -= q[j]*p[c]
            rows.append(row)
    matrix = sp.Matrix(rows)
    reduced, pivots = matrix.to_DM().rref()
    if len(pivots) == 16:
        return None
    assert len(pivots) == 15, 'Cubic interpolation forces nullity at most one.'
    reduced = reduced.to_Matrix()
    free = next(j for j in range(16) if j not in pivots)
    v = sp.zeros(16, 1)
    v[free] = 1
    for i, j in enumerate(pivots):
        v[j] = -reduced[i, free]
    result = v.reshape(4, 4)
    assert result.det(method='domain-ge') != 0
    assert matrix*v == sp.zeros(60, 1)
    return result


def compose(a, b):
    return tuple(a[b[i]] for i in range(len(a)))


def inverse(a):
    return tuple(a.index(i) for i in range(len(a)))


def main():
    X, Y = frame()
    validate_points(X)
    validate_points(Y)
    assert cubic_matrix(X).det(method='domain-ge') == -2**18
    planes = {}
    for triple in combinations(range(20), 3):
        normals = X[list(triple), :].nullspace()
        if len(normals) != 1:
            continue
        normal = normals[0]
        support = tuple(i for i, value in enumerate(X*normal) if value == 0)
        if len(support) >= 7:
            planes[normalize(normal)] = support
    vertices = [sp.zeros(4, 1), *sp.eye(4).columnspace()]
    edges = list(combinations(range(5), 2))
    normals = [vertices[a]-vertices[b] for a, b in edges]
    assert len(planes) == 10 and {len(x) for x in planes.values()} == {7}
    assert set(planes) == {normalize(n) for n in normals}
    triangles = 0
    for inds in combinations(range(10), 3):
        dependent = sp.Matrix.hstack(*(normals[i] for i in inds)).rank() < 3
        triangle = len(set().union(*(set(edges[i]) for i in inds))) == 3
        assert dependent == triangle
        triangles += int(triangle)
    assert triangles == 10

    # The K5 triangle incidence bounds all configuration automorphisms by S5.
    # These120 genuine linear transformations attain that bound and preserve
    # the matched pairs; the one-edge extension theorem supplies the window.
    u = [*sp.eye(4).columnspace(), -sp.ones(4, 1)]
    lookup = {normalize(X.row(i)): i for i in range(20)}
    group = set()
    theta = tuple(i ^ 1 for i in range(20))
    for p in permutations(range(5)):
        A = sp.Matrix.hstack(*(u[i] for i in p[:4]))
        sigma = tuple(lookup[normalize(A*X.row(i).T)] for i in range(20))
        for source, target, perm in [(X, X, sigma), (Y, Y, sigma),
                                     (X, Y, compose(theta, sigma)),
                                     (Y, X, compose(theta, sigma))]:
            recovered = projective_transport(source, target, perm, validated=True)
            assert recovered is not None and normalize(recovered) == normalize(A)
        assert compose(theta, sigma) == compose(sigma, theta)
        group.add(sigma)
    assert len(group) == 120
    assert projective_transport(X, Y, tuple(range(20)), validated=True) is None

    classes, unseen = [], set(group)
    while unseen:
        a = min(unseen)
        conjugates = {compose(compose(g, a), inverse(g)) for g in group}
        assert conjugates <= group
        centralizer = sum(compose(g, a) == compose(a, g) for g in group)
        assert len(conjugates)*centralizer == 120
        classes.append((len(conjugates), centralizer))
        unseen -= conjugates
    assert Counter(c for _, c in classes) == Counter([120, 12, 8, 6, 6, 4, 5])
    print(json.dumps({'field': 'QQ', 'status': 'PASS', 'cubic_determinant': -2**18,
                      'seven_point_planes': 10, 'dependent_normal_triples': 10,
                      'full_projective_group_order': len(group),
                      'linear_transports_checked': 480,
                      'graded_fiber_classes': len(classes),
                      'centralizer_orders': sorted(c for _, c in classes),
                      'scope': 'Exact point/group certificates at the saved symmetric AS input. '
                               'The existing AS proof and full classification are not rerun.'}, indent=2))


if __name__ == '__main__':
    main()
