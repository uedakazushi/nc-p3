"""Nodal genus five intersections with three polar points.

The quotient conic is the union of two lines through (1:1:1).
The rows give second points on these lines, up to affine changes in each row.
All row and symmetry tests work in Q[z]/(z^2+z+1).
"""

from itertools import combinations, permutations, product

import sympy as sp

z = sp.Symbol('z')
u, v, y1, y2, y3 = variables = sp.symbols('u v Y1 Y2 Y3')
cube = (1, z, z**2)


def zero(f):
    return sp.rem(sp.expand(f), z*z+z+1, z) == 0


def equal(a, b):
    """Equality of the two directions, i.e. the same point of the pencil."""
    return zero((a[1]-a[0])*(b[2]-b[0])-(a[2]-a[0])*(b[1]-b[0]))


def orbits(a, b):
    rows = (a, b)
    I = tuple(range(3))
    if any(len(r) != 3 or all(zero(x-r[0]) for x in r) for r in rows):
        raise ValueError("Two nonconstant triples required")
    if equal(a, b):
        raise ValueError("The lines must be distinct")
    marks = {(i, j) for i, r in enumerate(rows) for j in I
             if all(not zero(r[j]-r[k]) for k in I if k != j)}
    group = [(p, q) for p, q in product(permutations(range(2)), permutations(I))
             if all(equal(r, [rows[p[i]][j] for j in q]) for i, r in enumerate(rows))]
    fibers = {frozenset((p[i], q[j]) for p, q in group) for i, j in marks}
    assert set.union(*(set(f) for f in fibers)) == marks
    assert sum(map(len, fibers)) == len(marks)
    return len(group), sorted(map(len, fibers))


def net(a, b):
    f = [y*y-i*u*u-j*v*v for y, i, j in zip(variables[2:], a, b, strict=True)]
    return u*v, sp.expand(f[1]-f[0]), sp.expand(f[2]-f[0])


def self_adjoint_dimension(forms):
    """The projection along the polar hyperplane is self-adjoint for each quadric."""
    rows = []
    for f in forms:
        m = sp.hessian(f, variables)
        for i, j in combinations(range(5), 2):
            rows.append([m[i, r]*(s == j)-m[j, r]*(s == i)
                         for r, s in product(range(5), repeat=2)])
    return 25-sp.Matrix(rows).rank()


def check_nodes(a, b):
    """Solve for nodes at the crossing and at the double entries.

    The linear combination of quadrics with zero differential must induce
    a form of rank two on the affine tangent space of the cone.
    """
    forms = net(a, b)
    grad = sp.Matrix(forms).jacobian(variables)
    nodes = [(0, 0, 1, i, j) for i, j in product((1, -1), repeat=2)]
    for side, r in enumerate((a, b)):
        for i, j in combinations(range(3), 2):
            if r[i] != r[j]:
                continue
            l = 3-i-j
            for sign in (1, -1):
                point = [1-side, side, 0, 0, 0]
                point[2+l] = sign*sp.sqrt(r[l]-r[i])
                nodes.append(tuple(point))
    for pt in nodes:
        d = dict(zip(variables, pt, strict=True))
        assert all(f.subs(d) == 0 for f in forms)
        jac = grad.subs(d)
        tangent = sp.Matrix.hstack(*jac.nullspace())
        c, = jac.T.nullspace()
        quad = sp.hessian(c.dot(forms), variables)
        assert tangent.shape == (5, 3)
        assert (tangent.T*quad*tangent).rank() == 2
    return len(nodes)


def conic_orbits(a, b):
    """One overlap at infinity, with two pairs of finite points."""
    if len(a) != 2 or len(b) != 2 or len(set(a+b)) != 4:
        raise ValueError("Expected four distinct affine points")
    forms = (y1*y1-v*(u-a[0]*v), y2*y2-v*(u-a[1]*v),
             y3*y3-(u-b[0]*v)*(u-b[1]*v))
    assert self_adjoint_dimension(forms) == 4
    # All affine permutations of the first pair, restricted to the second.
    group = []
    for p, q in permutations(a):
        l = sp.Rational(p-q, a[0]-a[1])
        g = {x: p+l*(x-a[0]) for x in a+b}
        if {g[x] for x in b} == set(b):
            group.append(g)
    return len({frozenset(g[x] for g in group) for x in a+b})


def examples():
    return [
        ((0, 1, 3), (0, 1, 4)),
        ((0, 1, 3), (1, 0, 3)),
        (cube, cube[::-1]),
        ((0, 0, 1), (0, 1, 3)),
        ((0, 0, 1), (1, -1, 0)),
        ((0, 0, 1), (1, 0, 0)),
    ]


if __name__ == '__main__':
    for a, b in examples():
        group, sizes = orbits(a, b)
        print(a, b, "group", group, "orbits", sizes)
        if z not in a:
            print("nodes", check_nodes(a, b), "self-adjoint", self_adjoint_dimension(net(a, b)))
