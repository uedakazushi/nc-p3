"""The eight branch fibers on the quartic del Pezzo and the Kummer lattices."""
import itertools

import sympy as sp

a, b, h, T, L, X, Y, Z, W = sp.symbols('a b h T L X Y Z W')
quadric = [X*W-T**2, Y*Z-T**2]
plane = (W-Y-Z+X)*(W-h**2*(Y+Z)+h**4*X)
equations = sp.Matrix(quadric+[L**2-plane])


def branches():
    g = {X: 1, Y: a**2, Z: b**2, W: a**2*b**2, T: a*b}
    return sp.factor(plane.subs(g))


def points():
    # Nodes over the singular locus and over the eight crossings, for h=2.
    for j in range(4):
        p = [int(i == j) for i in range(4)]
        for sign in (1, -1):
            yield p+[0, sign*(4, 2, 2, 1)[j]]
    for u, v in itertools.product((1, 2), (-2, -1, 1, 2)):
        yield [1, u*u, v*v, u*u*v*v, u*v, 0]


def nodes():
    variables = (X, Y, Z, W, T, L)
    F = equations.subs(h, 2)
    J = F.jacobian(variables)
    for p in points():
        value = dict(zip(variables, p))
        assert F.subs(value) == sp.zeros(3, 1)
        j = J.subs(value)
        ker = j.T.nullspace()
        assert len(ker) == 1
        f = (ker[0].T*F)[0]
        # The cone tangent space has one extra radial direction.
        B = sp.Matrix.hstack(*j.nullspace())
        q = B.T*sp.hessian(f, variables).subs(value)*B
        yield j.rank(), q.rank()


def gram(vectors):
    def square(v):
        return -2*sp.Matrix(2, 2, v).det()
    vs = [sp.Matrix(v) for v in vectors]
    return sp.Matrix([[(square(v+w)-square(v)-square(w))/2 for w in vs] for v in vs])


def lattices():
    diag = [1, 0, 0, -2]
    yield gram([[1, 0, 0, 2], diag, [0, 1, 0, 0], [0, 0, 1, 0]]), 1
    yield gram([[1, 0, 0, 1], [0, -1, 1, 0], [1, 0, 0, -1], [0, 1, 1, 0]]), 2


if __name__ == '__main__':
    print(branches())
    print('nodes:', list(nodes()).count((2, 3)))
    for g, k in lattices():
        assert g[:k, k:] == sp.zeros(k, 4-k)
        print('discriminant:', abs((2*g[k:, k:]).det()))
