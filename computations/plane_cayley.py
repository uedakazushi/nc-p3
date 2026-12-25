"""Pointed base schemes of nets of quadrics, including positive-dimensional bases."""

from itertools import permutations, product

import sympy as sp

x, y, z, t = sp.symbols('x y z t')
X = sp.Matrix([x, y, z])


def net(f):
    return t*X - sp.Matrix(f)


def centered(f):
    col = sp.Matrix(f)
    return (col - col.jacobian(X).trace()*X/4).expand()


def central(f):
    polys = [sp.Poly(p, x, y, z) for p in centered(f)]
    mons = [x*x, y*y, z*z, x*y, x*z, y*z]
    coeff = [[p.coeff_monomial(m) for m in mons] for p in polys]
    return sp.Matrix(coeff).rank() < 3


def cube():
    pts = list(product((0, 1), repeat=3))
    mons = [x*x, y*y, z*z, x*y, x*z, y*z, t*x, t*y, t*z, t*t]
    evaluation = sp.Matrix([[f.subs({x: a, y: b, z: c, t: 1})
                             for f in mons] for a, b, c in pts])
    return len(pts), len(evaluation.nullspace())


def switch():
    # A simple eigenvalue at zero, and a size-two Jordan block at two.
    c = sp.Matrix([[2, 1], [0, 2]])
    u = t - y - 3*z
    v = sp.Matrix([y, z])
    old = net([x*(y+3*z), x*(2*y+z), 2*x*z])
    linear = sp.diag(1, -c.inv())
    new = x*sp.Matrix([u, y, z]) - (u+y+3*z)*sp.Matrix([0, *list(c.inv()*v)])
    return (linear*old-new).applyfunc(sp.expand)


def affine_orbits(points):
    a, b, c = map(sp.sympify, points)
    pairs = set()
    for i, j, k in permutations(range(3)):
        v, w, u = ([a, b, c][r] for r in (i, j, k))
        if sp.simplify((c-a)*(w-v)-(b-a)*(u-v)) == 0:
            pairs.update(((0, i), (1, j), (2, k)))
    return len({tuple(j for j in range(3) if (i, j) in pairs) for i in range(3)})


if __name__ == '__main__':
    print('cube and quadrics:', cube())
    print('central:', [central(f) for f in ((x*x, y*y, z*z), (y*y, z*z, 0))])
    print('change of pole:', list(switch()))
    print('orbits:', [affine_orbits((0, 1, a)) for a in (3, -1, (1+sp.sqrt(-3))/2)])
