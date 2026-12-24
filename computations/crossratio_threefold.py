"""Two cubic interpolants and the normal directions along an elliptic trace.

On y^2=x^3-2 use multiples of (3,5). The first six labels have sum three,
and the full divisor of marks has sum zero. Two of the fibers of the
degree-two map x contain two marks each.
"""

from functools import cache

import sympy as sp

marks = (-6, -2, -1, 2, 4, 6, -3)


@cache
def pt(i):
    """Small nonzero multiples in the affine chart."""
    if i == 0:
        raise ValueError('The origin lies at infinity')
    if i < 0:
        x, y = pt(-i)
        return x, -y
    if i == 1:
        return sp.Integer(3), sp.Integer(5)
    x, y = pt(i-1)
    a = 3*x**2/(2*y) if i == 2 else (y-5)/(x-3)
    u = a**2-x-3
    v = a*(x-u)-y
    assert v**2 == u**3-2
    return u, v


def interpolate(k):
    """Degree three pencils in the embedding by three times the point k."""
    rows = []
    for i in marks:
        x, y = pt(i-k)
        w = pt(i)[1]
        rows.append([1, x, y, -w, -w*x, -w*y])
    A = sp.Matrix(rows)
    r = A[:-1, :].rank()
    if r == 5:
        v = A[:-1, :].nullspace()[0]
        a, b = v[:3, :], v[3:, :]
        c, d, e = a.cross(b)
        assert e**2*c != d**3-2*c**3  # the center misses the cubic
    return r, A.rank()


def normal_matrix():
    """Kill H^0(4O) by a weighted transpose of the cubic evaluation."""
    p = [pt(i) for i in marks]
    A = sp.Matrix([[1, x, y, x**2] for x, y in p])
    B = A[:, :3]
    C = sp.Matrix.hstack(*(sp.diag(*B[:, j])*A for j in range(3)))
    w, = C.T.nullspace()
    assert all(w)
    R = B.T*sp.diag(*w)
    assert R*A == sp.zeros(3, 4)
    assert (A.rank(), R.rank()) == (4, 3)
    v = R*sp.Matrix([x*y for x, y in p])  # extra pole at infinity
    assert v[0] == v[1] == 0 and v[2]
    return R


def normal_directions():
    """Vary a simple pole at (u,v), and clear all denominators."""
    u, v = sp.symbols('u v')
    R = normal_matrix()
    p = [pt(i) for i in marks]
    # (y+v)/(x-u) is regular at (u,-v).
    h = sp.Matrix([(y+v)*sp.prod(a-u for j, (a, _) in enumerate(p) if j != i)
                   for i, (x, y) in enumerate(p)])
    F = sp.Matrix([sp.expand(t) for t in R*h])
    assert F[0] != 0
    cross = F.cross(sp.Matrix([1, u, v]))
    rel = v**2-u**3+2
    return tuple(sp.rem(t, rel, v) for t in cross)


def main():
    print('six and seven marks', [interpolate(k) for k in (0, 1, 3)])
    print('normal space', normal_matrix().rank())
    print('cross product on the cubic', normal_directions())


if __name__ == '__main__':
    main()
