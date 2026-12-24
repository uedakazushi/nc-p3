"""The theta pencil at a base surface singularity and a marked inverse.

The elliptic curve y^2=x^3+a*x+b is embedded by |4O|. For p=(t,c),
O(O+p) and O(O-p) have bases with second elements (y+c)/(x-t)
and (y-c)/(x-t). Multiplication by x-t gives the four entries below.
"""

import sympy as sp

a, b, t, c, x, y = sp.symbols('a b t c x y')
Z, X, Y, W = coords = sp.symbols('Z X Y W')
point = {Z: 1, X: x, Y: y, W: x*x}
tau = {Z: W, X: -X, Y: Y, W: Z}
q0 = X*W-Y*Y+a*Z*X+b*Z*Z
q1 = X*X-Z*W
cubic = x**3+a*x+b


def theta():
    entries = [X-t*Z, Y-c*Z, Y+c*Z, W+t*X+(t*t+a)*Z]
    prod = (x-t)*entries[-1].subs(point)
    assert sp.expand(prod-cubic+(t**3+a*t+b)) == 0
    det = sp.Matrix(2, 2, entries).det().expand().subs(c**2, t**3+a*t+b)
    assert sp.expand(det-q0-t*q1) == 0
    assert sp.expand(det.subs(point).subs(y**2, cubic)) == 0
    return sp.expand(det)


def cones():
    q = theta()
    m = sp.hessian(q, coords)
    disc = sp.factor(m.det())
    assert sp.hessian(q1, coords).rank() == 3
    for root in (-1, 0, 1):
        assert m.subs({a: -1, b: 0, t: root}).rank() == 3
    return disc


def branch():
    """A reduced octic on y^2=x^3-x with four invariant pairs."""
    points = []
    polynomial = sp.S.One
    for d in (2, 4):
        for r in (sp.Integer(d), -sp.Rational(1, d)):
            polynomial *= x-r
            s = sp.sqrt(r**3-r)
            points.extend([(r, s), (r, -s)])
    return points, sp.expand(polynomial)


def inverse(points):
    basis = [Z*Z, X*Z, X*X, X*W, W*W, Y*Z, Y*X, Y*W]
    rows = [[u.subs(point).subs({x: r, y: s}) for u in basis] for r, s in points]
    kernel = sp.Matrix(rows).nullspace()
    v, = kernel
    f = sp.expand(v.dot(basis)/v[4])
    assert sp.expand(f.subs(tau, simultaneous=True)-f) == 0
    return f


def pairs():
    pts, expected = branch()
    f = inverse(pts)
    assert f.subs(point) == expected
    result = set()
    for r, s in pts:
        image = (-1/r, sp.simplify(s/r**2))
        assert image in pts and image != (r, s)
        result.add(frozenset(((r, s), image)))
    return len(result)


def surface():
    g = 5
    # X -> Sym^2 C has degree 4; use the diagonal on C x C.
    k = 2*g-2
    k2 = 4*(2*k*k-4*k-k)//2
    chi = 4*(1-g+g*(g-1)//2)
    euler = 12*chi-k2
    assert k2 == 4*24*2-4*4
    return g, chi+g-1, k2, euler


if __name__ == '__main__':
    print("Tangent quadric", theta())
    print("Singular parameter equation", cones())
    print("Branch section", inverse(branch()[0]))
    print("Admissible pairs for the chosen torsion", pairs())
    print("q, pg, K squared and Euler characteristic", surface())
