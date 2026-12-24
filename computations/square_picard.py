"""Geometric strata of the pure square component over an algebraic closure.

Input is over QQ. The output for a complete intersection is the type of
the connected Picard group, not a test of isomorphism of marked curves.
"""

import sympy as sp

X = x, y, z, w = sp.symbols("x y z w")
Y = sp.symbols("X Y Z W")
s, r = sp.symbols("s r")


def invariants(g):
    """Two absolute tests for the null cone, using raw quartic coefficients."""
    poly = sp.Poly(g, s, r)
    if not poly.is_zero and (not poly.is_homogeneous or poly.total_degree() != 4):
        raise ValueError("a homogeneous binary quartic is required")
    a, b, c, d, e = (poly.nth(4-i, i) for i in range(5))
    return (12*a*e - 3*b*d + c*c,
            72*a*c*e + 9*b*c*d - 27*a*d*d - 27*e*b*b - 2*c**3)


def pencil_kind(f, g):
    """Return the case of the Picard theorem, including common factors."""
    if any(sp.sympify(h).has(sp.Float) for h in (f, g)):
        raise ValueError("use exact rational coefficients")
    pair = [sp.Poly(h, *X, domain=sp.QQ) for h in (f, g)]
    if any(h.is_zero or not h.is_homogeneous or h.total_degree() != 2 for h in pair):
        raise ValueError("two exact homogeneous quadrics required")
    d = sp.gcd(*pair)
    if d.total_degree() == 2:
        raise ValueError("the quadrics are dependent")
    if d.total_degree() == 1:
        forms = [h.exquo(d) for h in pair] + [d]
        matrix = sp.Matrix([h.as_expr() for h in forms]).jacobian(X)
        return "incident" if matrix.rank() == 2 else "transverse"
    quartic = sp.hessian(s*f + r*g, X).det()
    i, j = invariants(quartic)
    if i == j == 0:
        return "additive"
    return "multiplicative" if 4*i**3 == j**2 else "elliptic"


POLYGONS = {
    (1, 1, 1, 1): (0, 0, 0),
    (2, 1, 1): (1, 0, 0),
    (2, 2): (0, 1, 1),
    (3, 1): (1, 1, 0),
    (4,): (1, 1, 1),
}


def quadrics(a, c, d):
    return x*z-a*y*y, y*w-c*z*z-d*x*x


def relations(a, c, d, t):
    """Six bilinear forms, also for arbitrary nonzero rescalings."""
    X1, Y1, Z1, W1 = Y
    return (x*Y1-y*X1, y*Z1-z*Y1,
            z*W1-w*Z1-(t*t-1)*a*d*x*Y1,
            x*W1-t*t*w*X1-(1-t*t)*a*c*y*Z1,
            x*Z1-t*z*X1-(1-t)*a*y*Y1,
            y*W1-t*w*Y1-(1-t)*(c*z*Z1-t*d*x*X1))


def polygon(degrees, transport):
    """Make the CI and the category's ordered edge for any polygon."""
    key = tuple(sorted(degrees, reverse=True))
    if key not in POLYGONS:
        raise ValueError("expected a positive partition of four")
    t = sp.sympify(transport)
    if t.is_Rational is not True or t in (0, 1):
        raise ValueError("transport must be rational and different from 0, 1")
    data = POLYGONS[key]
    return quadrics(*data), relations(*data, t)
