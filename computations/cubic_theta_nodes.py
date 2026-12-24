"""Checks for the theta base on the sixth power of a plane cubic.

Local quotient maps are in cubic_theta_nodes.tex.  The plane test uses
f=x^3+y^3+z^3 with a flex tangent or a pure coordinate.  All ranks here
are over Q, with a common nonzero scale suppressed in the flex case.
"""

from math import factorial

import sympy as sp

from cubic_six_points import D, E, H, ROOTS, combine, dot, weyl_orbit


def node_counts():
    order = factorial(6)*len(weyl_orbit(D))
    aa = 9*order // (2*factorial(3)**2)
    d = 3*order // (2**3*factorial(4))
    return aa, aa+d


def polar_numbers():
    top = 3*factorial(6)
    euler = 3*(-3+3*2**6-3**6)
    return 27*top, euler, 1-6+15-euler


def two_cusps():
    # On the chart x=1 the flex tangent is v=1+y, z=u.
    # The critical values of t are the two square roots of -3.
    # Multiplication of t by a fixed constant gives the signs 1 and -1.
    u, v = sp.symbols("u v")
    f = 1 + (v-1)**3 + u**3
    assert f.subs(v, 0) == u**3
    assert sp.diff(f, v).subs(v, 0) == 3
    columns = []
    for degree, power in [(1, 2), (0, 3), (2, 1)]:
        for j in range(degree+1):
            a = u**j
            x = sp.Matrix([a.coeff(u, i) for i in range(2)])
            columns.append(x.col_join((-1)**power*x))
    k = sp.Matrix.hstack(*columns)
    assert k[:, :3].rank() == 3 and k.rank() == 4
    relation, = k[:, :3].T.nullspace()
    assert relation[1]*relation[3] != 0

    def elementary(s, t):
        return sp.expand(s*t-(s+t)**2)

    x1, x2, y1, y2 = xs = sp.symbols("x1 x2 y1 y2")
    q = relation[1]*elementary(x1, x2) + relation[3]*elementary(y1, y2)
    return sp.hessian(q, xs).det()


def triple_point():
    x, y, z, w, a, b, c, d = sp.symbols("x y z w a b c d")
    # Adding the cube of a linear form leaves the distinct triple z^3+w^3.
    # The tangent quotient has a single missing degree-two class.
    ideal = sp.groebner([sp.diff(z**3+w**3, t) for t in (z, w)], z, w)
    assert [ideal.reduce(f)[1] for f in (z**2, z*w, w**2)] == [0, z*w, 0]

    f = x**2*y + y**3 + a*y**2 + b*y + c + 2*d*x
    polynomial = y**4+a*y**3+b*y**2+c*y-d**2
    assert sp.expand(y*f.subs(x, -d/y)-polynomial) == 0
    assert sp.expand(y*sp.diff(f, y).subs(x, -d/y) +
                     f.subs(x, -d/y)-sp.diff(polynomial, y)) == 0
    # The Jacobian of the signed-root quotient has all twelve mirrors.
    xs = sp.symbols("u:4")
    coeffs = sp.Poly(sp.prod(y-t*t for t in xs), y).all_coeffs()
    q = coeffs[1]
    lift = sp.Matrix(coeffs[1:4] + [sp.prod(xs)])
    jac = lift.jacobian(xs)
    assert all(jac.subs(xs[0], 0)[i, 0] == 0 for i in range(3))
    mirrors = sp.prod(s*s-t*t for i, s in enumerate(xs) for t in xs[:i])
    # Determinant is alternating in the four squared variables.
    determinant = sp.expand(jac.det(method="berkowitz"))
    assert determinant in (sp.expand(8*mirrors), sp.expand(-8*mirrors))
    return sp.hessian(q, xs).det()


def parabolic_orders():
    # The ray fixed by every simple reflection except a specified one.
    basis = sp.Matrix(ROOTS)
    rows = basis*sp.diag(1, *([-1]*6))
    orders = []
    for j in range(6):
        v = rows.copy()
        v.row_del(j)
        vector, = v.col_join(sp.Matrix([[3]+[1]*6])).nullspace()
        m = sp.ilcm(*(x.q for x in vector))
        ray = tuple(int(x*m) for x in vector)
        assert dot(ray, H) == 0
        orders.append(51840//len(weyl_orbit(ray)))
    forms = {combine((3, e), (-1, H)) for e in weyl_orbit(E[0])}
    assert len(forms) == 27
    assert not forms.intersection(tuple(-x for x in a) for a in forms)
    return tuple(orders)


if __name__ == "__main__":
    print("Two A2 and D4 Hessian determinants", two_cusps(), triple_point())
    print("Nodes", node_counts())
    print("K cubed, chi, pg", polar_numbers())
    print("Maximal parabolic orders", parabolic_orders())
