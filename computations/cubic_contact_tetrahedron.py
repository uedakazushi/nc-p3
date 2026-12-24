"""A simple modular point on the four-A2 tetrahedron locus.

The two equations and the critical-point identities are checked over Q.
The Jacobian determinant of the two equations and the smoothness at infinity
are then checked modulo 17.
"""

from sympy import Matrix, diff, expand, groebner, hessian, prod, symbols


X = symbols("x:4")
U, V = symbols("u v")
VALUES = (1, -1, 2, -2)
MIXED = (U, -U, V, -V)
POINT = {U: 8, V: 12}
MODULUS = 17


def polynomial():
    return sum(VALUES[i]*(3*x*x*sum(X)-2*x**3)
               + 6*MIXED[i]*prod(y for y in X if y != x)
               for i, x in enumerate(X))


def vertex_data():
    form = polynomial()
    equations = []
    for i, xi in enumerate(X):
        others = [j for j in range(4) if i != j]
        chart = [X[j] for j in others]
        zero = {x: 0 for x in chart}
        g = form.subs(xi, 1-sum(chart))
        assert g.subs(zero) == VALUES[i]
        assert all(diff(g, x).subs(zero) == 0 for x in chart)
        m = Matrix([[(VALUES[j] if j == k else MIXED[6-i-j-k])-VALUES[i]
                     for j in others] for k in others])
        assert hessian(g, chart).subs(zero) == 6*m
        equations.append(expand(m.det()/2))
    assert equations[0] == -equations[1] and equations[2] == -equations[3]
    return Matrix([equations[0], equations[2]])


def check_point():
    equations = vertex_data()
    assert all(f.subs(POINT) % MODULUS == 0 for f in equations)
    determinant = equations.jacobian([U, V]).det().subs(POINT) % MODULUS
    assert determinant == 14
    return determinant


def check_infinity():
    form = polynomial().subs(POINT).subs(X[0], -sum(X[1:]))
    partials = [diff(form, x) for x in X[1:]]
    charts = []
    for var in X[1:]:
        chart = [f.subs(var, 1) for f in partials]
        basis = groebner(chart, *[x for x in X[1:] if x != var], modulus=MODULUS)
        assert list(basis) == [1]
        charts.append(tuple(basis))
    return charts


if __name__ == "__main__":
    print("Jacobian modulo 17", check_point())
    print("Smooth leading form", check_infinity())
