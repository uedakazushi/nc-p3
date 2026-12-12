"""Sharp isolated length on a three-axis window. Exact QQ(i) and quadratic etale rings."""
from itertools import combinations
from functools import reduce

import sympy as sp

from verify_cross_product_parameters import marked_matrix


def verify():
    a = [sp.S.One, sp.I, sp.Integer(2)]
    p = [a[(k+1) % 3]**2 + a[(k+2) % 3]**2 for k in range(3)]
    assert p == [3, 5, 0]
    assert sum(a[i]**2*a[j]**2 for i, j in combinations(range(3), 2)) == -1
    x, y = sp.Matrix(sp.symbols('x:4')), sp.Matrix(sp.symbols('y:4'))
    f = marked_matrix(a)*sp.kronecker_product(x, y)
    jac = f.jacobian([*x, *y])

    def at(X, Y):
        sub = dict(zip([*x, *y], [*X, *Y]))
        return f.xreplace(sub), jac.xreplace(sub)

    for j in (0, 3):
        axis = sp.eye(4)[:, j]
        value, derivative = at(axis, axis)
        assert value == sp.zeros(6, 1) and derivative.rank() == 6

    z = sp.Symbol('z')
    for k in (0, 1):
        i, j = (k+1) % 3, (k+2) % 3
        poly = sp.Poly(z**2 + 1/p[k], z, extension=sp.I)
        assert poly.is_sqf
        for sign in (1, -1):
            u, v = sp.zeros(3, 1), sp.zeros(3, 1)
            u[i], u[j] = z, sign*z
            v[i], v[j], v[k] = -a[j]*u[j], a[i]*u[i], 1
            value, derivative = at([1, *u], [-sign*a[k], *v])
            assert all(not sp.rem(sp.Poly(h, z, extension=sp.I), poly) for h in value)
            columns = [c for c in range(8) if c not in (0, k+5)]
            minor = sp.Poly(derivative[:, columns].det(method='domain-ge'), z, extension=sp.I)
            assert sp.gcd(poly, minor).degree() == 0

    s, t = sp.symbols('s t')
    value, derivative = at([0, s, t, 0], [0, s, sp.I*t, 0])
    assert value == sp.zeros(6, 1)
    assert derivative.rank() == 5
    minors = (sp.Poly(derivative.extract(rows, cols).det(method='domain-ge'),
                      s, t, extension=sp.I)
              for rows in combinations(range(6), 5) for cols in combinations(range(8), 5))
    divisor = reduce(sp.gcd, minors).monic()
    assert divisor.as_expr() == sp.expand((s**2-t**2)*(s**2-3*t**2/5))
    print('QQ(i): ten simple pairs, generic line rank 5, Fitting divisor', divisor.as_expr())


if __name__ == '__main__':
    verify()
