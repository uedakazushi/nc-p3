"""Symbolic scheme charts, line restrictions and changes of frames."""
import sympy as sp

from mixed_category import _restrictions, category, kernel
from split_inverse import key, recover


def relations(v):
    cols = []
    for i, j, a, b, c in [(0, 1, 1, 0, -1), (0, 2, 2, 0, 1),
                          (0, 3, 3, 0, -1/v), (1, 1, 2, 2, 1),
                          (1, 3, 3, 1, -1), (2, 3, 3, 2, -1)]:
        r = sp.zeros(16, 1)
        r[4*i+j], r[4*a+b] = 1, c
        cols.append(r)
    return sp.Matrix.hstack(*cols)


def chart(v):
    x, u, w, z = sp.symbols('x u w z')
    for left, right, ideal in [
        ((1, u, w, z), (1, u, -w, z/v), [u**2-w**2, (1-v)*z*u, (1+v)*z*w]),
        ((x, u, w, 1), (v*x, u, w, 1), [u**2+w**2, (1-v)*x*u, (1+v)*x*w]),
        ((x, 1, w, z), (-w*x, -w, 1, -w*z), [x*(1-w**2), z*(1+w**2)]),
        ((x, u, 1, z), (u*x, 1, -u, -u*z), [x*(1-u**2), z*(1+u**2)])]:
        values = (sp.Matrix(left)*sp.Matrix(right).T).reshape(1, 16)*relations(v)
        t = sp.Symbol('t')
        extra, variables = ([], ()) if not v.free_symbols else ([v*t-1], (v, t))

        def gb(polys):
            normalized = [sp.cancel(y*v) for y in polys]
            return sp.groebner(normalized+extra, x, u, w, z, *variables,
                               order='grevlex', domain=sp.QQ_I)

        assert gb(values) == gb(ideal)


def verify():
    v = sp.Symbol('v', nonzero=True)
    for a in map(sp.sympify, [v, 1, -1, sp.I, -sp.I, 2]):
        chart(a)
    print('All four scheme charts checked over the parameter torus and at five fibers')
    i = sp.I
    rows = _restrictions(v, -sp.S.One, sp.S.One, -i, i)
    j = sp.diag(1, sp.Matrix([[0, -1], [1, 0]]), 1)
    assert (rows*sp.kronecker_product(sp.eye(4), j.T)*relations(v)).is_zero_matrix
    # A minor invertible over Q(i)[v,1/v] certifies the rank for every v.
    cols = [0, 3, 15, 6, 5, 10, 1, 2, 13, 14]
    piv = list(rows[:, cols].T.rref()[1])
    assert len(piv) == 10
    det = sp.factor(rows[piv, cols].det())
    assert sp.cancel(det*v**2) == -4*i
    print('Rank ten, restriction minor', det)
    for a in map(sp.sympify, [1, -1, 2, sp.Rational(2, 3), sp.I, -sp.I]):
        data = (a, -1, 1, -i, i)
        m, group, thick = category(data)
        assert m == -(a**2+a**-2)
        assert category((1/a, -i, i, -1, 1)) == category(data)
        assert category((3*a, -6, 6, -2*i, 2*i)) == category(data)
        r = kernel(data)
        assert (rows.subs(v, a)*r).is_zero_matrix
        if a.is_Rational:
            assert recover(r) == key('mixed', m)
        print('v', a, 'm', m, 'components', group, 'thick', thick)


if __name__ == '__main__':
    verify()
