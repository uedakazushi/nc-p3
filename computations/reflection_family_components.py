"""Residual plane conics and the component cover on split and singular fibers."""

from itertools import combinations_with_replacement

import sympy as sp

x, y, z, w = variables = sp.symbols('x y z w')
q = x**2 + y**2 + z**2 + w**2


def basis(n):
    return [sp.Mul(*factors) for factors in combinations_with_replacement(variables, n)]


def residual(n, repeated=False):
    """Check the residual sequence in degree n with first factor x."""
    b = x if repeated else y
    gb = sp.groebner([x*b, q], *variables, order='grevlex', domain=sp.QQ)
    gc = sp.groebner([b, q], *variables, order='grevlex', domain=sp.QQ)
    source, target = basis(n), basis(n+1)
    standard = [f for f in source if gc.reduce(f)[1] == f]
    rows = [sp.Poly(gb.reduce(x*f)[1], *variables).as_dict() for f in standard]
    keys = sorted({k for row in rows for k in row})
    rank = sp.Matrix([[row.get(k, 0) for k in keys] for row in rows]).rank()
    whole = sum(1 for f in target if gb.reduce(f)[1] == f)
    return len(standard), rank, whole


def quadratic_cover():
    """Exterior product and the determinant of a split binary form."""
    a, b, c, d = sp.symbols("a b c d")
    m = sp.Matrix([[a*c, (a*d+b*c)/2], [(a*d+b*c)/2, b*d]])
    return sp.expand(-4*m.det()-(a*d-b*c)**2)


if __name__ == '__main__':
    print('Exterior square identity:', quadratic_cover())
    for repeated in [False, True]:
        print(repeated, [residual(i, repeated) for i in range(5)])
