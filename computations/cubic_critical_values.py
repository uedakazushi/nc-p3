"""First derivatives of eight critical values, their metric, and interpolation."""

from itertools import product
from math import factorial
import sympy as sp

X = x, y, z = sp.symbols('x y z')
B = y*z, z*x, x*y
Q = sp.symbols('p q r')
L = sp.symbols('l m n')


def hesse(k, q, l):
    return sum(t**3/3 for t in X)-k*x*y*z+sum(a*b for a, b in zip(q+l, B+X))


def fermat():
    return hesse(0, (0, 0, 0), (-1, -4, -16))


def matrix(f):
    """Take the last coefficient in the basis 1,X,B,xyz of the Jacobi ring."""
    gb = sp.groebner([f.diff(t) for t in X], *X, order='grevlex', domain=sp.QQ)

    # The standard monomial of degree three can change with the cubic.
    top = sp.Poly(gb.reduce(x*y*z)[1], *X)
    m = max(top.monoms(), key=sum)
    if sum(m) != 3:
        raise ValueError("xyz must generate the socle of the leading Jacobi ring")

    def lam(p):
        return sp.Poly(gb.reduce(p)[1], *X).coeff_monomial(m)/top.coeff_monomial(m)
    return sp.Matrix(6, 6, lambda i, j: lam((B+X)[i]*(B+X)[j]))


def flat(k):
    k = sp.Rational(k)
    a = sp.Matrix([-k*(Q[i]**2/2+k*Q[i-1]*Q[i-2])/(1-k**3) for i in range(3)])
    return sp.Matrix(Q+L)+sp.zeros(3, 1).col_join(a)


def marked():
    """An ordered branch, with derivative columns for Q followed by ell."""
    points = list(product((1, -1), (2, -2), (4, -4)))
    ev = sp.Matrix([[g.subs(dict(zip(X, p))) for g in B+X] for p in points])
    values = sp.Matrix([fermat().subs(dict(zip(X, p))) for p in points])
    return ev, values


def metric_and_points():
    ev, _ = marked()
    co = ev.row_join(sp.ones(8, 1)).T.nullspace()[0]
    g = ev.T*sp.diag(*co)*ev
    g /= g[0, 3]
    e = sp.diag(1, 1, 1, 2, 2, 2)
    v2 = sp.Matrix.hstack(*(e-2*sp.eye(6)).nullspace())
    return g, ev*v2


def recover():
    _, pts = metric_and_points()
    _, values = marked()
    terms = sorted(sp.itermonomials(X, 3), key=sp.default_sort_key)
    rows, rhs = [], []
    for i, p in enumerate(pts.tolist()):
        d = dict(zip(X, p))
        rows.append([m.subs(d) for m in terms])
        rhs.append(values[i])
        for t in X:
            rows.append([m.diff(t).subs(d) for m in terms])
            rhs.append(0)
    a = sp.Matrix(rows)
    sol = a.gauss_jordan_solve(sp.Matrix(rhs))[0]
    return a.rank(), sp.Matrix(terms).dot(sol)


def degrees():
    return [3**5*factorial(8)//(8*s) for s in (54, 36, 18)]


if __name__ == '__main__':
    print('distinct values:', len(set(marked()[1])))
    print('rank and interpolated polynomial:', recover())
    print('weights of equations:', degrees())
