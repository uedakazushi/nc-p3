"""Stationary points on the affine ramification cubic of a web with a square."""

from functools import cache
import sympy as sp

X = x, y, z = sp.symbols('x y z')
A = sp.Matrix([[1, 2, -1], [3, 0, 1], [0, 2, 4]])


def hesse(a=2):
    g = sp.Matrix([x*x/2+a*y*z, y*y/2+a*z*x, z*z/2+a*x*y])
    return g, g.jacobian(X)


def gradient(f):
    return sp.Matrix([sp.diff(f, t) for t in X])


def skew(b):
    u, v, w = b
    return sp.Matrix([[0, -w, v], [w, 0, -u], [-v, u, 0]])


@cache
def sample():
    g, m = hesse()
    d = (m+A).det()
    basis = sp.groebner(list(gradient(d)), *X, order='lex', domain=sp.QQ)
    univariate = sp.Poly(basis.polys[-1].as_expr(), z)
    reduced = sp.Poly(basis.reduce(d)[1], z)
    return basis, univariate, reduced


def divergence():
    g, m = hesse()
    point = sp.symbols('p:3')
    j = (m+A).subs(dict(zip(X, point)))
    f = -j.adjugate()*g
    return sp.expand(f.jacobian(X).trace() +
                     sum(t*sp.diff(j.det(), v) for t, v in zip(X, point)))


if __name__ == '__main__':
    basis, u, d = sample()
    print('leading exponents:', [f.LM(order=basis.order).exponents for f in basis.polys])
    print('degree, gcds with derivative and Jacobian:',
          u.degree(), u.gcd(u.diff()).degree(), u.gcd(d).degree())
    print('divergence identity:', divergence())
