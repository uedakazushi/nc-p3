"""Trace-free quadratic forms of a quintic map and the Prym period differential."""
from functools import cache
from pathlib import Path
import sys
import sympy as sp
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_luroth import pencil, at
from cubic_polar_net import F, smooth

X = sp.Symbol('x')
U = sp.symbols('u v w')
A, B = [at(w, X) for w in pencil(F)]
P = 101


@cache
def trace(t):
    f = sp.Poly(A-t*B, X, modulus=P)
    assert f.degree() == 5
    f = f.monic()
    vb = sp.invert(sp.Poly(B, X, modulus=P), f)

    def evaluate(i, power):
        h = (sp.Poly(X**i, X, modulus=P)*vb**power).rem(f)
        return int(sum((h*sp.Poly(X**j, X, modulus=P)).rem(f).nth(j) for j in range(5))) % P

    g = [evaluate(i, 1) for i in range(4)]
    k = [evaluate(j, 2) for j in range(7)]
    return sp.Matrix(4, 4, lambda i, j: (5*k[i+j]-g[i]*g[j]) % P)


@cache
def net():
    q, a, b = (trace(t) for t in (0, 1, -1))
    h = pow(2, -1, P)
    return q, ((a-b)*h) % P, ((a+b-2*q)*h) % P


def matrices():
    return [[int(q[i, j]) for i in range(4) for j in range(i, 4)] for q in net()]


def quartic():
    q = sum((u*b for u, b in zip(U, net())), sp.zeros(4))
    return sp.Poly(q.det(), *U, modulus=P).as_expr()


def tangent(z):
    def row(i):
        return sum((z[i+k]*b for k, b in enumerate(net())), sp.zeros(4))
    return sp.BlockMatrix([[row(0), row(1)], [row(1), row(2)]]).as_explicit()


def branch_ratio():
    t = sp.Symbol('t')
    p = sp.Poly(quartic().subs(dict(zip(U, (1, t, t*t)))), t, modulus=P)
    q = sp.Poly(sp.discriminant(A-t*B, X), t, modulus=P)
    assert p.degree() == q.degree() == 8 and p.monic() == q.monic()
    return int(p.LC())*pow(int(q.LC()), -1, P) % P


if __name__ == '__main__':
    print('coefficients:', matrices())
    print('rank, smooth, branch ratio:', nmod_mat(matrices(), P).rank(), smooth(quartic(), U), branch_ratio())
