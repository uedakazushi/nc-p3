"""Recover a quintic pencil and its plane trace quartic from a polar net."""

from pathlib import Path
import sys
from functools import cache
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_polar_net import F, Q, net, smooth

x, y = sp.symbols('u v')


def primitive(v):
    z = sp.Matrix(v)
    z *= sp.ilcm(*(t.q for t in z))
    return tuple(z/sp.igcd(*map(int, z)))


def pencil(f):
    return tuple(primitive(v) for v in sp.Matrix(4, 6, lambda i, j: f[i+j]).nullspace())


def inverse(a, b):
    rows = [[0]*i+list(v)+[0]*(3-i) for v in (a, b) for i in range(4)]
    result, = sp.Matrix(rows).nullspace()
    return primitive(result)


def at(a, t):
    return sum(v*t**(len(a)-1-j) for j, v in enumerate(a))


@cache
def determinant(f):
    return sp.expand(sum((q*m for q, m in zip(Q, net(f))), sp.zeros(4)).det())


def comparison(f):
    a, b = pencil(f)
    d = determinant(f).subs(dict(zip(Q, (1, -x-y, x*y))))
    r = at(a, x)*at(b, y)-at(a, y)*at(b, x)
    return sp.cancel((x-y)*d/r)


def trace_example():
    # One fibre with a triple point at zero and no higher ramification.
    triple = inverse((1, 2, 3, 0, 0, 0), (1, 0, 0, 0, 1, 1))
    # A fibre with ramification index four at zero.
    quadruple = inverse((1, 2, 0, 0, 0, 0), (1, 0, 0, 0, 1, 1))
    # Two distinct ramification points in one fibre.
    double = inverse((1, 0, -3, 2, 0, 0), (1, 0, 0, 0, 1, 1))
    return triple, quadruple, double


if __name__ == '__main__':
    print('quintics:', pencil(F))
    print('determinant to trace ratio:', comparison(F))
    print('smooth triple example mod 101:', smooth(determinant(trace_example()[0]), Q))
