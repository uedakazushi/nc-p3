"""Three symplectic forms on ordered collinear triples of Segre points."""
from functools import cache
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_segre import G, V, segre, cubic
from plane_cayley_polar import DG, HG, normalize

PARAMS = sp.symbols('x y z u v w')
XX = segre(normalize(*PARAMS[:3]))
YY = segre(normalize(*PARAMS[3:]))


def grad(p):
    return DG.subs(dict(zip(V, p)))


def hessian(p):
    return HG.subs(dict(zip(V, p)))


def form(point, other):
    x, dx = point
    y, dy = other
    a = grad(x).dot(y)
    assert a and hessian(x).det() != 0
    l = dx.T*hessian(x)*(sp.eye(5)/a-y*grad(x).T/a**2)*dy
    return 4*(l.T-l)


@cache
def triple(values=(2, 3, 5, 11, 31, 89)):
    sub = dict(zip(PARAMS, values))
    X = XX.subs(sub)
    Y = YY.subs(sub)
    dx = XX.jacobian(PARAMS).subs(sub)
    dy = YY.jacobian(PARAMS).subs(sub)
    a, b = grad(X).dot(Y), grad(Y).dot(X)
    da = Y.T*hessian(X)*dx+grad(X).T*dy
    db = X.T*hessian(Y)*dy+grad(Y).T*dx
    Z = b*X-a*Y
    dz = b*dx-a*dy+X*db-Y*da
    return (X, dx), (Y, dy), (Z, dz)


def verify(values=(2, 3, 5, 11, 31, 89)):
    v = triple(values)
    omega = [form(v[i], v[(i+1) % 3]) for i in range(3)]
    assert sum(omega, sp.zeros(6)) == sp.zeros(6)
    return [m.rank() for m in omega]


if __name__ == '__main__':
    print('ranks:', verify())
    print('second sample:', verify((2, 4, 7, 5, 23, 61)))
