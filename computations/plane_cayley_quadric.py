"""A nontransverse conic on a smooth branch quartic and its six markings."""
from functools import cache
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_cusps import QUINTIC, x, u, v, P, t, octic, recover, model
from plane_cayley_genus_two import mark
from cubic_polar_net import smooth

Q = QUINTIC.diff(t)**2/(8*QUINTIC)
A = 3*(t-5)**3+Q.diff(t).subs(t, 5)*(t-5)+Q.subs(t, 5)
BRANCH = octic(QUINTIC, A)
COORDS = sp.symbols('l0:3')


def mod(y):
    n, d = y.as_numer_denom()
    return int(n)*pow(int(d), -1, P) % P


def marked_forms():
    yield QUINTIC, A, BRANCH
    for i in range(5):
        yield mark(QUINTIC, BRANCH, i)


@cache
def determinant(p, a):
    f = recover(model(p, a))
    n = sp.lcm([sp.denom(m) for g in f for m in sp.Poly(g, x, u, v).coeffs()])
    assert int(n) % P != 0
    z = sp.Symbol('z')
    eq = sp.Matrix(COORDS).dot(sp.Matrix([x, u, v])*z-n*f)
    g = sp.hessian(eq, [z, x, u, v]).det().expand()
    return n, sp.Poly(g, *COORDS, modulus=P).as_expr()


def contact():
    h = sp.Poly(BRANCH, t).exquo(sp.Poly((t-5)**2, t))
    n, d = determinant(QUINTIC, A)
    return mod(h.eval(5)), mod(h.discriminant()), n, smooth(d, COORDS)


if __name__ == '__main__':
    print('residual value, discriminant, scale, quartic smooth:', contact())
