"""Cubic Cremona involution of the net with Klein discriminant."""

from functools import cache
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_fano import QUADRICS, rank
from plane_cayley_theta import KLEIN, VERTEX, octad

X = sp.symbols('x:4')


def equations(x):
    return sp.Matrix.vstack(*[sp.Matrix(x).T*m for m in QUADRICS])


@cache
def involution():
    m = equations(X)
    return tuple((-1)**i * m[:, [k for k in range(4) if k != i]].det()
                 for i in range(4))


def compose():
    f = involution()
    return tuple(sp.expand(g.xreplace(dict(zip(X, f)))) for g in f)


def blowup_chart():
    b, u, v = sp.symbols('b u v')
    vec = sp.Matrix([b, b*u, b*v])
    return (vec*vec.T).applyfunc(lambda entry: sp.cancel(entry/b**2))


if __name__ == '__main__':
    double = compose()
    print('cubic map:', involution())
    print('common degree on squaring:', sp.total_degree(sp.cancel(double[0]/X[0])))
    print('quotient chart:', blowup_chart())
