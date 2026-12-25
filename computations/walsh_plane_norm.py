"""An exact example of contact, conic exchange and the norm lattice."""

from functools import cache
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_duality import model, factors

x, y, z, w, W = sp.symbols("x y z w W")
m, linear = x*y, x+2*y
F = m**2+z*(x**3+y**3)+z**4
Q = m-linear**2/2+2*z**2
G = sp.expand(Q**2-F)


@cache
def unit_charts(form):
    variables = (x, y, z)
    result = []
    for p in variables:
        g = sp.groebner([sp.diff(form, v).subs(p, 1) for v in variables],
                        *(u for u in variables if u != p), order='grevlex', domain=sp.QQ)
        result.append(g.reduce(sp.Integer(1))[1] == 0)
    return tuple(result)


def exchanged():
    S = (w**4+2*Q*w**2+F).subs(z, 0)
    T = (W**4+2*Q*W**2+G).subs(z, 0)
    C = (w**2-linear*w+m)*(w**2+linear*w+m)
    L = (W**2-linear**2/2)*(W**2+2*m-linear**2/2)
    return sp.expand(S-C), sp.expand(T-L)


def norm_lattice():
    D, J = model()
    return factors(4*D.inv()), (sp.eye(14)+J)*(sp.eye(14)-J)


if __name__ == "__main__":
    print("charts:", unit_charts(F), unit_charts(G))
    print("factorization:", exchanged())
    print("index:", sp.prod(norm_lattice()[0]))
