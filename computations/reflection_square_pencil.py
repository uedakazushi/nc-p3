"""A symmetric determinant pencil and its four double-sixes over Qbar."""

from itertools import permutations
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_critical import X, hesse, skew


def determinant_difference():
    g, m = hesse(sp.Symbol('a'))
    s = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f's{min(i,j)}{max(i,j)}'))
    b = sp.Matrix(sp.symbols('u v w'))
    t = sp.Symbol('t')
    target = (m.det() + t*(m.adjugate()*s).trace()
              + t**2*((s.adjugate()*m).trace() + 2*g.subs(dict(zip(X, b))).dot(sp.Matrix(X)))
              + t**3*(s.det() + b.dot(s*b)))
    return sp.expand((m+t*(s+skew(b))).det() - target)


def fibre():
    """Solve 2G(b)=(5,5,5). Differences factor as (x-y)(x+y-4z)."""
    g, m = hesse()
    s = sp.diag(1, 2, 3)
    r = sp.sqrt(sp.Rational(5, 13))
    lines = {(1, 1, 1)} | set(permutations((r, r, 3*r)))
    data = {}
    for v in lines:
        for sign in (1, -1):
            b = sign*sp.Matrix(v)
            p = dict(zip(X, b))
            data[tuple(b)] = (tuple(2*g.subs(p)), m.det().subs(p), (s+skew(b)).det())
    return data


if __name__ == '__main__':
    print('determinant difference:', determinant_difference())
    d = fibre()
    print('points and constants:', len(d), sorted(v[-1] for v in d.values()))
