"""The six-point scheme on the cubic at infinity and its anticanonical map."""

from functools import cache
from itertools import product
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_critical import A, X, hesse

M = hesse()[1]
H = M.det()
ADJ = M.adjugate()


def cubics(a=A):
    return (-ADJ*a*sp.Matrix(X)).applyfunc(sp.expand)


@cache
def six():
    gb = sp.groebner([H, *cubics()], *X, order='grlex', domain=sp.QQ)
    return tuple(p.LM(order=gb.order).exponents for p in gb.polys)


def hilbert(n):
    leading = six()
    return sum(not any(all(a >= b for a, b in zip(exp, m)) for m in leading)
               for i in range(n+1) for j in range(n+1-i) for exp in [(i, j, n-i-j)])


def restriction():
    """A -> adj(M) A x in three copies of the cubics modulo the curve."""
    basis = [(i, j, 3-i-j) for i in range(4) for j in range(4-i)]
    result = []
    for i, j in product(range(3), repeat=2):
        a = sp.zeros(3)
        a[i, j] = 1
        terms = [sp.Poly(sp.rem(p, H, *X, domain=sp.QQ), *X) for p in cubics(a)]
        result.append([p.coeff_monomial(m) for p in terms for m in basis])
    return sp.Matrix(result).T


def anticanonical():
    """Equation at (y:s) with y=-adj(M)Ax, s=det(M)."""
    return M.xreplace(dict(zip(X, cubics()))) + H*A


if __name__ == '__main__':
    print('Hilbert function:', [hilbert(i) for i in range(8)])
    print('dimension of restriction:', restriction().rank())
    print('cubic identity:', anticanonical().det().expand())
