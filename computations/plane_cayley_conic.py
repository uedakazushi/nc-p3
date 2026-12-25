"""Degree-five covariant of a plane quartic and its eight intersection points."""
from functools import cache
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_luroth_trace_form import quartic, U, P
from plane_cayley_spin import NODE, LINES

PAIRS = list(combinations_with_replacement(range(3), 2))


def middle(g):
    p = sp.Poly(g, *U, modulus=P)
    assert p.is_homogeneous and p.total_degree() == 4

    def entry(i, j):
        powers = [(i+j).count(a) for a in range(3)]
        coeff = prod(factorial(a) for a in powers)*pow(24, -1, P)
        return int(p.nth(*powers))*coeff % P

    return sp.Matrix([[entry(i, j) for j in PAIRS] for i in PAIRS])


def basis(i, j):
    a = sp.zeros(3)
    a[i, j] = a[j, i] = 1 if i == j else pow(2, -1, P)
    return a


@cache
def covariant(g):
    m = middle(g)
    adj = m.adjugate() % P
    b = [basis(*x) for x in PAIRS]
    a = [x.adjugate() for x in b]
    c = sum((adj[i, j]*((x+y).adjugate()-a[i]-a[j])
             for i, x in enumerate(b) for j, y in enumerate(b)), sp.zeros(3))
    return m.det() % P, c % P


def transverse(g, c):
    h = sp.Matrix(U)
    f = h.dot(c*h)
    jac = sp.Matrix([g.diff(x) for x in U]).cross(c*h)
    for x in U:
        z = [y for y in U if y != x]
        if list(sp.groebner([a.subs(x, 1) for a in [g, f, *jac]], *z, modulus=P)) != [1]:
            return False
    return True


def examples():
    for g in (quartic(), NODE.det().expand(), LINES.det().expand()):
        d, c = covariant(g)
        yield d, c.det() % P, transverse(g, c)


if __name__ == '__main__':
    print('middle, conic, transverse:', list(examples()))
