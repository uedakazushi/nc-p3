"""Cayley octad with Klein discriminant: polar lines and the vertex curve."""

from functools import cache
from itertools import combinations

import sympy as sp

u, v, w = sp.symbols('u v w')
P = 29
KLEIN = u**3*v + v**3*w + w**3*u
M = sp.Matrix([[-2*w, 0, 0, u], [0, -2*u, 0, v], [0, 0, -2*v, w],
               [u, v, w, 0]])
VERTEX = sp.Matrix([u*u*v, v*v*w, w*w*u, 2*u*v*w])


def octad():
    return [(0, 0, 0, 1)] + [(a, pow(a, 4, P), pow(a, 2, P), 1)
                             for a in range(1, P) if pow(a, 7, P) == 1]


def polar(p, q):
    f = (sp.Matrix(p).T * M * sp.Matrix(q))[0].expand()
    row = [int(f.coeff(y)) % P for y in (u, v, w)]
    inv = pow(next(x for x in row if x), -1, P)
    return tuple((inv*x) % P for x in row)


@cache
def lines():
    pts = octad()
    return {(i, j): polar(pts[i], pts[j]) for i, j in combinations(range(8), 2)}


def split_contacts(line):
    a, b, c = line
    f = KLEIN.subs(u, -b*v-c*w)
    assert a == 1
    p = sp.Poly(f, v, w, modulus=P)
    # Check the binary quartic is a nonzero scalar times a square,
    # allowing a contact at infinity.
    exps = sp.Poly(p.as_expr().subs(w, 1), v, modulus=P)
    return not exps.is_zero and exps.degree() % 2 == 0 and all(
        k % 2 == 0 for _, k in exps.factor_list()[1])


if __name__ == '__main__':
    print('determinant:', sp.expand(M.det()))
    print('vertex:', list((M*VERTEX).applyfunc(sp.expand)))
    print('points, lines, contacts:', len(octad()), len(set(lines().values())),
          sum(map(split_contacts, lines().values())))
