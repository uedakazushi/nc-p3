"""Discriminant form and mirrors for the unbased Walsh period lattice.

An element of the discriminant is stored as the three coordinates of
16*x mod 16*M. A lift in M^* is obtained by dividing by 16.
"""

from functools import cache
from itertools import product

import sympy as sp

from walsh_mukai import GRAM, SHIFT

REV = sp.ImmutableMatrix([[1, 0, 0], [0, -1, 0], [0, 1, 1]])
T = sp.ImmutableMatrix(16*GRAM.inv())
G = tuple(tuple(int(a) for a in row) for row in GRAM.tolist())


def residue(col):
    return tuple(int(a % 16) for a in col)


@cache
def disc():
    # A closed generating set suffices since both signs of each generator occur.
    todo = [(0, 0, 0)]
    seen = set(todo)
    for x in todo:
        for i in range(3):
            y = residue(sp.Matrix(x)+T[:, i])
            if y not in seen:
                todo.append(y)
                seen.add(y)
    return tuple(sorted(todo))


@cache
def pair(x, y):
    """Return 16 times the rational pairing on these representatives."""
    n = sum(a*b*c for a, row in zip(x, G) for b, c in zip(y, row))
    assert n % 16 == 0
    return n//16


def q(x):
    return pair(x, x) % 32


def order(x):
    return next(d for d in (1, 2, 4, 8, 16) if all(d*y % 16 == 0 for y in x))


def all_triples():
    cols = [[x for x in disc() if q(x) == T[i, i] % 32] for i in range(3)]
    maps = {tri for tri in product(*cols)
            if all((pair(tri[i], tri[j])-T[i, j]) % 16 == 0
                   for i, j in ((0, 1), (0, 2), (1, 2)))}
    return tuple(map(len, cols)), maps


def action(mat):
    return tuple(residue(mat*T[:, i]) for i in range(3))


@cache
def lifts():
    return {action(s*SHIFT**i*REV**j): (s, i, j)
            for s, i, j in product((1, -1), range(4), range(2))}


def orbit(x):
    return {residue(s*SHIFT**i*sp.Matrix(x)) for i, s in product(range(4), (-1, 1))}


def mirror_action(x, d, n):
    col = sp.Matrix(x)/16
    m = sp.eye(3)-sp.Rational(d*d, n)*col*col.T*GRAM
    assert all(a.is_Integer for a in m*T)
    return lifts()[action(m)]


def mirrors():
    result = []
    for d in (1, 2, 4, 8, 16):
        for n in (d, d//2):
            if not n:
                continue
            xs = {x for x in disc() if order(x) == d and
                  (d*d*q(x)-32*n) % (32*d*d) == 0}
            if xs:
                x = min(xs)
                assert orbit(x) == xs
                result.append((d, n, len(xs), x, mirror_action(x, d, n)))
    return result


if __name__ == '__main__':
    sizes, maps = all_triples()
    assert maps == set(lifts())
    print('Group order, column choices, lifts:', len(disc()), sizes, len(maps))
    for row in mirrors():
        print(row)
