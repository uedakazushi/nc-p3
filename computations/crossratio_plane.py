"""Moving a projection center along a line, including the triple collisions."""

from collections import Counter
from itertools import combinations

import sympy as sp

from plane_geiser import from_seven

u, v = sp.symbols('u v')
centers = sp.Matrix([4*u, 4*v, -u-2*v])
binary = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0),
          (1, 0, 1), (0, 1, 1), (1, 1, 1)]
a, b, c = (3, -1, 5), (5, 2, 6), (7, 11, 13)


def configurations():
    for moves in ({}, {3: (1, 1, 3)}, {3: a}, {0: a}, {0: a, 3: b},
                  {0: a, 1: b}, {0: a, 1: b, 2: c}):
        yield [moves.get(i, p) for i, p in enumerate(binary)]


def degree_table(points):
    """The two products of bracket forms are binary quadrics.

    Removing the common divisor accounts for the fixed line in a pencil.
    """
    if any(x+2*y+4*z == 0 for x, y, z in points):
        raise ValueError('The center line must miss the seven points')
    from_seven(points)
    ids = range(len(points))
    triples = [t for t in combinations(ids, 3) if sp.Matrix([points[i] for i in t]).det() == 0]
    p = list(map(sp.Matrix, points))
    s = {(i, j): sp.expand(p[i].cross(p[j]).dot(centers)) for i, j in combinations(ids, 2)}
    groups = Counter()
    for I in combinations(ids, 4):
        i, j, k, l = I
        num, den = s[i, j]*s[k, l], s[i, k]*s[j, l]
        degree = 2-sp.Poly(sp.gcd(num, den), u, v).total_degree()
        active = [t for t in triples if set(t) <= set(I)]
        assert degree == 2-len(active)
        groups[degree] += 1
    return len(triples), groups[1], groups[2]


def conic_projection(cusp=False):
    """Two conic configurations at infinity, tested at two cross-ratios."""
    points = [(i*i if cusp else sp.Rational(1, i), i) for i in range(1, 8)]
    def cross(i, j):
        x, y = points[i]
        a0, b0 = points[j]
        return (y-b0)*u-(x-a0)*v
    ratios = [sp.cancel(cross(0, 1)*cross(2, j)/(cross(0, 2)*cross(1, j)))
              for j in (3, 4)]
    jets = []
    for f in ratios:
        left = f.subs(u, 1)
        if cusp:
            assert left.diff(v).subs(v, 0) == 0
            jets.append([left.diff(v, j).subs(v, 0)/sp.factorial(j) for j in (2, 3)])
        else:
            right = f.subs(v, 1)
            assert left.subs(v, 0) == right.subs(u, 0)
            jets.append([left.diff(v).subs(v, 0), right.diff(u).subs(u, 0)])
    return sp.Matrix(jets).det()


if __name__ == '__main__':
    for pts in configurations():
        print("Triples and counts by degree", degree_table(pts))
    print("Node and cusp determinants", conic_projection(), conic_projection(True))
