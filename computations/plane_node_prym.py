"""Projection directions for a one-node seven-point scheme."""
from collections import Counter
from itertools import combinations
from math import gcd

import sympy as sp

distinct = [(i, i*i, 1) for i in (0, 1, 2, 4)]+[(0, 1, 0), (1, 8, 0), (1, 11, 0)]
double = [(i, i*i, 1) for i in (1, 2, 3, 4, 5)]+[(0, -1, 1)]*2
tangent = (1, 12, 0)


def line(a, b):
    x, y, z = sp.Matrix(a).cross(sp.Matrix(b))
    h = gcd(int(x), int(y), int(z))
    if next(k for k in (x, y, z) if k) < 0:
        h = -h
    return tuple(i//h for i in (x, y, z))


def profile(points, direction=None):
    rows = []
    for i, a in enumerate(points):
        c = Counter(line(a, b if a != b else direction)
                    for j, b in enumerate(points) if i != j)
        rows.append(sorted(c.values()))
    return rows


def conic_tests(points, direction=None):
    def row(x, y, z):
        return sp.Matrix([[x*x, x*y, y*y, x*z, y*z, z*z]])

    rows = [row(*a) for a in points]
    if direction is not None:
        t = sp.Symbol("t")
        rows[-1] = row(*(a+t*b for a, b in zip(points[-1], direction))).diff(t).subs(t, 0)
    return [sp.Matrix.vstack(*(rows[j] for j in indices)).det()
            for indices in combinations(range(7), 6)
            if direction is None or 6 not in indices or 5 in indices]


if __name__ == "__main__":
    for points, direction in [(distinct, None), (double, tangent)]:
        print("multiplicities", profile(points, direction))
        print("conic determinants", conic_tests(points, direction))
