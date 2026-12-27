"""Weighted resolutions of the Segre cubic for the marked 2-torsion component Q_{4,2}."""
from collections import Counter
from itertools import combinations

import sympy as sp
from negative_split_pair import LABELS, distribution
from reflection_humbert import PENTADS, coordinates


WEIGHTS = (4, 4, 3, 3, 3, 3)


def nodes():
    for side in combinations(sorted(LABELS), 3):
        if 0 not in side:
            continue
        points = [(0, 1) if i in side else (1, 0) for i in range(6)]
        xs = coordinates(points)
        assert xs[0]
        yield side, tuple(int(x/xs[0]) for x in xs)


def match_support(side):
    def crosses(m):
        return all((i in side) != (j in side) for i, j in m)
    return [sum(crosses(m) for m in p) for p in PENTADS]


def check_chart():
    # Coordinates at one node. The left and right anchors are 0 and infinity.
    x, y, z, w = sp.symbols('x y z w')
    points = [(0, 1), (x, 1), (y, 1), (1, 0), (1, z), (1, w)]
    xs = coordinates(points)
    variables = (x, y, z, w)
    coefficients = []
    for g in xs:
        p = sp.Poly(g, *variables)
        assert all(i+j == k+l for (i, j, k, l), _ in p.terms())
        coefficients.append([p.coeff_monomial(q) for q in (1, x*z, x*w, y*z, y*w)])
    return sp.Matrix(coefficients).rank()


def summary():
    report = Counter()
    for side, xs in nodes():
        assert sorted(xs) == [-1]*3+[1]*3
        assert match_support(side) == [2]*6
        weight = sum(WEIGHTS[i] for i in side)
        report[distribution(side), weight] += 1
    return report


if __name__ == '__main__':
    print('Projective nodes:', len({p for _, p in nodes()}))
    print('Chart rank:', check_chart())
    for data, count in sorted(summary().items()):
        print(*data, count)
