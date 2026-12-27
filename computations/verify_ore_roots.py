"""Four maximal configurations of collinear matchings of the six lines.

Coordinates are dual points. The four witnesses live in Q(sqrt(5)),
Q(sqrt(-3)), Q(i) and Q(sqrt(-3)), respectively.
"""
from itertools import combinations

from sympy import I, Matrix, expand, sqrt

if __package__:
    from .verify_ore_lagrangian import BITS, EDGES, MATCHINGS
else:
    from verify_ore_lagrangian import BITS, EDGES, MATCHINGS


def examples():
    a = (1 + sqrt(5)) / 2
    b = (-1 + I * sqrt(3)) / 2
    c = -b - 1
    return {
        "icosahedron": ((0, 1, a), (0, 1, -a), (1, a, 0),
                        (1, -a, 0), (a, 0, 1), (-a, 0, 1)),
        "two triangles": ((1, 0, 0), (0, 1, 0), (0, 0, 1),
                          (1, 1, 1), (1, b, c), (1, c, b)),
        "octahedron": tuple((1, x, x*x) for x in (0, 1, -1, I, -I)) + ((0, 0, 1),),
        "hexagon": tuple((1, x, x*x) for x in (1, -1, b, -b, c, -c)),
    }


def det(columns):
    return expand(Matrix.hstack(*columns).det(method="berkowitz"))


def check(points):
    columns = list(map(Matrix, points))
    collinear = sum(det(triple) == 0 for triple in combinations(columns, 3))
    conic = det([Matrix([a*a, b*b, c*c, a*b, a*c, b*c]) for a, b, c in points])
    joins = {BITS[i, j]: columns[i].cross(columns[j]) for i, j in EDGES}
    roots = [m for m in MATCHINGS if det([v for e, v in joins.items() if e & m]) == 0]
    # Neighbors have no paired edge in common in the original six letters.
    degrees = sorted(sum((m & n) == 0 for n in roots) for m in roots)
    return collinear, conic, roots, degrees


if __name__ == "__main__":
    for name, config in examples().items():
        triples, determinant, representatives, neighbors = check(config)
        print(name, triples, determinant, len(representatives), neighbors)
