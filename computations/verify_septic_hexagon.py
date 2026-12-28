"""Finite checks for the contracted plane and the marked conic calculations.

Compute monomial syzygies and derivations by linear algebra, without using
the decomposition of T^1. The proof for all degrees is in septic_hexagon.tex.
"""
from itertools import combinations, combinations_with_replacement, product

from sympy import Matrix, Rational, SparseMatrix


def order_pair(i, j):
    return tuple(sorted((i, j)))


vertices = tuple(range(6))
forbidden = tuple(pair for pair in combinations(vertices, 2)
                  if (pair[1] - pair[0]) not in (1, 5))


def minors():
    """Use consecutive off-diagonal entries alternately sharing row and column."""
    entries = ((0, 1), (0, 2), (1, 2), (1, 0), (2, 0), (2, 1))
    numbers = {a: i for i, a in enumerate(entries)}
    terms = []
    for (i, j), (a, b) in product(combinations(range(3), 2), repeat=2):
        pairs = [((i, a), (j, b)), ((i, b), (j, a))]
        terms += [order_pair(numbers[x], numbers[y]) for x, y in pairs
                  if x in numbers and y in numbers]
    return sorted(terms)


def monomials(d):
    if d < 0:
        return []
    return [m for m in combinations_with_replacement(vertices, d)
            if all(i not in m or j not in m for i, j in forbidden)]


def multiply(i, m):
    return tuple(sorted((*m, i)))


def deformation(d):
    """Dimension of the quotient for images homogeneous of degree d.

    Coordinates are (forbidden pair, surviving monomial of degree d).
    Relations are compared as polynomials of degree d+1. A coordinate
    hitting a forbidden monomial drops out by multiplication.
    """
    outputs = monomials(d)
    higher = set(monomials(d + 1))
    coords = {a: j for j, a in enumerate(product(forbidden, outputs))}
    equations = {}
    triples = [(i, j, k) for i in vertices for j, k in combinations(vertices, 2)
               if order_pair(i, j) in forbidden and order_pair(i, k) in forbidden]
    for i, j, k in triples:
        for m in outputs:
            for a, b, coeff in ((j, k, 1), (k, j, -1)):
                target = multiply(b, m)
                if target in higher:
                    index = coords[order_pair(i, a), m]
                    equations.setdefault((i, j, k, target), {})[index] = coeff
    relations = SparseMatrix(len(equations), len(coords), {
        (i, j): c for i, row in enumerate(equations.values()) for j, c in row.items()
    })
    changes = list(product(vertices, monomials(d - 1)))
    data = {}
    for col, (i, m) in enumerate(changes):
        for j in vertices:
            key = order_pair(i, j), multiply(j, m)
            if key in coords:
                data[coords[key], col] = 1
    derivations = SparseMatrix(len(coords), len(changes), data)
    assert (relations * derivations).is_zero_matrix
    rank = derivations.rank()
    quotient = len(coords) - relations.rank() - rank
    if d > 0:
        axes = SparseMatrix(len(coords), 6, {
            (coords[order_pair((i - 1) % 6, (i + 1) % 6), (i,) * d], i): 1
            for i in vertices
        })
        assert (relations * axes).is_zero_matrix
        assert derivations.row_join(axes).rank() == rank + 6
    return quotient


def conic_kernel(points, i, j):
    """Normals satisfying equality of two projections modulo a vector field."""
    n = len(points)
    rows = []
    for k, t in enumerate(points):
        if k in (i, j):
            continue
        row = [0] * n
        row[i] = Rational(1, points[i] - t)
        row[j] = Rational(-1, points[j] - t)
        row[k] = -row[i] - row[j]
        rows.append(row + [-1, -t, -t * t])
    linear = Matrix(rows)
    # The last three columns uniquely specify the auxiliary quadratic.
    assert linear[:, n:].rank() == 3
    quartics = Matrix([[t ** power for power in range(5)] for t in points])
    projected = Matrix.hstack(*(v[:n, :] for v in linear.nullspace()))
    assert quartics.row_join(projected).rank() == quartics.rank()
    return projected.rank()


def main():
    assert minors() == list(forbidden)
    dimensions = [deformation(d) for d in range(6)]
    print("image degrees 0 through 5, T1 dimensions", dimensions)
    assert dimensions == [0, 6, 6, 6, 6, 6]
    for n in range(5, 10):
        points = [j * (j + 2) for j in range(n)]
        assert all(conic_kernel(points, i, j) == 5 for i, j in combinations(range(n), 2))
    print("projected conic normals: all pairs, sample sizes 5 through 9")


if __name__ == "__main__":
    main()
