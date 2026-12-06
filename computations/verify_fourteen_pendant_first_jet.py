#!/usr/bin/env python3
"""Bound the outward coefficient patterns for the four-cycle with a pendant edge."""

from collections import Counter
from itertools import combinations, product

from sympy import Matrix, expand, eye, linear_eq_to_matrix, symbols, zeros

from verify_fourteen_five_cycle_second_jet import excludes

VERTICES = (1, 2, 3, 4, 5)
EDGES = ((1, 2), (1, 4), (1, 5), (2, 3), (3, 4))
LAMBDA = symbols("l1:6")
A, B, C = (symbols(f"{name}:5") for name in ("a", "b", "c"))
VARIABLES = LAMBDA + A + B + C
NEIGHBORS = {
    i: tuple(j for j in VERTICES if tuple(sorted((i, j))) in EDGES) for i in VERTICES
}
OUTWARD = {
    i: tuple((C if i < j else A)[EDGES.index(tuple(sorted((i, j))))]
             for j in NEIGHBORS[i])
    for i in VERTICES
}
QUOTIENT_ENTRIES = (*combinations(range(1, 4), 2), *((i, i) for i in range(1, 4)))


def square_images():
    vectors = {i: eye(4).col(j) for j, i in enumerate((1, 2, 4, 5))}
    vectors[3] = -sum(vectors.values(), zeros(4, 1))
    images = {(i, i): LAMBDA[i - 1] * v * v.T for i, v in vectors.items()}
    residual = {i: -images[i, i] for i in VERTICES}
    for n, (i, j) in enumerate(EDGES):
        x, y = vectors[i], vectors[j]
        image = A[n] * x * x.T + B[n] * (x * y.T + y * x.T) / 2 + C[n] * y * y.T
        images[i, j] = image
        residual[i] -= image
        residual[j] -= image
    images[1, 3] = residual[1]
    images[3, 5] = residual[3] - residual[1]
    triangle = (2, 4, 5)
    residual[5] -= images[3, 5]
    for i, j in combinations(triangle, 2):
        k = next(k for k in triangle if k not in (i, j))
        images[i, j] = (residual[i] + residual[j] - residual[k]) / 2
    return vectors, images


def vertex_basis(i):
    neighbors = NEIGHBORS[i]
    other = tuple(j for j in VERTICES if j not in (i, *neighbors))
    return (i, *neighbors, *other)[:4]


def quotient_rows():
    vectors, images = square_images()
    rows = {}
    for i in VERTICES:
        basis = vertex_basis(i)
        inv = Matrix.hstack(*(vectors[j] for j in basis)).inv()
        columns = []
        for j in basis[1:]:
            matrix = inv * images[tuple(sorted((i, j)))] * inv.T
            columns.append([expand(matrix[r, c]) for r, c in QUOTIENT_ENTRIES])
        rows[i] = Matrix(columns).T
    return rows


def coefficient_branch(pattern, rows):
    units = [*LAMBDA, *B]
    linear = []
    for i, mask in zip(VERTICES, pattern):
        for j, coefficient in enumerate(OUTWARD[i]):
            (units if mask & (1 << j) else linear).append(coefficient)
        if i in (2, 3, 4) and mask:
            allowed = {3 + j for j in range(2) if mask & (1 << j)}
            linear.extend(rows[i][r, 2] for r in range(6) if r not in allowed)
    kernel = linear_eq_to_matrix(linear, VARIABLES)[0].nullspace()
    if not kernel:
        return None
    parameters = Matrix(1, len(kernel), symbols(f"p:{len(kernel)}"))
    values = dict(zip(VARIABLES, parameters * Matrix.hstack(*kernel).T))
    nonzero = [values[x] for x in units]
    if 0 in nonzero:
        return None
    equations = []
    for n, (i, j) in enumerate(EDGES):
        a, b, c = (values[coefficients[n]] for coefficients in (A, B, C))
        determinant = expand(values[LAMBDA[i - 1]] * values[LAMBDA[j - 1]] - b**2)
        if a == c == 0:
            equations.append(determinant)
        elif a == 0 or c == 0:
            nonzero.append(determinant)

    # At the leaf, project away from the used column if that column is nonzero.
    # If the used column is zero, independence of the others traps the tangent on the used line.
    retained = [j for j in range(6) if not (pattern[4] and j == 3)]
    leaf = rows[5].extract(retained, [1, 2]).subs(values, simultaneous=True)
    equations.extend(expand(leaf.extract(pair, [0, 1]).det())
                     for pair in combinations(range(leaf.rows), 2))
    return equations, nonzero, values


def reflect(pattern):
    reflected = {1: 1, 2: 4, 3: 3, 4: 2, 5: 5}
    nonzero = {
        (reflected[i], reflected[j])
        for i in VERTICES
        for bit, j in enumerate(NEIGHBORS[i])
        if pattern[i - 1] & (1 << bit)
    }
    return tuple(sum(1 << bit for bit, j in enumerate(NEIGHBORS[i]) if (i, j) in nonzero)
                 for i in VERTICES)


def surviving_patterns(rows):
    remaining = set()
    for pattern in product((1, 2, 4), range(4), range(4), range(4), range(2)):
        branch = coefficient_branch(pattern, rows)
        if branch is not None and not excludes(*branch[:2]):
            remaining.add(pattern)
    return remaining


def main():
    remaining = surviving_patterns(quotient_rows())
    assert Counter(pattern[0] for pattern in remaining) == {1: 40, 2: 40, 4: 21}
    assert {reflect(pattern) for pattern in remaining} == remaining
    orbits = {min(pattern, reflect(pattern)) for pattern in remaining}
    assert Counter(pattern[0] for pattern in orbits) == {1: 40, 4: 14}
    for pattern in sorted(orbits):
        print("".join(map(str, pattern)))
    print("reflection orbits", len(orbits))


if __name__ == "__main__":
    main()
