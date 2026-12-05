"""Verify the square-map certificates for three matched finite secants."""

from itertools import combinations

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def verify():
    c, d, t = sp.symbols("c d t")
    field = sp.QQ.frac_field(c, d, t)
    a = list(map(field.from_sympy, [1 + t, c + t, -1 - t, -1 - t, d, 1 - c - d]))
    b = list(map(field.from_sympy, [1, c, -1, -1, d, 1 - c - d]))

    # Fifth coordinates are determined by the hyperplane equations.
    nodes = [
        [field(int(i == j)) for j in range(4)]
        for i in range(5)
    ] + [[-field.one] * 4]

    def edge(coefficients, i, j):
        return [
            coefficients[j] * nodes[i][k] - coefficients[i] * nodes[j][k]
            for k in range(4)
        ]

    def square(vector):
        return [vector[i] * vector[j] for i in range(4) for j in range(i, 4)]

    def columns(vectors):
        return DomainMatrix(
            list(map(list, zip(*vectors))), (len(vectors[0]), len(vectors)), field
        )

    used = [p for p in combinations(range(6), 2) if p not in ((0, 1), (2, 3))]
    left = [square(edge(a, i, j)) for i, j in used]
    right = [
        [a[i] * a[j] / (b[i] * b[j]) * value for value in square(edge(b, i, j))]
        for i, j in used
    ]
    selected = [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3),
                (1, 4), (1, 5), (2, 4), (2, 5)]
    indices = [used.index(pair) for pair in selected]
    left_basis = columns([left[i] for i in indices])
    right_basis = columns([right[i] for i in indices])
    assert left_basis.det() == field.from_sympy(
        -d**7 * (c - 1) * (c + t)**3 * (t + 1)**7 * (c + d - 1)**2
    )
    square_map = right_basis * left_basis.inv()
    assert square_map * columns(left) == columns(right)

    matched = [edge(a, i, j) for i, j in [(4, 5), (0, 2), (0, 3)]]
    plane_columns = [square(vector) for vector in matched]
    plane_columns += [
        square([u + v for u, v in zip(matched[i], matched[j])])
        for i, j in combinations(range(3), 2)
    ]
    for vector in plane_columns[:5]:
        assert square_map * columns([vector]) == columns([vector])

    last = columns([plane_columns[5]])
    difference = square_map * last - last
    augmented = columns(plane_columns).hstack(difference)
    minor = augmented.extract([0, 1, 2, 4, 5, 7, 3], list(range(7)))
    assert minor.det() == field.from_sympy(d**4 * t * (t + 1)**10)


if __name__ == "__main__":
    verify()
    print("PASS: basis determinant, thirteen edge images, and tangent-plane minor")
