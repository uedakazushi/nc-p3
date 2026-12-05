"""Verify the square-map certificates for finite secant intersections."""

from itertools import combinations

import sympy as sp
from sympy.polys.matrices import DomainMatrix


ORDINARY_BASIS = [
    (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4), (1, 5), (2, 4), (2, 5)
]


def square_chart(field, a, b, determinant, selected=ORDINARY_BASIS):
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
    indices = [used.index(pair) for pair in selected]
    left_basis = columns([left[i] for i in indices])
    right_basis = columns([right[i] for i in indices])
    assert left_basis.det() == field.from_sympy(determinant)
    square_map = right_basis * left_basis.inv()
    assert square_map * columns(left) == columns(right)
    return square_map, edge, square, columns


def verify_three_matches():
    c, d, t = sp.symbols("c d t")
    field = sp.QQ.frac_field(c, d, t)
    a = list(map(field.from_sympy, [1 + t, c + t, -1 - t, -1 - t, d, 1 - c - d]))
    b = list(map(field.from_sympy, [1, c, -1, -1, d, 1 - c - d]))
    determinant = -d**7 * (c - 1) * (c + t)**3 * (t + 1)**7 * (c + d - 1)**2
    square_map, edge, square, columns = square_chart(field, a, b, determinant)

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


def verify_two_matches():
    c, e, d, t = sp.symbols("c e d t")
    field = sp.QQ.frac_field(c, e, d, t)
    a = list(map(field.from_sympy, [1 + t, c + t, -1 - t, e - t, d, -c - e - d]))
    b = list(map(field.from_sympy, [1, c, -1, e, d, -c - e - d]))
    determinant = -d**7 * (c - 1) * (c + t)**3 * (t - e) * (t + 1)**6 * (c + d + e)**2
    square_map, edge, square, columns = square_chart(field, a, b, determinant)

    U = edge(a, 4, 5)
    V = edge(a, 0, 2)
    W = list(map(field, [1, 0, 0, 1]))
    for vector in (U, V, W, [x + y for x, y in zip(U, V)],
                   [x + y for x, y in zip(U, W)]):
        vector_square = columns([square(vector)])
        assert square_map * vector_square == vector_square

    cross = [
        mixed - left - right
        for mixed, left, right in zip(
            square([x + y for x, y in zip(V, W)]), square(V), square(W)
        )
    ]
    image = (square_map * columns([cross])).to_list()
    assert contract(image) == [
        field.from_sympy(t * (1 + t) * value)
        for value in (-1, -1/c, -1, 1/e)
    ]


def contract(column):
    indices = [(i, j) for i in range(4) for j in range(i, 4)]
    normal = [1, 1, -1, -1]
    return [
        sum(
            normal[j] * column[indices.index((min(i, j), max(i, j)))][0]
            for j in range(4)
        )
        for i in range(4)
    ]


def verify_one_match():
    c, e, f, d, t = sp.symbols("c e f d t")
    field = sp.QQ.frac_field(c, e, f, d, t)
    last = -1 - c - e - f - d
    a = list(map(field.from_sympy, [1 + t, c + t, e - t, f - t, d, last]))
    b = list(map(field.from_sympy, [1, c, e, f, d, last]))
    determinant = (
        -d**7 * (c - 1) * (c + t)**3 * (t - e)**3 *
        (t - f) * (t + 1)**3 * last**2
    )
    chart = square_chart(field, a, b, determinant)
    verify_one_match_plane(field, a, chart, t, (1, 1/c, -1/e, -1/f))

    # When both missing pairs have equal coefficients, choose another basis.
    # Its inverse formula for the square map has a removable pole at d=-1-e.
    exceptional_field = sp.QQ.frac_field(e, d, t)
    last = -2 - 2*e - d
    a = list(map(exceptional_field.from_sympy, [1 + t, 1 + t, e - t, e - t, d, last]))
    b = list(map(exceptional_field.from_sympy, [1, 1, e, e, d, last]))
    determinant = -d**8 * (t - e)**5 * (t + 1)**5 * (d + e + 1) * (d + 2*e + 2)
    selected = [(0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3),
                (1, 4), (2, 4), (2, 5), (3, 4)]
    chart = square_chart(exceptional_field, a, b, determinant, selected)
    verify_one_match_plane(exceptional_field, a, chart, t, (1, 1, -1/e, -1/e))
    square_map = chart[0].to_Matrix()
    for entry in square_map:
        assert sp.denom(sp.cancel(entry * e * last)) == 1


def verify_one_match_plane(field, a, chart, t, contraction_values):
    square_map, edge, square, columns = chart
    U = edge(a, 4, 5)
    V = list(map(field, [1, 0, 1, 0]))
    W = list(map(field, [1, 0, 0, 1]))
    for vector in (U, V, W, [x + y for x, y in zip(U, V)],
                   [x + y for x, y in zip(U, W)]):
        vector_square = columns([square(vector)])
        assert square_map * vector_square == vector_square
    cross = [
        mixed - left - right
        for mixed, left, right in zip(
            square([x + y for x, y in zip(V, W)]), square(V), square(W)
        )
    ]
    image = (square_map * columns([cross])).to_list()
    assert contract(image) == [field.from_sympy(t * value) for value in contraction_values]


if __name__ == "__main__":
    verify_three_matches()
    verify_two_matches()
    verify_one_match()
    print("PASS: finite secant square maps and the common-plane certificates")
