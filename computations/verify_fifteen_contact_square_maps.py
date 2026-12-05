"""Verify the two partial-frame linear normal forms for the fifteen-site proof."""
from itertools import combinations

from sympy import Matrix, Rational, eye, zeros


PAIRS = list(combinations(range(4), 2))
MONOMIALS = [(i, i) for i in range(4)] + PAIRS
VERTICES = [eye(4).col(i) for i in range(4)] + [Matrix([1, 1, 1, 1])]
ALL_EDGES = set(combinations(range(5), 2))


def product(left, right):
    return Matrix(
        [
            left[i] * right[j] + (left[j] * right[i] if i != j else 0)
            for i, j in MONOMIALS
        ]
    )


def mapping_constraints(vector, target):
    return [
        Matrix(1, 100, [vector[j] * covector[i] for i in range(10) for j in range(10)])
        for covector in target.T.nullspace()
    ]


def constraints(missing):
    rows = []
    for vertex in VERTICES:
        square = product(vertex, vertex)
        rows.extend(mapping_constraints(square, square))
    for i, j in sorted(ALL_EDGES - missing):
        left, right = VERTICES[i], VERTICES[j]
        pair = product(left, right)
        target = Matrix.hstack(product(left, left), pair, product(right, right))
        rows.extend(mapping_constraints(pair, target))
    return Matrix.vstack(*rows)


def add_col(matrix, column, value):
    position = MONOMIALS.index(column)
    matrix[:, position] = matrix[:, position] + value


def diagonal(i):
    return eye(10).col(i)


def adjacent(parameters):
    rho, a, b, c, d, e, f = parameters
    half = Rational(1, 2)
    square = product(VERTICES[4], VERTICES[4])
    matrix = rho * eye(10)
    columns = {
        (1, 1): -2 * a * diagonal(1),
        (2, 2): -2 * b * diagonal(2),
        (3, 3): -2 * (c + d) * diagonal(3),
        (0, 1): half * e * square + a * diagonal(1) - b * diagonal(2) - c * diagonal(3),
        (0, 2): half * f * square - a * diagonal(1) + b * diagonal(2) - d * diagonal(3),
        (0, 3): (c + d) * diagonal(3),
        (1, 2): a * diagonal(1) + b * diagonal(2),
        (1, 3): c * diagonal(3),
        (2, 3): d * diagonal(3),
    }
    for pair, value in columns.items():
        add_col(matrix, pair, value)
    return matrix


def disjoint(parameters):
    rho, a1, a2, c3, c4, e, f = parameters
    half = Rational(1, 2)
    square = product(VERTICES[4], VERTICES[4])
    matrix = rho * eye(10)
    for i, a in enumerate((a1, a2)):
        add_col(matrix, (i, i), a * diagonal(i))
        for j, c in enumerate((c3, c4), start=2):
            add_col(matrix, (i, j), half * (-a * diagonal(i) + c * diagonal(j)))
    add_col(matrix, (2, 2), -c3 * diagonal(2))
    add_col(matrix, (3, 3), -c4 * diagonal(3))
    add_col(matrix, (0, 1), half * (f * square - c3 * diagonal(2) - c4 * diagonal(3)))
    add_col(matrix, (2, 3), half * (e * square + a1 * diagonal(0) + a2 * diagonal(1)))
    return matrix


def main():
    for name, missing, normal_form in (
        ("adjacent", {(0, 1), (0, 2)}, adjacent),
        ("disjoint", {(0, 1), (2, 3)}, disjoint),
    ):
        equations = constraints(missing)
        basis = Matrix.hstack(
            *(normal_form(eye(7).col(i)).reshape(100, 1) for i in range(7))
        )
        assert equations.rank() == 93
        assert basis.rank() == 7
        assert equations * basis == zeros(equations.rows, 7)
        print(f"PASS: {name} missing edges, exact seven-dimensional normal form")


if __name__ == "__main__":
    main()
