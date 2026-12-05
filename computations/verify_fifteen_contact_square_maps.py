"""Verify the partial-frame linear normal forms for the fifteen-site proofs."""
from itertools import combinations

from sympy import Matrix, Rational, eye, zeros


PAIRS = list(combinations(range(4), 2))
MONOMIALS = [(i, i) for i in range(4)] + PAIRS
VERTICES = [eye(4).col(i) for i in range(4)] + [Matrix([1, 1, 1, 1])]


def product(left, right, monomials=MONOMIALS):
    return Matrix(
        [
            left[i] * right[j] + (left[j] * right[i] if i != j else 0)
            for i, j in monomials
        ]
    )


def mapping_constraints(vector, target):
    size = vector.rows
    return [
        Matrix(1, size**2, [vector[j] * covector[i] for i in range(size) for j in range(size)])
        for covector in target.T.nullspace()
    ]


def constraints(missing, vertices=VERTICES, monomials=MONOMIALS):
    rows = []
    for vertex in vertices:
        square = product(vertex, vertex, monomials)
        rows.extend(mapping_constraints(square, square))
    edges = set(combinations(range(len(vertices)), 2))
    for i, j in sorted(edges - missing):
        left, right = vertices[i], vertices[j]
        pair = product(left, right, monomials)
        target = Matrix.hstack(
            product(left, left, monomials), pair, product(right, right, monomials)
        )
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


def projected_path(parameters):
    a0, a1, a2, a3, a4, a5, a6, a7 = parameters
    b = a6 + a7
    return Matrix(
        [
            [b - 2 * a0 - a5, 0, 0, a0, a5 / 2, 0],
            [0, b - 2 * a1 - a5, 0, a1, -a2 + a5 / 2, a2],
            [0, 0, b - 2 * a3 - 2 * a4, 0, a3, a4],
            [0, 0, 0, b - a5, a5, 0],
            [0, 0, 0, 0, b, 0],
            [0, 0, 0, 0, a6, a7],
        ]
    )


def verify_projected_path():
    monomials = [(i, i) for i in range(3)] + list(combinations(range(3), 2))
    vertices = [eye(3).col(i) for i in range(3)] + [Matrix([1, 1, 1])]
    equations = constraints({(0, 2), (0, 3), (1, 3)}, vertices, monomials)
    matrices = [projected_path(eye(8).col(i)) for i in range(8)]
    basis = Matrix.hstack(*(matrix.reshape(36, 1) for matrix in matrices))
    assert equations.rank() == 28
    assert basis.rank() == 8
    assert equations * basis == zeros(equations.rows, 8)

    reversal = Matrix.hstack(vertices[3], -vertices[2], -vertices[1])
    square = Matrix.hstack(
        *(product(reversal.col(i), reversal.col(j), monomials) for i, j in monomials)
    )
    for i, matrix in enumerate(matrices):
        reversed_matrix = square.inv() * matrix * square
        assert reversed_matrix[0, 3] == (-Rational(1, 2) if i == 5 else 0)
        assert reversed_matrix[2, 5] == (1 if i == 2 else 0)
    print("PASS: projected four-vertex path, exact eight-dimensional form and reversal")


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
    verify_projected_path()


if __name__ == "__main__":
    main()
