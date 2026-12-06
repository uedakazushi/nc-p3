#!/usr/bin/env python3
"""Enumerate marked five-cycle row patterns surviving the linear jet equations."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product

from sympy import Matrix, QQ, eye, linear_eq_to_matrix, symbols, zeros
from sympy.polys.matrices import DomainMatrix


A = symbols("a0:5")
B = symbols("b0:5")
C = symbols("c0:5")
LAMBDA = symbols("lambda0:5")
VARIABLES = (*A, *B, *C, *LAMBDA)


def coefficient_rows(expressions):
    matrix, _ = linear_eq_to_matrix(expressions, VARIABLES)
    return matrix.tolist()


def vertex_rows(vertex):
    """Read the third jet column in the quotient basis (i+1, i-1, i+2)."""
    basis = eye(3)
    vectors = {
        (vertex + shift) % 5: vector
        for shift, vector in (
            (0, zeros(3, 1)), (1, basis.col(0)), (4, basis.col(1)),
            (2, basis.col(2)), (3, -basis.col(0) - basis.col(1) - basis.col(2)),
        )
    }
    residuals = [-LAMBDA[i] * vectors[i] * vectors[i].T for i in range(5)]
    for i in range(5):
        j = (i + 1) % 5
        left, right = vectors[i], vectors[j]
        image = (
            A[i] * left * left.T
            + B[i] * (left * right.T + right * left.T) / 2
            + C[i] * right * right.T
        )
        residuals[i] -= image
        residuals[j] -= image
    third = sum(
        (sign * residuals[(vertex + shift) % 5]
         for shift, sign in ((0, 1), (2, 1), (4, -1), (1, 1), (3, -1))),
        zeros(3),
    ) / 2
    common = [third[i, j] for i, j in ((0, 1), (0, 2), (1, 2), (2, 2))]
    return (
        [],
        coefficient_rows([*common, third[1, 1]]),
        coefficient_rows([*common, third[0, 0]]),
        coefficient_rows(common),
    )


def reflect(pattern):
    reversed_states = (0, 2, 1, 3)
    return tuple(reversed_states[pattern[-i % 5]] for i in range(5))


def pattern_kernel(pattern, rows):
    equations = []
    nonzero = [*B, *LAMBDA]
    for i, state in enumerate(pattern):
        equations.extend(rows[i][state])
        for bit, coefficient in enumerate((C[i], A[(i - 1) % 5])):
            if state & (1 << bit):
                nonzero.append(coefficient)
            else:
                equations.extend(coefficient_rows([coefficient]))
    matrix = DomainMatrix.from_Matrix(Matrix(equations)).convert_to(QQ)
    kernel = matrix.nullspace().to_Matrix()
    return kernel, nonzero


def surviving_patterns():
    rows = tuple(vertex_rows(i) for i in range(5))
    uniform = Matrix(coefficient_rows([
        equation
        for i in range(5)
        for equation in (
            B[i] - B[0],
            2 * A[i] - B[0] + LAMBDA[i],
            2 * C[i] - B[0] + LAMBDA[(i + 1) % 5],
        )
    ]))
    for pattern in product(range(4), repeat=5):
        if 0 not in pattern:
            continue
        kernel, nonzero = pattern_kernel(pattern, rows)
        if any(kernel[:, VARIABLES.index(coefficient)].is_zero_matrix for coefficient in nonzero):
            continue
        if (uniform * kernel.T).is_zero_matrix:
            continue
        yield pattern


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="list representatives of reflection orbits")
    args = parser.parse_args()
    patterns = set(surviving_patterns())
    assert {reflect(pattern) for pattern in patterns} == patterns
    marked = Counter(pattern[0].bit_count() for pattern in patterns)
    orbits = {min(pattern, reflect(pattern)) for pattern in patterns}
    reduced = Counter(pattern[0].bit_count() for pattern in orbits)
    assert [marked[count] for count in range(3)] == [118, 84, 44]
    assert [reduced[count] for count in range(3)] == [64, 42, 25]
    print("triple_nonzero_coefficients\tlabeled\treflection_orbits")
    for count in range(3):
        print(count, marked[count], reduced[count], sep="\t")
    print("total", len(patterns), len(orbits), sep="\t")
    if args.list:
        for pattern in sorted(orbits):
            print("".join(str(state) for state in pattern))


if __name__ == "__main__":
    main()
