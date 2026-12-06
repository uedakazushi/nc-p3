#!/usr/bin/env python3
"""Test used marks and second jets of first-jet five-cycle candidates."""

from collections import Counter
from itertools import combinations_with_replacement

from sympy import Matrix, expand, eye, factor_list, prod, symbols, zeros

from verify_fourteen_five_cycle_row_patterns import (
    A, B, C, LAMBDA, VARIABLES, pattern_kernel, reflect, surviving_patterns, vertex_rows,
)


def square_images(values):
    """Return images of products of the basis (v0, v1, v4, v2)."""
    basis = eye(4)
    order = (0, 1, 4, 2)
    vectors = {vertex: basis.col(index) for index, vertex in enumerate(order)}
    vectors[3] = -sum(vectors.values(), zeros(4, 1))
    images = {
        (i, i): values[LAMBDA[i]] * vector * vector.T
        for i, vector in vectors.items()
    }
    residuals = [-images[i, i] for i in range(5)]
    for i in range(5):
        j = (i + 1) % 5
        left, right = vectors[i], vectors[j]
        image = (
            values[A[i]] * left * left.T
            + values[B[i]] * (left * right.T + right * left.T) / 2
            + values[C[i]] * right * right.T
        )
        images[i, j] = images[j, i] = image
        residuals[i] -= image
        residuals[j] -= image
    for i in range(5):
        j = (i + 2) % 5
        image = sum(
            (sign * residuals[(i + shift) % 5]
             for shift, sign in ((0, 1), (2, 1), (4, -1), (1, 1), (3, -1))),
            zeros(4),
        ) / 2
        images[i, j] = images[j, i] = image
    return {
        (i, j): images[order[i], order[j]]
        for i, j in combinations_with_replacement(range(4), 2)
    }


def second_jet(values):
    images = square_images(values)
    third = images[0, 3]
    a, c = values[A[4]], values[C[0]]
    tangent = (0, -a * third[1, 1], -c * third[2, 2], a * c)
    first = sum(
        (tangent[i] * images[0, i] for i in range(1, 4)), zeros(4)
    )
    assert first[1:, 1:].applyfunc(expand).is_zero_matrix
    output = 2 * first[1:, 0]
    squared = sum(
        ((1 if i == j else 2) * tangent[i] * tangent[j] * images[i, j][1:, 1:]
         for i, j in combinations_with_replacement(range(1, 4), 2)),
        zeros(3),
    )
    difference = output * output.T - values[LAMBDA[0]] * squared
    return [expand(difference[i, j]) for i, j in ((0, 1), (0, 2), (1, 2), (2, 2))]


def factors(expression):
    return {factor for factor, _ in factor_list(expression)[1]}


def excludes(equations, nonzero):
    """Strip known units, solve linear equations and branch over factors."""
    while True:
        if 0 in nonzero:
            return True
        units = set().union(*(factors(value) for value in nonzero))
        reduced = [
            prod(factors(equation) - units)
            for equation in equations if equation
        ]
        if 1 in reduced:
            return True
        for equation in reduced:
            variables = sorted(equation.free_symbols, key=str)
            if variables and all(not equation.diff(variable).free_symbols for variable in variables):
                variable = variables[0]
                solution = -equation.subs(variable, 0) / equation.diff(variable)
                equations = [expand(item.subs(variable, solution)) for item in reduced]
                nonzero = [expand(item.subs(variable, solution)) for item in nonzero]
                break
        else:
            branches = [factors(equation) for equation in reduced]
            split = min((i for i, branch in enumerate(branches) if len(branch) > 1),
                        key=lambda i: len(branches[i]), default=None)
            if split is not None:
                remaining = reduced[:split] + reduced[split + 1:]
                return all(excludes([*remaining, factor], nonzero)
                           for factor in sorted(branches[split], key=str))
            return False


def mark_conditions(values, nonzero):
    equations = []
    units = [values[coefficient] for coefficient in nonzero]
    for i in range(5):
        a, c = values[A[i]], values[C[i]]
        determinant = expand(values[LAMBDA[i]] * values[LAMBDA[(i + 1) % 5]] - values[B[i]] ** 2)
        if a == 0 and c == 0:
            equations.append(determinant)
        elif a == 0 or c == 0:
            units.append(determinant)
    return equations, units


def main():
    patterns = {min(pattern, reflect(pattern)) for pattern in surviving_patterns()}
    rows = tuple(vertex_rows(i) for i in range(5))
    mark_exclusions = Counter()
    excluded_patterns = set()
    for pattern in sorted(patterns):
        kernel, nonzero = pattern_kernel(pattern, rows)
        parameters = Matrix(1, kernel.rows, symbols(f"t:{kernel.rows}"))
        values = dict(zip(VARIABLES, parameters * kernel))
        equations, units = mark_conditions(values, nonzero)
        count = pattern[0].bit_count()
        mark_excluded = excludes(equations, units)
        if mark_excluded:
            mark_exclusions[count] += 1
        if count == 2:
            excluded = mark_excluded or excludes([*equations, *second_jet(values)], units)
            label = "".join(map(str, pattern))
            if excluded:
                excluded_patterns.add(label)
            print(label, kernel.rows, "excluded" if excluded else "remaining")
    assert len(patterns) == 131
    assert [mark_exclusions[count] for count in range(3)] == [32, 25, 10]
    assert excluded_patterns == {
        "30001", "30002", "30003", "30020", "30102", "30103",
        "30202", "30203", "30212", "31002", "32001",
    }
    total_excluded = mark_exclusions[0] + mark_exclusions[1] + len(excluded_patterns)
    print("mark exclusions by triple count", *(mark_exclusions[count] for count in range(3)))
    print("total", len(patterns), "excluded", total_excluded,
          "remaining", len(patterns) - total_excluded)


if __name__ == "__main__":
    main()
