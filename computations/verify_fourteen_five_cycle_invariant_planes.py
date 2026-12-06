#!/usr/bin/env python3
"""Bound the five-cycle orbits with all five consecutive planes invariant."""

from sympy import Matrix, linear_eq_to_matrix, symbols

from verify_fourteen_five_cycle_row_patterns import (
    A, B, C, LAMBDA, VARIABLES, pattern_kernel, reflect, surviving_patterns, vertex_rows,
)
from verify_fourteen_five_cycle_second_jet import excludes, excludes_triple_jet, mark_conditions


FIVE_PLANE_ORBITS = (
    "02103", "03123", "10023", "10302", "12303",
    "30210", "30303", "30312", "30330", "33003",
)


def balance_equations(values):
    return [
        values[scale] + 2 * values[coefficient] - values[B[i]]
        for i in range(5)
        for scale, coefficient in ((LAMBDA[i], A[i]), (LAMBDA[(i + 1) % 5], C[i]))
    ]


def constant_indices(values, parameters, balance):
    weights = {
        frozenset(((i - 1) % 5, i)): values[LAMBDA[i]] for i in range(5)
    }
    weights.update({
        frozenset(((i - 1) % 5, (i + 1) % 5)): values[B[i]] for i in range(5)
    })
    assert len(weights) == 10
    matrix, _ = linear_eq_to_matrix(balance, parameters)
    basis = Matrix.hstack(*matrix.nullspace())
    constant = []
    for i in range(5):
        incident = [weights[frozenset((i, j))] for j in range(5) if i != j]
        differences, _ = linear_eq_to_matrix(
            [value - incident[0] for value in incident[1:]], parameters
        )
        if (differences * basis).is_zero_matrix:
            constant.append(i)
    return constant


def main():
    representatives = {min(pattern, reflect(pattern)) for pattern in surviving_patterns()}
    rows = tuple(vertex_rows(i) for i in range(5))
    balanced_candidates = set()
    remaining = set()
    for representative in sorted(representatives):
        pattern = reflect(representative) if representative[0] == 2 else representative
        kernel, nonzero = pattern_kernel(pattern, rows)
        parameters = symbols(f"t:{kernel.rows}")
        values = dict(zip(VARIABLES, Matrix(1, kernel.rows, parameters) * kernel))
        equations, units = mark_conditions(values, nonzero)
        balance = balance_equations(values)
        equations = [*equations, *balance]
        if excludes(equations, units) or excludes_triple_jet(pattern[0], values, equations, units):
            continue
        label = "".join(map(str, representative))
        balanced_candidates.add(label)
        constant = constant_indices(values, parameters, balance)
        print(label, "constant indices", *constant)
        if len(constant) < 2:
            remaining.add(label)
    assert len(balanced_candidates) == 22
    assert remaining == set(FIVE_PLANE_ORBITS)
    print("balance candidates", len(balanced_candidates))
    print("remaining", len(remaining), *sorted(remaining))


if __name__ == "__main__":
    main()
