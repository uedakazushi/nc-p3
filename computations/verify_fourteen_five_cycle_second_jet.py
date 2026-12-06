#!/usr/bin/env python3
"""Test used marks and second jets of first-jet five-cycle candidates."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement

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


def second_jet_difference(images, multiplier, tangent, *, check_first_jet=True):
    tangent = (0, *tangent)
    first = sum(
        (tangent[i] * images[0, i] for i in range(1, 4)), zeros(4)
    )
    if check_first_jet:
        assert first[1:, 1:].applyfunc(expand).is_zero_matrix
    output = 2 * first[1:, 0]
    squared = sum(
        ((1 if i == j else 2) * tangent[i] * tangent[j] * images[i, j][1:, 1:]
         for i, j in combinations_with_replacement(range(1, 4), 2)),
        zeros(3),
    )
    return (output * output.T - multiplier * squared).applyfunc(expand)


@lru_cache(maxsize=8192)
def factors(expression):
    return frozenset(factor for factor, _ in factor_list(expression)[1])


def excludes(equations, nonzero, *, factor=factors, step_limit=None):
    """Strip known units, solve linear equations and branch over factors.

    A limited search returns False when its shared branch budget is exhausted.
    The factor callback may retain an unfactored polynomial as one factor.
    """
    def search(equations, nonzero):
        nonlocal step_limit
        while step_limit is None or step_limit > 0:
            if step_limit is not None:
                step_limit -= 1
            if 0 in nonzero:
                return True
            units = set().union(*(factor(value) for value in nonzero))
            reduced = [
                prod(factor(equation) - units)
                for equation in equations if equation
            ]
            if step_limit is not None:
                reduced = list(dict.fromkeys(reduced))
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
                branches = [factor(equation) for equation in reduced]
                split = min((i for i, branch in enumerate(branches) if len(branch) > 1),
                            key=lambda i: len(branches[i]), default=None)
                if split is not None:
                    remaining = reduced[:split] + reduced[split + 1:]
                    return all(search([*remaining, entry], nonzero)
                               for entry in sorted(branches[split], key=str))
                return False
        return False

    return search(equations, nonzero)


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


QUOTIENT_ENTRIES = tuple(combinations_with_replacement(range(3), 2))


def excludes_triple_jet(state, values, equations, units):
    images = square_images(values)
    third = images[0, 3][1:, 1:]
    multiplier = values[LAMBDA[0]]
    a, c = values[A[4]], values[C[0]]
    if state == 3:
        tangent = (-a * third[0, 0], -c * third[1, 1], a * c)
        difference = second_jet_difference(images, multiplier, tangent)
        allowed = {(0, 0), (1, 1)}
    elif state == 1:
        tangent = (-third[0, 0], symbols("tangent_y"), c)
        difference = second_jet_difference(images, multiplier, tangent)
        allowed = {(0, 0)}
    else:
        assert state == 0
        return excludes_zero_row_jet(images, multiplier, third, equations, units)
    jet = [difference[i, j] for i, j in QUOTIENT_ENTRIES if (i, j) not in allowed]
    return excludes([*equations, *jet], units)


def excludes_zero_row_jet(images, multiplier, third, equations, units):
    s, t = symbols("tangent_s tangent_t")
    column = [expand(third[i, j]) for i, j in QUOTIENT_ENTRIES]
    for tangent, chart_units in (((s, t, 1), units), ((1, s, 0), [*units, s])):
        difference = second_jet_difference(images, multiplier, tangent, check_first_jet=False)
        jet = [difference[i, j] for i, j in QUOTIENT_ENTRIES]
        if not excludes([*equations, *column, *jet], chart_units):
            return False

    difference = second_jet_difference(images, multiplier, (1, s, 0))
    entries = [difference[i, j] for i, j in QUOTIENT_ENTRIES]
    minors = [
        expand(a * d - b * c)
        for (a, b), (c, d) in combinations(zip(column, entries), 2)
    ]
    return all(excludes([*equations, *minors], [*units, s, entry])
               for entry in dict.fromkeys(column) if entry)


def main():
    patterns = {min(pattern, reflect(pattern)) for pattern in surviving_patterns()}
    rows = tuple(vertex_rows(i) for i in range(5))
    mark_exclusions = Counter()
    jet_exclusions = {count: set() for count in range(3)}
    for representative in sorted(patterns):
        # Use the nonzero c_0 chart for the single-coefficient jet.
        pattern = reflect(representative) if representative[0] == 2 else representative
        kernel, nonzero = pattern_kernel(pattern, rows)
        parameters = Matrix(1, kernel.rows, symbols(f"t:{kernel.rows}"))
        values = dict(zip(VARIABLES, parameters * kernel))
        equations, units = mark_conditions(values, nonzero)
        count = pattern[0].bit_count()
        label = "".join(map(str, representative))
        if excludes(equations, units):
            mark_exclusions[count] += 1
            print(label, "mark exclusion")
        elif excludes_triple_jet(pattern[0], values, equations, units):
            jet_exclusions[count].add(label)
            print(label, "second-jet exclusion")
        else:
            print(label, "remaining")

    assert len(patterns) == 131
    assert [mark_exclusions[count] for count in range(3)] == [32, 25, 10]
    assert [len(jet_exclusions[count]) for count in range(3)] == [15, 1, 1]
    assert jet_exclusions[1] == {"12201"}
    assert jet_exclusions[2] == {"31002"}
    print("mark exclusions by triple count", *(mark_exclusions[count] for count in range(3)))
    print("jet exclusions by triple count", *(len(jet_exclusions[count]) for count in range(3)))
    total_excluded = sum(mark_exclusions.values()) + sum(map(len, jet_exclusions.values()))
    print("total", len(patterns), "excluded", total_excluded,
          "remaining", len(patterns) - total_excluded)


if __name__ == "__main__":
    main()
