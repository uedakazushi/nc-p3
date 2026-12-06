#!/usr/bin/env python3
"""Enumerate three-invariant-plane candidates in the five-cycle chart."""

from collections import Counter
from itertools import combinations, product

from sympy import Matrix, symbols

from verify_fourteen_five_cycle_four_invariant_planes import reflected_edge
from verify_fourteen_five_cycle_invariant_planes import balance_equations
from verify_fourteen_five_cycle_row_patterns import (
    VARIABLES, pattern_kernel, reflect, surviving_patterns, vertex_rows,
)
from verify_fourteen_five_cycle_second_jet import excludes, excludes_triple_jet, mark_conditions


def candidates():
    rows = tuple(vertex_rows(i) for i in range(5))
    orbits = {min(pattern, reflect(pattern)) for pattern in surviving_patterns()}
    for representative in sorted(orbits):
        reversed_chart = representative[0] == 2
        pattern = reflect(representative) if reversed_chart else representative
        kernel, nonzero = pattern_kernel(pattern, rows)
        parameters = Matrix(1, kernel.rows, symbols(f"t:{kernel.rows}"))
        values = dict(zip(VARIABLES, parameters * kernel))
        equations, units = mark_conditions(values, nonzero)
        state = pattern[0]
        if excludes(equations, units) or excludes_triple_jet(state, values, equations, units):
            continue
        balance = balance_equations(values)
        for left, right in combinations(range(5), 2):
            imposed = equations + [
                balance[2 * i + j] for i in range(5) if i not in (left, right) for j in range(2)
            ]
            for a, b in product(range(2), repeat=2):
                localized = [*units, balance[2 * left + a], balance[2 * right + b]]
                if excludes(imposed, localized) or excludes_triple_jet(state, values, imposed, localized):
                    continue
                missing = (left, right)
                if reversed_chart:
                    missing = tuple(sorted(map(reflected_edge, missing)))
                reverse = tuple(sorted(map(reflected_edge, missing)))
                yield min((representative, missing), (reflect(representative), reverse))
                break


def adjacent(missing):
    return (missing[1] - missing[0]) % 5 in (1, 4)


def main():
    remaining = set(candidates())
    counts = Counter((pattern[0].bit_count(), adjacent(missing)) for pattern, missing in remaining)
    assert [counts[i, True] for i in range(3)] == [4, 7, 9]
    assert [counts[i, False] for i in range(3)] == [13, 20, 15]
    assert len({pattern for pattern, _ in remaining}) == 40
    for pattern, missing in sorted(remaining):
        print("".join(map(str, pattern)), *missing)
    print("distinguished-plane candidates", len(remaining))


if __name__ == "__main__":
    main()
