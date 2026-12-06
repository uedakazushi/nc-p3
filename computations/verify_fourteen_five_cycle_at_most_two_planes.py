#!/usr/bin/env python3
"""Bound five-cycle coefficient orbits with at most two invariant planes."""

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
        for count in range(3):
            for preserved in combinations(range(5), count):
                imposed = equations + [balance[2 * i + j] for i in preserved for j in range(2)]
                missing = tuple(i for i in range(5) if i not in preserved)
                for signs in product(range(2), repeat=len(missing)):
                    localized = units + [balance[2 * i + j] for i, j in zip(missing, signs)]
                    if excludes(imposed, localized) or excludes_triple_jet(state, values, imposed, localized):
                        continue
                    marked = tuple(sorted(map(reflected_edge, preserved))) if reversed_chart else preserved
                    reverse = tuple(sorted(map(reflected_edge, marked)))
                    yield min((representative, marked), (reflect(representative), reverse))
                    break


def main():
    remaining = set(candidates())
    counts = Counter(len(preserved) for _, preserved in remaining)
    assert [counts[i] for i in range(3)] == [1, 7, 30]
    assert {pattern for pattern, preserved in remaining if not preserved} == {(0,) * 5}
    for pattern, preserved in sorted(remaining):
        print("".join(map(str, pattern)), *preserved)
    print("total", *(counts[i] for i in range(3)))


if __name__ == "__main__":
    main()
