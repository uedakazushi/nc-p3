#!/usr/bin/env python3
"""Enumerate cycle candidates with a distinguished noninvariant plane."""

from collections import Counter

from sympy import Matrix, symbols

from verify_fourteen_five_cycle_invariant_planes import balance_equations
from verify_fourteen_five_cycle_row_patterns import (
    VARIABLES, pattern_kernel, reflect, surviving_patterns, vertex_rows,
)
from verify_fourteen_five_cycle_second_jet import excludes, excludes_triple_jet, mark_conditions


def reflected_edge(edge):
    return (-edge - 1) % 5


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
        for edge in range(5):
            start = 2 * edge
            imposed = equations + balance[:start] + balance[start + 2:]
            for failed in balance[start:start + 2]:
                localized = [*units, failed]
                if excludes(imposed, localized) or excludes_triple_jet(state, values, imposed, localized):
                    continue
                marked_edge = reflected_edge(edge) if reversed_chart else edge
                yield min(
                    (representative, marked_edge),
                    (reflect(representative), reflected_edge(marked_edge)),
                )
                break


def main():
    remaining = set(candidates())
    counts = Counter(pattern[0].bit_count() for pattern, _ in remaining)
    assert [counts[i] for i in range(3)] == [21, 25, 17]
    patterns = {pattern for pattern, _ in remaining}
    assert len(patterns) == 41
    for pattern, edge in sorted(remaining):
        print("".join(map(str, pattern)), edge)
    print("distinguished-plane candidates", len(remaining))
    print("undistinguished patterns", len(patterns))


if __name__ == "__main__":
    main()
