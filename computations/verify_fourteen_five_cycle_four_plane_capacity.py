#!/usr/bin/env python3
"""Apply affine dimension and short-support bounds to simultaneous extra marks."""

from collections import Counter
from itertools import product

from sympy import Matrix, expand, symbols

from verify_fourteen_five_cycle_four_invariant_planes import reflected_edge
from verify_fourteen_five_cycle_four_plane_affine import (
    EXCEPTIONAL_SUPPORTS, affine_candidates, affine_weights, scaled_support,
)
from verify_fourteen_five_cycle_invariant_planes import balance_equations
from verify_fourteen_five_cycle_row_patterns import (
    B, VARIABLES, pattern_kernel, reflect, vertex_rows,
)
from verify_fourteen_five_cycle_second_jet import excludes, excludes_triple_jet, mark_conditions


def support_bound(multipliers, support, delta_status, imposed, localized):
    diagonal, _, _ = multipliers
    scaled, scale, _, equations = scaled_support(multipliers, support)
    equations.extend(
        scaled[i] - diagonal[i] * scale
        for i, active in zip((1, 4), delta_status)
        if not active
    )
    equations = imposed + [expand(eq) for eq in equations]
    if excludes(equations, localized):
        return 0

    fixed = {i for i, active in zip((4, 1), delta_status) if active}
    free = [i for i in support if i not in fixed]
    if len(free) == 1:
        return 1
    equalities = [expand(scaled[i] - scaled[free[0]]) for i in free[1:]]
    equal_possible = not excludes(equations + equalities, localized)
    if len(support) == 3:
        return 2 if equal_possible else 1
    if len(free) == 2:
        return 3 if equal_possible else 1
    return 4 if equal_possible else 3


def required_marks(pattern, edge, multipliers, delta_status, b_status, imposed, localized):
    _, mixed, _ = multipliers
    exceptional_a = bool(pattern[(edge + 1) % 5] & 2)
    exceptional_c = bool(pattern[edge] & 1)
    lost = (exceptional_c, exceptional_a, delta_status[1] or b_status[1],
            False, delta_status[0] or b_status[0])
    required = sum(
        2 if (edge + offset) % 5 == 0 else 1
        for offset, vanishes in enumerate(lost) if vanishes
    )
    if (edge + 3) % 5 == 0:
        # A nonzero socle product needs two compatible first jets at the middle vertex.
        compatibility = [
            mixed[1, 2] - mixed[1, 3],
            mixed[2, 4] - mixed[3, 4],
            mixed[1, 4] * mixed[2, 3] - mixed[1, 2] * mixed[2, 4],
        ]
        if excludes(imposed + [expand(eq) for eq in compatibility], localized):
            required += 1
    return required


def capacity_branches(pattern, edge, rows):
    if pattern[0] == 2:
        pattern, edge = reflect(pattern), reflected_edge(edge)
    kernel, nonzero = pattern_kernel(pattern, rows)
    parameters = Matrix(1, kernel.rows, symbols(f"t:{kernel.rows}"))
    values = dict(zip(VARIABLES, parameters * kernel))
    multipliers = affine_weights(values, edge)
    equations, units = mark_conditions(values, nonzero)
    balance = balance_equations(values)
    start = 2 * edge
    equations += balance[:start] + balance[start + 2:]
    differences = [values[B[edge]] - values[B[(edge + offset) % 5]] for offset in (2, 3)]
    compared = (*multipliers[2], *differences)
    for delta_status, b_status in product(product((False, True), repeat=2), repeat=2):
        if not any(delta_status):
            continue
        tests = tuple(zip(compared, delta_status + b_status))
        imposed = equations + [eq for eq, active in tests if not active]
        localized = units + [eq for eq, active in tests if active]
        if excludes(imposed, localized) or excludes_triple_jet(pattern[0], values, imposed, localized):
            continue
        yield pattern, edge, multipliers, delta_status, b_status, imposed, localized


def passes_capacity_test(pattern, edge, rows):
    for pattern, edge, multipliers, delta_status, b_status, imposed, localized in capacity_branches(
        pattern, edge, rows
    ):
        need = required_marks(pattern, edge, multipliers, delta_status, b_status, imposed, localized)
        capacity = sum(
            support_bound(multipliers, support, delta_status, imposed, localized)
            for support in EXCEPTIONAL_SUPPORTS
        )
        if min(capacity, 4) >= need:
            return True
    return False


def capacity_candidates():
    rows = tuple(vertex_rows(i) for i in range(5))
    return {case for case in affine_candidates() if passes_capacity_test(*case, rows)}


def main():
    rows = tuple(vertex_rows(i) for i in range(5))
    initial = affine_candidates()
    remaining = Counter()
    for pattern, edge in sorted(initial):
        passed = passes_capacity_test(pattern, edge, rows)
        if passed:
            remaining[pattern[0].bit_count()] += 1
        print("".join(map(str, pattern)), edge, "remaining" if passed else "excluded")
    assert len(initial) == 38
    assert [remaining[i] for i in range(3)] == [3, 5, 4]
    print("total", len(initial), sum(remaining.values()))
    print("remaining by triple count", *(remaining[i] for i in range(3)))


if __name__ == "__main__":
    main()
