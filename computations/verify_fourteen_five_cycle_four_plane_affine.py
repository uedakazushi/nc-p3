#!/usr/bin/env python3
"""Screen four-plane candidates by the necessary exceptional-product marks."""

from collections import Counter
from itertools import combinations, product

from sympy import Matrix, expand, symbols

from verify_fourteen_five_cycle_four_invariant_planes import candidates, reflected_edge
from verify_fourteen_five_cycle_invariant_planes import balance_equations
from verify_fourteen_five_cycle_row_patterns import (
    A, B, C, LAMBDA, VARIABLES, pattern_kernel, reflect, vertex_rows,
)
from verify_fourteen_five_cycle_second_jet import excludes, excludes_triple_jet, mark_conditions

EXCEPTIONAL_SUPPORTS = ((1, 2, 4), (1, 3, 4), (1, 2, 3, 4))


def affine_weights(values, edge):
    def b(offset):
        return values[B[(edge + offset) % 5]]

    def multiplier(offset):
        return values[LAMBDA[(edge + offset) % 5]]

    diagonal = {1: multiplier(1), 2: b(1), 3: b(4), 4: multiplier(0)}
    mixed = {
        (1, 2): multiplier(2), (1, 3): b(2), (1, 4): b(0),
        (2, 3): multiplier(3), (2, 4): b(3), (3, 4): multiplier(4),
    }

    delta1 = b(0) - diagonal[1] - 2 * values[C[edge]]
    delta4 = b(0) - diagonal[4] - 2 * values[A[edge]]
    return diagonal, mixed, (delta1, delta4)


def scaled_support(multipliers, support):
    diagonal, mixed, _ = multipliers

    def mu(i, j):
        return mixed[tuple(sorted((i, j)))]

    ordinary = next(i for i in support if i in (2, 3))
    diagonal_ordinary = diagonal[ordinary]
    denominator = mu(ordinary, 1) * mu(ordinary, 4)
    numerator = diagonal_ordinary**2 * mu(1, 4)
    scale = denominator * diagonal_ordinary
    # These are the D_i multiplied by a scale already required to be nonzero.
    scaled = {i: numerator * mu(ordinary, i) for i in support if i != ordinary}
    scaled[ordinary] = diagonal_ordinary * scale
    equations = [
        scaled[i] * scaled[j] - numerator * denominator * diagonal_ordinary**2 * mu(i, j)
        for i, j in combinations(support, 2)
    ]
    equations.extend(scaled[i] - diagonal[i] * scale for i in support if i in (2, 3))
    return scaled, scale, numerator * diagonal_ordinary, equations


def affine_support_equations(values, edge, support):
    multipliers = affine_weights(values, edge)
    diagonal, _, (delta1, delta4) = multipliers
    scaled, scale, scaled_sum, equations = scaled_support(multipliers, support)
    coordinates = dict(zip(support, symbols(f"p:{len(support)}")))
    equations.extend([
        sum(coordinates.values()) - 1,
        sum(coordinates[i] * scaled[i] for i in support) - scaled_sum,
        scaled[1] - (diagonal[1] + delta1 * coordinates[4]) * scale,
        scaled[4] - (diagonal[4] + delta4 * coordinates[1]) * scale,
    ])
    return [expand(eq) for eq in equations], list(coordinates.values())


def passes_affine_test(pattern, edge, rows):
    if pattern[0] == 2:
        pattern, edge = reflect(pattern), reflected_edge(edge)
    kernel, nonzero = pattern_kernel(pattern, rows)
    parameters = Matrix(1, kernel.rows, symbols(f"t:{kernel.rows}"))
    values = dict(zip(VARIABLES, parameters * kernel))
    equations, units = mark_conditions(values, nonzero)
    balance = balance_equations(values)
    start = 2 * edge
    equations = [*equations, *balance[:start], *balance[start + 2:]]
    differences = [values[B[edge]] - values[B[(edge + offset) % 5]] for offset in (2, 3)]
    for failed, mask in product(balance[start:start + 2], product((False, True), repeat=2)):
        imposed = equations + [d for d, flag in zip(differences, mask) if not flag]
        localized = units + [failed] + [d for d, flag in zip(differences, mask) if flag]
        if excludes(imposed, localized) or excludes_triple_jet(pattern[0], values, imposed, localized):
            continue
        for support in EXCEPTIONAL_SUPPORTS:
            extra, nonzero_coordinates = affine_support_equations(values, edge, support)
            if not excludes(imposed + extra, localized + nonzero_coordinates):
                return True
    return False


def affine_candidates():
    rows = tuple(vertex_rows(i) for i in range(5))
    return {case for case in candidates() if passes_affine_test(*case, rows)}


def main():
    rows = tuple(vertex_rows(i) for i in range(5))
    initial = set(candidates())
    remaining = Counter()
    for pattern, edge in sorted(initial):
        passed = passes_affine_test(pattern, edge, rows)
        if passed:
            remaining[pattern[0].bit_count()] += 1
        print("".join(map(str, pattern)), edge, "remaining" if passed else "excluded")
    assert len(initial) == 63
    assert [remaining[i] for i in range(3)] == [7, 17, 14]
    print("total", len(initial), sum(remaining.values()))


if __name__ == "__main__":
    main()
