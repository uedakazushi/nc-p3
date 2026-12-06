#!/usr/bin/env python3
"""Screen simultaneous allocations of all four extra marks in the four-plane case."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product

from sympy import expand

from verify_fourteen_five_cycle_four_plane_affine import EXCEPTIONAL_SUPPORTS
from verify_fourteen_five_cycle_four_plane_capacity import (
    capacity_branches, capacity_candidates, support_bound,
)
from verify_fourteen_five_cycle_row_patterns import vertex_rows
from verify_fourteen_five_cycle_second_jet import excludes

INDICES = frozenset(range(1, 5))
ANCHORS = tuple(map(frozenset, ((4,), (1,), (1, 2), (2, 3), (3, 4))))
PAIRS = tuple(combinations(range(1, 5), 2))
USED_SUPPORTS = (
    ((1, 4),), ((2,), (1, 2)), ((1, 3), (1, 2, 3)),
    ((2, 4), (2, 3, 4)), ((3,), (3, 4)),
)
EXTRA_SUPPORTS = (*EXCEPTIONAL_SUPPORTS, (1, 3), (2, 3), (2, 4), (1, 2, 3), (2, 3, 4))
CUTS = [(frozenset(pair), 3) for pair in PAIRS] + [(INDICES - {i}, 7) for i in INDICES]


def ordinary_bound(multipliers, support, imposed, localized):
    diagonal, mixed, _ = multipliers
    i, j = support[:2]
    equations = [
        expand(diagonal[a] * diagonal[b] * mixed[i, j] - diagonal[i] * diagonal[j] * mixed[a, b])
        for a, b in combinations(support, 2)
    ]
    if excludes(imposed + equations, localized):
        return 0
    constant_equations = [diagonal[k] - diagonal[i] for k in support[1:]]
    constant_equations.append(diagonal[i] - mixed[i, j])
    constant_possible = not excludes(imposed + equations + constant_equations, localized)
    if len(support) == 2:
        return 2 if constant_possible else 1
    return 4 if constant_possible else 3


def local_bound(multipliers, pair, anchor, length, imposed, localized):
    diagonal, mixed, delta = multipliers
    missing = set(pair) - anchor
    maximum = length - len(missing)
    if maximum <= 0:
        return 0
    if not missing:
        return maximum

    def mu(i, j):
        return mixed[tuple(sorted((i, j)))]

    def cross(i, j):
        correction = {(1, 4): delta[0], (4, 1): delta[1]}.get((i, j), 0)
        return diagonal[i] - mu(i, j) + correction

    j, *other = sorted(anchor)
    if other:
        k = other[0]
        equations = [eq for i in missing for eq in (mu(i, j) - mu(i, k), cross(i, j) - cross(i, k))]
        square = mu(j, k)
    else:
        equations = [cross(i, j) for i in missing]
        square = diagonal[j]
    if len(missing) == 2:
        a, b = sorted(missing)
        equations.append(mu(a, b) * square - mu(a, j) * mu(b, j))
    return 0 if excludes(imposed + [expand(eq) for eq in equations], localized) else maximum


def used_supports_with_midpoint_constraints(pattern, edge, multipliers, imposed, localized):
    diagonal, mixed, _ = multipliers
    scales = (diagonal[4], diagonal[1], mixed[1, 2], mixed[2, 3], mixed[3, 4])
    choices = [USED_SUPPORTS[0]]
    for i in range(1, 5):
        left, right = (edge + i) % 5, (edge + i + 1) % 5
        has_a = bool(pattern[right] & 2)
        has_c = bool(pattern[left] & 1)
        distinct_scales = expand(scales[(i + 1) % 5] - scales[i])
        nonmidpoint_possible = (not has_a and not has_c) or (
            has_a and has_c and not excludes(imposed, localized + [distinct_scales])
        )
        choices.append(USED_SUPPORTS[i] if nonmidpoint_possible else USED_SUPPORTS[i][:1])
    return choices


def passes_placement_test(pattern, edge, rows, *, constrain_midpoints=False):
    for chart, edge, multipliers, delta_status, _, imposed, localized in capacity_branches(pattern, edge, rows):
        choices = (
            used_supports_with_midpoint_constraints(chart, edge, multipliers, imposed, localized)
            if constrain_midpoints else USED_SUPPORTS
        )
        capacities = {
            support: (
                support_bound(multipliers, support, delta_status, imposed, localized)
                if support in EXCEPTIONAL_SUPPORTS
                else ordinary_bound(multipliers, support, imposed, localized)
            )
            for support in EXTRA_SUPPORTS
        }
        needed = {
            frozenset(pair): 6 - sum(
                local_bound(multipliers, pair, anchor, 3 if (edge + i) % 5 == 0 else 2, imposed, localized)
                for i, anchor in enumerate(ANCHORS)
            )
            for pair in PAIRS
        }
        options = [support for support in EXTRA_SUPPORTS if capacities[support]]
        for new in combinations_with_replacement(options, 4):
            if any(count > capacities[support] for support, count in Counter(new).items()):
                continue
            for old in product(*choices):
                simple = tuple(map(frozenset, (*new, *old)))
                if any(sum(support <= cut for support in (*ANCHORS, *simple)) > bound for cut, bound in CUTS):
                    continue
                if any(sum(pair <= support for support in simple) < need for pair, need in needed.items()):
                    continue
                return True
    return False


def main():
    rows = tuple(vertex_rows(i) for i in range(5))
    initial = capacity_candidates()
    remaining = set()
    midpoint_survivors = set()
    for pattern, edge in sorted(initial):
        label = "".join(map(str, pattern))
        passed = passes_placement_test(pattern, edge, rows)
        if passed:
            remaining.add((label, edge))
            if passes_placement_test(pattern, edge, rows, constrain_midpoints=True):
                midpoint_survivors.add((label, edge))
        print(label, edge, "remaining" if passed else "excluded")
    assert len(initial) == 12
    assert remaining == {("00102", 2), ("00102", 3), ("02103", 4), ("10200", 0), ("10200", 1)}
    assert midpoint_survivors == {("00102", 2), ("00102", 3), ("10200", 0), ("10200", 1)}
    print("total", len(initial), len(remaining))
    print("after midpoint constraints", *sorted(midpoint_survivors))


if __name__ == "__main__":
    main()
