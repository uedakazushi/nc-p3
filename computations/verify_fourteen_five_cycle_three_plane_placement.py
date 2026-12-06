#!/usr/bin/env python3
"""Apply support, pure-product and cut constraints to the three-plane cases."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product

from sympy import Matrix, expand, symbols

from verify_fourteen_five_cycle_four_invariant_planes import reflected_edge
from verify_fourteen_five_cycle_invariant_planes import balance_equations
from verify_fourteen_five_cycle_row_patterns import (
    A, B, C, LAMBDA, VARIABLES, pattern_kernel, reflect, vertex_rows,
)
from verify_fourteen_five_cycle_second_jet import excludes, excludes_triple_jet, mark_conditions
from verify_fourteen_five_cycle_three_invariant_planes import adjacent, candidates

INDICES = frozenset(range(5))
CHORDS = tuple(frozenset(((i - 1) % 5, (i + 1) % 5)) for i in range(5))
ANCHORS = tuple(frozenset(((i - 1) % 5, i)) for i in range(5))
PATHS = tuple(frozenset(((i - 2) % 5, i, (i + 2) % 5)) for i in range(5))
CUTS = tuple(
    (frozenset(support), bound)
    for size, bound in ((3, 3), (4, 7))
    for support in combinations(INDICES, size)
)


def large_support_conditions(support, values, balance, active):
    b = [values[key] for key in B]
    difference = [b[i] * b[(i - 1) % 5] - values[LAMBDA[i]] * b[(i + 2) % 5] for i in range(5)]
    # With one missing coordinate, only the endpoints of the chord path
    # determine an adjacent-coordinate product by an odd-length path.
    rows = range(5) if len(support) == 5 else [(next(iter(INDICES - support)) - 2) % 5]
    equal, nonzero = [], []
    forward, inverse = set(), set()
    for i in rows:
        a, c = active[2 * i], active[2 * ((i - 1) % 5) + 1]
        if not a and not c:
            equal.append(difference[i])
        elif a != c:
            nonzero.append(difference[i])
            if a:
                forward.add(i)
            else:
                inverse.add((i - 2) % 5)
    for i in forward & inverse:
        equal.append(
            difference[i] * difference[(i + 2) % 5]
            - balance[2 * i] * balance[2 * ((i + 1) % 5) + 1] * b[(i + 2) % 5] * b[(i + 4) % 5]
        )
    return list(map(expand, equal)), list(map(expand, nonzero)), forward | inverse


def large_support_bound(support, values, balance, active, imposed, localized):
    equal, nonzero, fixed = large_support_conditions(support, values, balance, active)
    if excludes(imposed + equal, localized + nonzero):
        return 0
    return {3: 3, 4: 1}.get(len(fixed), 4)


def extra_bound(support, values, balance, active, imposed, localized):
    if len(support) > 3:
        return large_support_bound(support, values, balance, active, imposed, localized)
    weights = (
        [values[B[i]] for i, pair in enumerate(CHORDS) if pair <= support]
        + [values[LAMBDA[i]] for i, pair in enumerate(ANCHORS) if pair <= support]
    )
    assert len(weights) == 3
    if not excludes(imposed + [expand(w - weights[0]) for w in weights[1:]], localized):
        return 2
    differences = [expand(a - b) for a, b in combinations(weights, 2)]
    return 0 if excludes(imposed, localized + differences) else 1


def local_bound(chord, anchor, length, values, imposed, localized):
    support = ANCHORS[anchor]
    absent = chord - support
    capacity = length - len(absent)
    if capacity <= 0 or not absent:
        return max(0, capacity)
    equalities, active_weights = [], {}
    for i in sorted(absent):
        weights = [
            values[B[j]] for j, pair in enumerate(CHORDS)
            if i in pair and pair - {i} <= support
        ]
        assert weights
        active_weights[i] = weights[0]
        equalities.extend(w - weights[0] for w in weights[1:])
    if len(absent) == 2:
        i, j = sorted(absent)
        equalities.append(values[B[CHORDS.index(chord)]] * values[LAMBDA[anchor]]
                          - active_weights[i] * active_weights[j])
    return 0 if excludes(imposed + [expand(eq) for eq in equalities], localized) else capacity


def used_supports(pattern, missing, values, imposed, localized):
    options = []
    for i, chord in enumerate(CHORDS):
        j = (i + 1) % 5
        left, right = values[LAMBDA[i]], values[LAMBDA[j]]
        if i in missing:
            midpoint = expand((left + 2 * values[A[i]]) * (right + 2 * values[C[i]]) - values[B[i]]**2)
            can_midpoint = not excludes(imposed + [midpoint], localized)
            can_other = True
        else:
            can_midpoint = True
            has_a, has_c = bool(pattern[j] & 2), bool(pattern[i] & 1)
            can_other = (not has_a and not has_c) or (
                has_a and has_c and not excludes(imposed, localized + [expand(left - right)])
            )
        options.append(([chord] if can_midpoint else []) + ([chord | {i}] if can_other else []))
    return options


def passes_placement_test(pattern, missing, rows):
    if pattern[0] == 2:
        pattern = reflect(pattern)
        missing = tuple(sorted(map(reflected_edge, missing)))
    kernel, nonzero = pattern_kernel(pattern, rows)
    parameters = Matrix(1, kernel.rows, symbols(f"t:{kernel.rows}"))
    values = dict(zip(VARIABLES, parameters * kernel))
    equations, units = mark_conditions(values, nonzero)
    balance = balance_equations(values)
    slots = [s for s in (*PATHS, *(INDICES - {i} for i in INDICES), INDICES) if set(missing) <= s]
    nonempty_masks = ((False, True), (True, False), (True, True))
    for left, right in product(nonempty_masks, repeat=2):
        active = [False] * 10
        for i, flags in zip(missing, (left, right)):
            active[2 * i:2 * i + 2] = flags
        imposed = equations + [eq for eq, flag in zip(balance, active) if not flag]
        localized = units + [eq for eq, flag in zip(balance, active) if flag]
        if excludes(imposed, localized) or excludes_triple_jet(pattern[0], values, imposed, localized):
            continue
        caps = {s: extra_bound(s, values, balance, active, imposed, localized) for s in slots}
        needs = {
            q: 6 - sum(local_bound(q, j, 3 if j == 0 else 2, values, imposed, localized) for j in range(5))
            for q in CHORDS
        }
        existing = used_supports(pattern, missing, values, imposed, localized)
        for new in combinations_with_replacement([s for s in slots if caps[s]], 4):
            if any(count > caps[s] for s, count in Counter(new).items()):
                continue
            for old in product(*existing):
                simple = (*old, *new)
                if any(sum(s <= cut for s in (*ANCHORS, *simple)) > bound for cut, bound in CUTS):
                    continue
                if any(sum(q <= s for s in simple) < need for q, need in needs.items()):
                    continue
                return True
    return False


def placement_candidates():
    rows = tuple(vertex_rows(i) for i in range(5))
    return {case for case in candidates() if passes_placement_test(*case, rows)}


def placement_candidates():
    rows = tuple(vertex_rows(i) for i in range(5))
    return {case for case in candidates() if passes_placement_test(*case, rows)}


def main():
    rows = tuple(vertex_rows(i) for i in range(5))
    initial = set(candidates())
    remaining = Counter()
    assert len(initial) == 68
    for pattern, missing in sorted(initial):
        passed = passes_placement_test(pattern, missing, rows)
        if passed:
            remaining[pattern[0].bit_count(), adjacent(missing)] += 1
        print("".join(map(str, pattern)), *missing, "remaining" if passed else "excluded")
    assert [remaining[i, True] for i in range(3)] == [4, 6, 3]
    assert [remaining[i, False] for i in range(3)] == [8, 8, 2]
    print("total", len(initial), sum(remaining.values()))
    print("adjacent", *(remaining[i, True] for i in range(3)))
    print("nonadjacent", *(remaining[i, False] for i in range(3)))


if __name__ == "__main__":
    main()
