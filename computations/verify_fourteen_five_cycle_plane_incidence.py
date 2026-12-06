#!/usr/bin/env python3
"""Screen eigenvalue equality patterns by coordinate-line and plane capacities."""

from collections import Counter
from itertools import combinations, product

from verify_fourteen_five_cycle_invariant_planes import FIVE_PLANE_ORBITS

INDICES = frozenset(range(5))
PAIRS = tuple(map(frozenset, combinations(range(5), 2)))
TRIPLES = tuple(map(frozenset, combinations(range(5), 3)))
PLANES = tuple(INDICES - {i} for i in range(5))
PAIR_INDEX = {pair: i for i, pair in enumerate(PAIRS)}
ANCHORS = tuple(frozenset(((i - 1) % 5, i)) for i in range(5))
MIDPOINTS = tuple(frozenset(((i - 1) % 5, (i + 1) % 5)) for i in range(5))
USED_LINES = tuple(ANCHORS[i] | MIDPOINTS[i] for i in range(5))


def partitions(values=(0,), largest=0):
    if len(values) == len(PAIRS):
        yield values
        return
    for value in range(largest + 2):
        yield from partitions((*values, value), max(largest, value))


def coefficient_constraints(label):
    equal, distinct = [], []
    for i, state in enumerate(map(int, label)):
        (distinct if state & 1 else equal).append((MIDPOINTS[i], ANCHORS[(i + 1) % 5]))
        (distinct if state & 2 else equal).append((MIDPOINTS[(i - 1) % 5], ANCHORS[(i - 1) % 5]))
        if state:
            equal.append((MIDPOINTS[(i + 1) % 5], MIDPOINTS[(i + 3) % 5]))
    return equal, distinct


def weight(weights, i, j):
    return weights[PAIR_INDEX[frozenset((i, j))]]


def equality_candidates():
    constraints = {label: coefficient_constraints(label) for label in FIVE_PLANE_ORBITS}
    for weights in partitions():
        constant = sum(
            len({weight(weights, i, j) for j in INDICES - {i}}) == 1 for i in INDICES
        )
        if constant >= 2:
            continue
        for label, (equal, distinct) in constraints.items():
            if any(weights[PAIR_INDEX[e]] != weights[PAIR_INDEX[f]] for e, f in equal):
                continue
            if any(weights[PAIR_INDEX[e]] == weights[PAIR_INDEX[f]] for e, f in distinct):
                continue
            yield label, weights


def support_capacity(weights, support):
    """Upper bound for reduced points with exactly this coordinate support."""
    if len(support) == 2:
        return 1
    if len(support) == 3:
        colors = len({weight(weights, i, j) for i, j in combinations(support, 2)})
        return {1: 3, 2: 0, 3: 1}[colors]
    for i, j, k, l in combinations(support, 4):
        products = [
            Counter((weight(weights, i, j), weight(weights, k, l))),
            Counter((weight(weights, i, k), weight(weights, j, l))),
            Counter((weight(weights, i, l), weight(weights, j, k))),
        ]
        # After cancellation, equality of single factors with different
        # colors is impossible. Other monomial equalities may still hold.
        if any(sum((first - second).values()) == 1 for first, second in combinations(products, 2)):
            return 0
    equal_ratios = [
        sum(
            all(weight(weights, i, k) == weight(weights, j, k)
                for k in support - {i, j})
            for j in support - {i}
        ) + 1
        for i in support
    ]
    if len(support) - 1 in equal_ratios:
        return 0
    if len(support) == 4:
        return 7 if len(support) in equal_ratios else 3
    return 9 if len(support) in equal_ratios else 7


def anchor_support_bound(weights, pair, anchor, length):
    missing = pair - anchor
    if not missing:
        return length
    j, k = sorted(anchor)
    if any(weight(weights, j, m) != weight(weights, k, m) for m in missing):
        return 0
    return max(0, length - len(missing))


def enough_quadratic_support(weights, marks):
    for pair in PAIRS:
        upper_bound = sum(
            anchor_support_bound(weights, pair, anchor, 3 if i == 0 else 2)
            for i, anchor in enumerate(ANCHORS)
        )
        upper_bound += sum(pair <= support for support in marks)
        if upper_bound < 6:
            return False
    return True


def placement_possible(weights, *, require_quadratic_support):
    supports = (*MIDPOINTS, *TRIPLES, *PLANES, INDICES)
    capacities = {support: support_capacity(weights, support) for support in supports}
    cuts = [(line, 3) for line in TRIPLES] + [(plane, 7) for plane in PLANES]

    def fits(points):
        return (
            all(count <= capacities[support] for support, count in Counter(points).items())
            and all(sum(support <= cut for support in (*ANCHORS, *points)) <= bound
                    for cut, bound in cuts)
        )

    def extend(points, start, missing):
        if not missing:
            return not require_quadratic_support or enough_quadratic_support(weights, points)
        for index in range(start, len(supports)):
            support = supports[index]
            added = (*points, support)
            if fits(added) and extend(added, index, missing - 1):
                return True
        return False

    choices = [
        tuple(support for support in (midpoint, line) if capacities[support])
        for midpoint, line in zip(MIDPOINTS, USED_LINES)
    ]
    return any(fits(marks) and extend(marks, 0, 4) for marks in product(*choices))


def main():
    totals, cut_survivors, remaining = Counter(), Counter(), Counter()
    for label, weights in equality_candidates():
        totals[label] += 1
        if placement_possible(weights, require_quadratic_support=False):
            cut_survivors[label] += 1
            if placement_possible(weights, require_quadratic_support=True):
                remaining[label] += 1
    for label in FIVE_PLANE_ORBITS:
        print(label, totals[label], cut_survivors[label], remaining[label])
    assert totals.total() == 34
    assert cut_survivors == {"03123": 3, "12303": 3, "30312": 3}
    assert not remaining
    print("total", totals.total(), cut_survivors.total(), remaining.total())


if __name__ == "__main__":
    main()
