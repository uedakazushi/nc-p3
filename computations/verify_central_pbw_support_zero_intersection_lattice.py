"""Enumerate distinct intersections of at least two support-zero branch tangents."""

from collections import Counter
from functools import lru_cache

import sympy as sp


FORMS = [(0, 1, -2), (0, 1, 1), (0, 2, -1),
         (8, -1, 1), (8, 0, -1), (8, 1, 0)]
EDGES = [(0, 3), (1, 3), (2, 3), (0, 2), (0, 1), (1, 2)]
ALL_VARIABLES = frozenset(range(18))


def block(index):
    return frozenset(range(3 * index, 3 * index + 3))


@lru_cache(None)
def span(indices):
    if not indices:
        return ()
    reduced, _ = sp.Matrix([FORMS[i] for i in sorted(indices)]).rref()
    return tuple(tuple(row) for row in reduced.tolist() if any(row))


def compute():
    branches = [(frozenset(), frozenset()), (frozenset(range(6)), ALL_VARIABLES)]
    for letter in range(4):
        active = frozenset(i for i, edge in enumerate(EDGES) if letter in edge)
        branches.append((active, frozenset().union(*(block(i) for i in active))))
    for i in range(6):
        branches.append((frozenset({i}), block(i)))
    for i, j in [(0, 5), (1, 3), (2, 4)]:
        squares = (block(i) | block(j)) - {3 * i + 1, 3 * j + 1}
        branches.append((frozenset({i, j}), squares))

    intersections = [(frozenset(), ALL_VARIABLES)]
    distinct = set()
    triples = Counter()
    multiple = Counter()
    for subset in range(1, 1 << len(branches)):
        last = subset & -subset
        forms, variables = branches[last.bit_length() - 1]
        previous_forms, previous_variables = intersections[subset ^ last]
        intersection = forms | previous_forms, variables & previous_variables
        intersections.append(intersection)
        cardinality = subset.bit_count()
        if cardinality < 2:
            continue
        normal, active = span(intersection[0]), intersection[1]
        distinct.add((normal, active))
        dimension = 3 - len(normal) + len(active)
        if cardinality == 3:
            triples[dimension] += 1
        if cardinality >= 3:
            multiple[dimension] += 1
            if active:
                assert len({i // 3 for i in active}) == 1 and len(normal) == 3

    lattice = Counter(3 - len(normal) + len(active) for normal, active in distinct)
    assert triples == {0: 343, 1: 52, 2: 36, 3: 24}
    assert multiple == {0: 32472, 1: 79, 2: 66, 3: 30}
    assert lattice == {0: 1, 1: 7, 2: 12, 3: 12, 4: 15, 9: 4}
    print("51 distinct intersections of two or more branches; 175 positive-dimensional choices of at least three.")


if __name__ == "__main__":
    compute()
