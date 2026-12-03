#!/usr/bin/env python3
"""Check centre budgets and degree triples in the genus-three twisted cubic case."""
from itertools import combinations, combinations_with_replacement, product
from math import comb


def verify():
    triples = [entry for entry in combinations_with_replacement(range(1, 12), 3)
               if sum(entry) == 11 and entry[0] + entry[1] >= 4]
    assert len(triples) == 8
    assert [entry for entry in triples if entry[1] <= 2] == [(2, 2, 7)]
    assert [entry for entry in triples if entry[0] >= 3] == [(3, 3, 5), (3, 4, 4)]
    section_classes = [k for k in range(8) if 1 + 3*k <= 7]
    assert section_classes == [0, 1, 2]
    pairs = [(k, l) for k,l in combinations_with_replacement(section_classes[1:], 2)
             if 3+2*(k+l) <= 7]
    assert pairs == [(1, 1)]
    assert 3*4-3 > 7
    assert {1+3*k for k in section_classes}.isdisjoint({2, 3})
    assert 20-3-3-3 == 11
    assert (20-2*4, 20-(2*4+4-2)) == (12, 10)
    assert 3+1-2 == 2 and 20-3-3 > 12
    assert [entry for entry in triples if entry[0]>=2 and entry[1]>=3] == [(2,3,6),(2,4,5),(3,3,5),(3,4,4)]
    # On a reduced quartic base the fixed part of Q intersect X has degree ten.
    # A clean mark off the components of weight >=3 needs two distinct components.
    capacity = {1: 3, 2: 6, 3: 10}
    partitions = [(3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]
    for degrees in partitions:
        bounds = []
        for weights in product(*(range(10 // degree + 1) for degree in degrees)):
            if sum(degree * weight for degree, weight in zip(degrees, weights)) != 10:
                continue
            high = [d for d, n in zip(degrees, weights) if n >= 3]
            low = [d for d, n in zip(degrees, weights) if n < 3]
            bound = sum(capacity[d] for d in high)
            bound += sum(d * e for d, e in combinations(low, 2))
            bounds.append(bound)
        assert bounds and max(bounds) <= 10, (degrees, bounds)
    assert (2 * 8 - 2 * 3) % 4 != 0
    assert 1 + 3 * 3 < 11
    assert [entry for entry in triples if min(entry) >= 3] == [(3, 3, 5), (3, 4, 4)]
    print("Verified the quartic base cycle partitions and the exclusion of base degree two.")
    # Hilbert functions of the three special projection cokernels.
    for j in range(1, 15):
        plane = comb(j + 2, 2)
        for degree, defect in [(2, j), (3, 1)]:
            image = plane - (comb(j - degree + 2, 2) if j >= degree else 0)
            assert (3 * j + 1) - image == defect
        assert (3 * j + 1) - (j + 1) == 2 * j
    assert 17 - 4 > 12 and 14 - 3 > 10
    candidates = list(combinations_with_replacement(range(3, 12), 3))
    assert not any(sum(bs) == 8 for bs in candidates)
    assert [bs for bs in candidates if sum(bs) in (8, 9, 10)] == [(3, 3, 3), (3, 3, 4)]
    print("Verified the mixed projection defect counts and the single-support exceptions.")


if __name__ == "__main__":
    verify()
