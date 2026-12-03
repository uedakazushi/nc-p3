#!/usr/bin/env python3
"""Check centre budgets and degree triples in the genus-three twisted cubic case."""
from itertools import combinations_with_replacement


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
    print("Verified the length-two and length-three mark budgets and the four remaining degree triples.")


if __name__ == "__main__":
    verify()
