"""Enumerate the fixed-part and plane-genus bounds used in the projection."""
from itertools import combinations_with_replacement
from math import comb

for length in range(1,5):
    for parts in range(1, length+1):
        for local in combinations_with_replacement(range(1,5), parts):
            if sum(local) != length or parts == 4:
                continue
            lines = comb(parts,2) + sum(m >= 2 for m in local)
            assert lines <= 4
fixed = [0, 1, 3, 7]
assert [comb(6-b,2)+f for b,f in enumerate(fixed)] == [15,11,9,10]
assert 12+comb(2,2) < 17 and 16+comb(1,2) < 17
assert comb(6,3)-comb(4,3) == 16
assert [(b,d,(7-b)//d) for b in range(6) for d in (3,2)
        if (7-b)%d == 0 and (7-b)//d >= 2] == [(1,3,2),(1,2,3),(3,2,2)]
print("PASS: fixed schemes, birational mark bounds and three composite projections")
