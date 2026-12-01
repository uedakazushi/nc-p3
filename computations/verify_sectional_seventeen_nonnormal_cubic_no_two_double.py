"""Check the two elementary transforms, conductor parity, and the surviving cubic profiles."""
from collections import Counter

def elementary_transforms(index):
    if index == 0:
        return {1}
    return {index-1,index+1}

indices = {end for mid in elementary_transforms(1) for end in elementary_transforms(mid)}
assert indices == {1,3}
nef = [j for j in indices if 2-j >= 0]
assert nef == [1]
for j in indices:
    b = j+2
    assert -4*j+4*b == 8 and (-2*j+b) == 2-j
for removed in (0,2,4):
    assert (5-removed)%2 == 1
assert 2 < 4-1
full = [(j,r,g) for j in (1,3) for r,gs in [(1,(0,)),(2,(1,2,3)),(3,(2,3))]
        for g in gs if j!=3 or r!=3]
remaining = [row for row in full if row != (1,1,0) and row[1:] != (2,1)]
assert len(full) == 10 and Counter(row[0] for row in remaining) == {1:4,3:3}
print("Two double centres excluded on each ruled cubic; seven numerical rows remain.")
