"""Enumerate the common-center profiles against the two intersection forms."""
from itertools import combinations
multiplicities = (2,2,2,1,1,1,1,1)
profiles = set()
for count in range(1,5):
    for centers in combinations(range(8),count):
        if 2 not in centers:
            continue
        weight = sum(multiplicities[i] for i in centers)
        b = weight - 4
        if b not in (0,1):
            continue
        j = len(set(centers) & {0,1})
        assert j <= 1
        assert 4-count == 1+j-b
        assert 10-weight == 6-b
        profiles.add((b,j,4-count))
assert profiles == {(0,0,1),(0,1,2),(1,0,0),(1,1,1)}
print("PASS: four simple conic centers, fixed degree and all common-center profiles")
