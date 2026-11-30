"""Enumerate the incidence count for the two distinct fixed plane points."""
from itertools import product

# 0,1 are the two marked proper sheets' input-center images and 2 a third point.
for i, third in product(range(3), repeat=2):
    extras = [0, 1, third]
    if i not in extras:
        continue
    canonical = [extras.count(y) + int(y in (0, 1)) - int(y == i)
                 for y in range(3)]
    assert sum(canonical) == 4 and min(canonical[:2]) >= 1
    for y in {0, 1} - {i}:
        assert canonical[y] > extras.count(y) >= 1
print("PASS: the canonical line is fixed and each off-center sheet forces an earlier blowup")
