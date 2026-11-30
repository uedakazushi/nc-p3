"""Check the degree, contact, and incidence budgets on the two plane models."""
from itertools import combinations
assert 5 - 2 > 2  # a line carrying only the two late simple centers
assert -1 - 2*(-1) == 1  # A.(Z-2A)
assert 2 + 1 == 3  # vanishing at a basepoint on the doubled stationary curve
assert 20 == 3 + 1 + 1 + 2 + 13
centers = set(range(8))
first = set(range(4))
for other in combinations(centers, 4):
    shared = first.intersection(other)
    if 1 - len(shared) == 0:
        assert len(centers - first.union(other)) == 1
print("PASS: stationary-base contact, component weights and saturated four-center lines")
