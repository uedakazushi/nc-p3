"""Exhaust the finite incidence mark counts and the last vertical shifts."""
from itertools import product

assert 3+4*3+4 == 19 < 20
assert 20-4//2 >= 17
assert 20-2*3-4 == 10 > max(8, 3*3)
assert 2*2+3 < 8 and 2*2+4 == 8
assert 20-3-4 == 13 and 20-3-3 > 13
# Only the two centre mothers and the unique uncentred drop can carry
# shifts in the degree-four extremal configuration. Their lines are distinct.
profiles = []
for first, second, drop in product(range(-1,3),range(-1,3),range(3)):
    if first+second+drop:
        continue
    weights = (2+2*first,2+2*second,2*drop)
    if max(weights) == 4:
        profiles.append(weights)
assert set(profiles) == {(4,0,0),(0,4,0),(0,0,4)}
assert 2+2*0 == 2 and 2+2*1 == 4
print("PASS: all conic plane degree budgets, quadratic base lines and the three single-support profiles")
