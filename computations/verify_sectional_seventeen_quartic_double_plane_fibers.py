"""Verify the intersection lattice bounds for the crepant double plane."""
from fractions import Fraction
from itertools import product

half = Fraction(1, 2)
profiles = set()
for j, b, h in product((1, 3), (2, 4), range(4)):
    if 0 <= 3-h <= min(j, 4-b) and h*h <= b*(9*half-j):
        profiles.add((j, b, h))
assert profiles == {(1, 2, 2), (3, 2, 1), (1, 4, 3)}

for j, b, h in profiles:
    upper = (9*half - j - Fraction(h*h, b)) * 3*half
    assert all((s-5*half)**2 > upper for s in range(j-3+h+1))
    assert j+1 < 5
    assert (5-j)**2 > 9-2*j

# When the kernel system has no fixed exceptional divisor, all three
# input centers are shared and no unshared center lies on a ruling lift.
assert (5*half)**2 > (9*half-3)*3*half
print("PASS: three base profiles and both positive direction degrees excluded")
