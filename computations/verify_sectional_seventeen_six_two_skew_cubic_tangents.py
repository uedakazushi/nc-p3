"""Check the proximate cubic bases and high-center divisor balance."""
from itertools import permutations, product

import sympy as sp

for n in (1, 2, 3):
    # Along the strict line above the triple point each cubic follows a prefix.
    for first, second in product(range(n + 1), repeat=2):
        if first + second == n + 1:
            assert first and second

profiles = {(1, 1, 1, 1), *permutations((2, 1, 1, 0))}
for left, right in product(profiles, repeat=2):
    for positions in product(range(4), repeat=4):
        balance = [sum(left[i] + right[i] - 2 for i in range(4) if positions[i] == j)
                   for j in range(4)]
        doubled = sorted(positions[i] for row in (left, right) for i in range(4) if row[i] == 2)
        omitted = sorted(positions[i] for row in (left, right) for i in range(4) if row[i] == 0)
        assert (balance == [0] * 4) == (doubled == omitted)
# Projection of the normalized cuspidal cubic [u^3:t^2 u:t^3] from the
# smooth point with affine parameter z != 0. The cusp fiber has length two.
t, u, z = sp.symbols("t u z")
x, y, w = u**3, t**2*u, t**3
a, b = u*(t+z*u), t**2+z*t*u+z**2*u**2
assert sp.expand((t-z*u)*a - (y-z**2*x)) == 0
assert sp.expand((t-z*u)*b - (w-z**3*x)) == 0
assert sp.expand(b-z*a) == t**2
assert sp.gcd(a, b) == 1
# The remaining smooth point has parameter infinity.
assert (sp.cancel(x/u), sp.cancel(y/u)) == (u**2, t**2)
print("PASS: forced common tangent direction and all high-center support balances")
