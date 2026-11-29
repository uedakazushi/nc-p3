"""Enumerate the elliptic ruling and basepoint alternatives with exact arithmetic."""
from fractions import Fraction
from itertools import combinations_with_replacement

options = {}
for k in range(1, 5):
    options[k] = [l for l in range(1, 6) if 14*l*k-8*l*l-5*k*k >= 0]
assert options == {1: [1], 2: [1, 2], 3: [2, 3], 4: [2, 3, 4, 5]}
assert 8*(1-Fraction(1, 2))+2*(2*2-2) > 6
assert [l for l in options[4] if (7-3*l) % 4 == 0] == [5]
assert [l for l in options[3] if 6*l-l*l >= 5+2**2] == [3]
assert 8*(1-Fraction(1, 3))+Fraction(2, 3) == 6
clusters = []
for multiplicities in combinations_with_replacement(range(3), 4):
    extra = sum(2*n-n*n for n in multiplicities)-3
    if extra >= 0 and (7+sum(multiplicities)) % 2 == 0:
        clusters.append((multiplicities, extra))
assert clusters == [((0, 1, 1, 1), 0), ((1, 1, 1, 2), 0)]
for (ns, _) in clusters:
    common_product = 7+sum(ns)
    assert 2*common_product-12-sum(n*n for n in ns) == 5
assert -2*2**2+3*2 < 0
print("PASS: ruling lattice, residual centers and elliptic horizontal section bound")
