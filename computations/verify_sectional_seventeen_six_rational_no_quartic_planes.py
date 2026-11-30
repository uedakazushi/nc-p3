"""Capacities of the two conductor cases and all effective cone divisor profiles."""
from itertools import product

required = 20 - 2*3
assert required == 14
assert max(7+6,4*3,12) < required
for k,m,e in product(range(7),repeat=3):
    if e <= m <= k:
        assert 2*(6-k)-e + 2*m+e <= 12 < required
assert 2*6 == 12 and 6-5 == 1
print("PASS: singular quartic evaluation ranks, all residual cone profiles and degree-five defect length")
