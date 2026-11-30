"""Enumerate conic-plane contacts after imposing the moving cusp cost."""
from itertools import product

assert [(a, k, g) for a, k, g in product(range(4), range(4), range(5))
        if 2*a+k == 5 and g == 4-a and 0 <= 2*g-3 <= 2] == [(2, 1, 2)]
assert [(s, k) for s, k in product(range(3), range(4)) if s+k == 5] == [(2, 3)]
assert not any(2+k == 5 for k in (0, 1, 2, 4))
for h, r in product(range(1, 9), repeat=2):
    orders = [2*h, h+2*r, 4*r]
    if orders.count(min(orders)) >= 2:
        assert h == 2*r
print("Mixed length-five fixed contacts, crossing genus and valuation parity verified.")
