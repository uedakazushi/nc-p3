"""Check the mixed ruled surface budgets and directrix parity."""
from itertools import product

assert [(m, k) for m, k in product(range(1, 6), range(3))
        if 14*m-4*m*m == 8+k] == [(1, 2)]
assert [(p, f) for p, f in product(range(1, 5), repeat=2) if p+f <= 2] == [(1,1)]
assert [(a, b) for a, b in product(range(3), repeat=2) if a+b <= 2
        and (5-a) % 2 == (5-b) % 2 == 0] == [(1,1)]
assert (4-1) % 2 == 1 and (4-2) % 2 == 0
print("Cuspidal ruling, separated-branch bound and directrix center parity verified.")
