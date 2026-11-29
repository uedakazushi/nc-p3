"""Check the conic-bundle inequality and the saturated two-center direction lattice."""
from itertools import product

assert all(4*(c1_square-2) < -1 for c1_square in range(-8, 1))
assert 8 - (7-5) == 2*4-2
profiles = [(a,b) for a,b in product(range(6), repeat=2)
            if a == 1 and a+b == 5 and a*a+b*b <= 20]
assert profiles == [(1,4)]
n, m = (2,2), profiles[0]
assert sum(a*a for a in n) == 8
assert sum(a*b for a,b in zip(n,m)) == 10
assert sum(b*b for b in m) == 17
print("PASS: conic-bundle intersection contradiction and the unique two-center profile")
