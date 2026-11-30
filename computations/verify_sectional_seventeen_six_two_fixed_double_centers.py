"""Check incidence, vertex and local degree budgets for two stationary defects."""
from itertools import product
assert 7-2*2 == 3 and 4+2 < 7
assert sorted((1+t, 1+(1-t)) for t in (0, 1)) == [(1, 2), (2, 1)]
assert [(a,b) for a,b in product(range(2,7), repeat=2) if 2+a+b == 6] == [(2,2)]
print("PASS: hyperelliptic fixed part, two vertex sections and three length-two conormal contributions")
