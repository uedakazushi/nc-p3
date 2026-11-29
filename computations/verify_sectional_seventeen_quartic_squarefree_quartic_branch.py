"""Check the negative-section degree alternatives in the last two-line branch case."""
from itertools import product

for has_01, has_11, has_10 in product(range(2), repeat=3):
    k = 2-has_01-has_11
    e = 4-has_11-has_10
    assert e >= 2 and e > k
    if k == 0 and e <= 2:
        assert (has_01, has_11, has_10) == (1,1,1)
        assert e + 1 > 2
assert 4-(7-1)//2 == 1
print("PASS: a moving negative section needs multiple singular values; the constant case needs excess branches or values")
from itertools import combinations_with_replacement

budgets = {s: [p for size in range(5)
               for p in combinations_with_replacement((1,2), size)
               if sum(n*n for n in p) == 4+s] for s in (-4,-2,0)}
assert budgets[-4] == [()] and budgets[-2] == [(1,1)]
for ns in budgets[0]:
    assert all(sum(m*n for m,n in zip(ms,ns)) != 5
               for ms in combinations_with_replacement(range(5), len(ns)) if sum(ms) <= 4)
print("PASS: genus bound forbids the zero fixed divisor; the remaining kernel square budgets are two or zero")
partitions = ((1,1,1,1),(2,1,1),(2,2),(3,1),(4,))
assert [p for p in partitions if max(p)>=2 and any(k%2 for k in p)] == [(2,1,1),(3,1)]
assert 5-(2*3-4) == 3
