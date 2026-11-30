"""Check the direction pencil pair, plane-center differences and quadric multiplicities."""
from itertools import product

for i, k in product(range(5), repeat=2):
    lo = [int(j == i) for j in range(5)]
    hi = [int(j != k) for j in range(5)]
    pair = 2 - sum(a*b for a, b in zip(lo, hi))
    root = [a+b-1 for a, b in zip(lo, hi)]
    assert pair == (2 if i == k else 1)
    assert root == [int(j == i)-int(j == k) for j in range(5)]
profiles = {tuple(sorted(m)) for m in product(range(4), repeat=4)
            if sum(m) == 7 and sum(x*x for x in m) == 13}
assert profiles == {(1, 2, 2, 2)}
for multiplicities in ((2,), (1, 1)):
    assert sum(2*m for m in multiplicities) == 4 > 2
print("PASS: pencil pairs and roots, four-center quadric profile, and bitangent contact totals")
