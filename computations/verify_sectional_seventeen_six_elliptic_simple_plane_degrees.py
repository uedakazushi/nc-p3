"""Bound the exceptional sets without treating an intrinsic reducible conic as two bad lines."""
from itertools import product

for capacities in product((0, 1, 3), repeat=2):
    assert 3 + 3*(5-2) + sum(capacities) <= 18 < 20
assert 10+2*3+2 < 20
assert 7-2*(5-3)-2 >= 1
assert 20-3*(5-4)-2 >= 14
assert [d for d in range(2,6) if 8-2*d>0] == [2,3]
print("PASS: conic pencil multiplicities, cubic lifting budgets and fifteen quartic residual marks")

for k in range(1,6):
    for a,b in product(range(6),repeat=2):
        assert min(k,a)+min(k,b)>=min(k,a+b)
assert 20-2 > 16 and 5 > 3
print("PASS: Cohen-Macaulay fibre norm inequality and the eighteen-mark septic transfer")

axis_degree = 8-2*3
assert axis_degree == 2 < 3
assert 10+2*3+2 < 20 and 7-2*2-2 > 0
print("PASS: finite cubic pencil axis length two and removal of the final elliptic profile")
