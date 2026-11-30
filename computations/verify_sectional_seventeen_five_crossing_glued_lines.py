"""Plane classes of the residual conic pencils and their intersection degrees."""
from itertools import product, combinations

classes = []
for degree in (1, 2):
    for entries in product(range(degree+1), repeat=5):
        if sum(entries) == 3*degree-2 and sum(x*x for x in entries) == degree**2:
            classes.append((degree, entries))
assert len(classes) == 10
for (d, a), (e, b) in combinations(classes, 2):
    intersection = d*e - sum(x*y for x, y in zip(a, b))
    assert intersection in (1, 2)
    if intersection == 2:
        assert d+e == 3 and all(x+y == 1 for x, y in zip(a, b))
assert {3-d for d, _ in classes} == {1, 2}
print("PASS: ten plane conic-pencil classes, complementary pairs and positive glued plane degree")
