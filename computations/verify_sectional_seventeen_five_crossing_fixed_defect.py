"""Check direction-root alternatives in the five-point plane lattice."""
from itertools import product

for multiplicity, degree in ((2, 2), (3, 1)):
    alternatives = [(square, 4 + square - degree) for square in (0, -2, -4)
                    if 4 + square >= degree]
    assert alternatives == ([(0, 2), (-2, 0)] if multiplicity == 2
                            else [(0, 3), (-2, 1)])
# Cauchy bounds the plane degree by one; sum of squares then bounds each entry.
for d in (0, 1):
    roots = [a for a in product(range(-1, 2), repeat=5)
             if sum(a) == 3*d and sum(x*x for x in a) == d*d + 2]
    if d == 1:
        assert len(roots) == 10
        assert all(sorted(a) == [0, 0, 1, 1, 1] for a in roots)
    else:
        assert len(roots) == 20
assert 2**2 - 1 - 1 - 1 == 1
print("PASS: fixed-root and residual basepoint budgets; ten plane-line roots and quadratic transform")
