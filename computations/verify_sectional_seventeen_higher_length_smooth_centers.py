"""Enumerate smooth-center budgets, cover degrees and Pluecker jet orders."""
from itertools import product

lengths = range(5, 13)
fixed = range(2, 5)
assert not [(d, c) for d, c in product(lengths, range(2)) if 3*(d-2-c) <= d]
assert [(d, c, m) for d, c, m in product(lengths, fixed, range(8))
        if d == 3*m and c == 2*m-2 and 2*m <= 4] == [(6, 2, 2)]
assert {(a, c) for a, c in product(range(4), fixed) if c == 5-2*a} == {(1, 3)}
assert [(m, c) for m, c in product(range(1, 8), (2, 3))
        if 14*m-4*m*m == 8+c] == [(1, 2)]
assert [(p, f) for p, f in product((2, 4, 6), range(3)) if p+3*f == 2] == [(2, 0)]
print("Higher fixed weights, smooth-center strata and separated-ruling budget verified.")
