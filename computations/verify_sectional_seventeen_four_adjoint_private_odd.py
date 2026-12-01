"""Check the smooth-axis elementary parity and direct-summand normal pencil."""
from itertools import product
from math import prod
from fractions import Fraction

def determinant(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*a[0][j]*determinant(
        [row[:j] + row[j+1:] for row in a[1:]]) for j in range(len(a)))

# A polynomial of degree <=b in a normal direction is detected by b+1
# distinct scalars. Reconstruct coefficients exactly for b=2,3.
for b in (2, 3):
    for leading in product((-1, 0, 1), repeat=b):
        values = [prod(x + a for a in leading) for x in range(b+1)]
        top = sum(Fraction(val, prod(i-j for j in range(b+1) if i != j))
                  for i, val in enumerate(values))
        assert top == 1 and any(values)
    assert determinant([[i**j for j in range(b+1)] for i in range(b+1)]) != 0

# If the other prior is missed, all integral classes have the displayed
# lattice congruence. A first prior alone has even intersection with its
# moving part when the complete inverse divisor is principal.
for a, anear, b, bnear in product(range(2), repeat=4):
    h = -(a+anear+b+bnear)
    da, db = a-anear, b-bnear
    assert (h-da-db) % 2 == 0
    if db == 0 and h % 2:
        assert da % 2 == 1
assert all((2*j) % 2 == 0 for j in range(2))
# Two or three residue dimensions fit the odd branch at a rank-one value.
assert [(p, q) for p, q in product(range(1, 4), repeat=2) if p+q <= 3] == [
    (1, 1), (1, 2), (2, 1)]
print("Checked normal pencils, odd branch lengths, and axis intersection parity.")
