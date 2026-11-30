"""Verify the intersection, parity and Hodge-index bounds on the input-minimal model."""
from fractions import Fraction as F
assert [n for n in range(8) if 14*n-8*n*n >= 4] == [1]
assert [n for n in range(1,8,2) if n*(7-2*n) >= 4] == [1]
assert [n for n in range(10) if (n-F(7,4))**2 <= F(17,16)] == [1,2]
assert [s for s in (4,5,6) if (s-5) % 2 == 0] == [5]
for s in (4,5,6):
    assert (11-s-F(7,2))**2 > 2*(F(49,8)-s)
print("PASS: adjunction fibre degrees, unique genus-two basepoint, and normal sectional-genus bounds")
