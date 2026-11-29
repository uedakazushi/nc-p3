"""Verify the count and orthogonal-complement bounds used at a normal node."""
from fractions import Fraction

outside = [4,2,0]
assert [2*k+c for k,c in enumerate(outside)] == [4,4,4]
assert all(3*k+outside[k] < 6 for k in (0,1))
k = 2
assert Fraction(18-8*k,9-2*k) < Fraction(1,2)
assert 6-(7-6) == 5
print("PASS: normal-node mark capacities and the five unit-degree lower bound")
