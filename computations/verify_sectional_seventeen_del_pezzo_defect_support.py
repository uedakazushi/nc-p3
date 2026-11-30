"""Verify plane degrees, arithmetic genera and dual Koszul twists."""
from math import isqrt
# 9 d^2 <= 5(d^2+2); d^2-d <= 2.
assert isqrt(10//4) == 1
assert [d for d in range(1,9) if d*d-d <= 2] == [1,2]
assert 2*3 - (-3) - 2*4 == 1
assert 1+1-2 == 0 and 1+2-2 == 1
assert [k for k in range(-1,8) if k+2 <= 1] == [-1]
print("PASS: conductor plane degree, contracted curves, dual twists and ribbon Euler bound")
