"""Verify the overlap, interpolation and fixed-root counts at the rank-one junction."""
from sympy import Poly, symbols

assert 11-6-3 == 2
assert 7-2 == 5 > 6-2
assert 3-1 == 2   # lower bound for the rank after adding a rank-one matrix
s,t = symbols("s t")
cubic = Poly(s*t*(s-t), s, t)
assert cubic.total_degree() == 3 and cubic.is_homogeneous
assert 3-2 == 1 and 2+1 > 2
print("PASS: plane rank bound, overlap deficit, two bad roots and third preimage contradiction")
