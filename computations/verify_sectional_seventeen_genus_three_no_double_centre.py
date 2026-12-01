"""Verify the fundamental-cycle and restricted-divisor arithmetic for (2,1)."""
from fractions import Fraction
from itertools import product
from math import isqrt

# D.P=4, P^2=3, D^2=2, Z.P=0, Z^2=-2, Delta degree two.
bound = (2 - Fraction(16, 3)) * -2
assert bound == Fraction(20, 3)
assert isqrt(int(bound)) == 2

# Each signed coefficient is bounded by sqrt(sum m_i^2) <= 2.
profiles = {tuple(sorted(m)) for m in product(range(-2,3), repeat=5)
            if sum(m) == 4 and sum(t*t for t in m) <= 4}
assert profiles == {(0,1,1,1,1)}

# Divisor coordinates (D, sum of five old exceptional classes, e_d, e_s, e_i).
P = (2,-1,0,0,0)
H = (3,-1,-2,-1,0)
adjoint = (1,0,-1,0,0)
Z = (1,-1,0,0,1)
assert tuple(2*p-h-k-z for p,h,k,z in zip(P,H,adjoint,Z)) == (-1,0,3,1,-1)
# Substituting D|C=K_C+beta gives 2 beta + sigma - alpha - K_C.
assert tuple(a+b for a,b in zip(adjoint,(-1,0,3,1,-1))) == (0,0,2,1,-1)
print("Verified fundamental-cycle degree, all signed centre profiles and the theta identity.")
