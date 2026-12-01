"""Check the intersection bounds for the genus-three double-exception conductor."""
from fractions import Fraction
import sympy as sp

pp, jp, jj = 3, 7, 13
assert jj+2*jp+pp==30 and jj-2*jp+pp==2
assert Fraction(2)-Fraction(6**2,8)==Fraction(-5,2)
assert 2*7-(-4)-2*8==2

# 0 < j <= d and 2d^2 <= 5j imply d <= 2.
assert [(d,j) for d in (1,2) for j in range(1,d+1) if 2*d*d<=5*j] == [(1,1),(2,2)]
u,v=sp.symbols("u v")
assert sp.expand(u*(u-1)+v*(v-1)-u-(u*(u-2)+v*(v-1)))==0
assert sp.expand(u*(u-2)-((u-1)**2-1))==0
# Component coefficients in the total-transform basis (D, old_i, e_d, e_s).
K = sp.Matrix([-2,1,1,1])
H = sp.Matrix([3,-1,-2,-1])
P = sp.Matrix([2,-1,0,0])
exceptional_double = sp.Matrix([0,0,1,0])
assert K+2*H-2*P+exceptional_double == sp.Matrix([0,1,-2,-1])
print("Adjoint-quadric calculation, both possible negative-part pairs, and final coefficients verified.")
