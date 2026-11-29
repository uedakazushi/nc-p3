"""Check the two directional plane budgets and the removed simple conic root."""
from sympy import Poly, expand, symbols
assert [(d, d*d-8, 4*d-7) for d in (6,5)] == [(6,28,17),(5,17,13)]
assert (6*2-1,6*1,4*2,4*1) == (11,6,8,4)
s,t,k,a,b = symbols("s t k a b")
# Conic X Z-Y^2 and the chord joining parameters a,b in the finite affine chart.
X,Y,Z = s+t,s*a+t*b,s*a*a+t*b*b
w = expand(X*Z-Y**2)
assert expand(w-s*t*(a-b)**2)==0
assert expand((w*(X+k*Y))/s - t*(a-b)**2*(X+k*Y))==0
print("PASS: directional mixed intersections and tangent-cone residual roots")
