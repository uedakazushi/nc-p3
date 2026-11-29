"""Check cone-section budgets and the form of the quartic along a residual conic."""
from sympy import diff, expand, symbols

allowed = [(b, b-2, 8-2*b) for b in range(9) if b-2 >= 0 and 8-2*b >= 0]
assert allowed == [(2,0,4), (3,1,2), (4,2,0)]
assert all((7-m) % 4 for m in (1,2))
z,x,y,t,c,a,b,s,r,k = symbols('z x y t c a b s r k')
w = x*t-y*y
q = a*x*x + b*y*t
ell = x+t
F = z*z*q + z*w*ell + c*w*w
for v in (z,x,y,t):
    assert expand(diff(F,v).subs({z:0,x:s*s,y:s*r,t:r*r})) == 0
# The whole general ruling meets the marked vertex and the plane conic twice each.
assert expand(F.subs({x:k*s*s,y:k*s*r,t:k*r*r}) - z*z*k*k*q.subs({x:s*s,y:s*r,t:r*r})) == 0
print("PASS: cone degree bounds, vertex projection, conic gradient and double contacts")
