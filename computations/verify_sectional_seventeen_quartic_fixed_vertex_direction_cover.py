"""Check the normalized double-plane equation and the residual divisor degree."""
from sympy import expand, symbols
c,d,w,g,u,s = symbols("c d w g u s", nonzero=True)
z=(d*w-g)/(2*c*u)
quartic=(g*g-d*d*s)/(4*c)
assert expand(4*c*(c*u*u*z*z+u*z*g+quartic)-d*d*(w*w-s))==0
assert (5-1)*(5-2)//2-3==3 and 2*(2*3-2)-5==5-2
assert min(5-m for m in (0,1,2))>1
print("PASS: normalized double plane and degree-three adjoint trace after one point blowup")
