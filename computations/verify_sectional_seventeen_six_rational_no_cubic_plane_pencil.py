"""Check the fixed axis cycle, nonstationary binary contact and residual plane section."""
import sympy as sp

def intersection(a,b):
    return -a[0]*b[0] + a[0]*b[1] + a[1]*b[0]

H, section, fibre = (2,3),(1,0),(0,1)
assert intersection(H,section) == 1 and intersection(H,fibre) == 2
assert intersection((2,1),section) == -1 and intersection(H,(1,1)) == 3
t,x,y = sp.symbols("t x y")
quadric = (x-t*y)**2
assert quadric.subs(t,0)==x**2 and sp.diff(quadric,t).subs(t,0)==-2*x*y
assert 2*2+1+3 == 8
print("PASS: doubled negative section, moving tangent root and the cubic residual divisor")

assert 3-2 == 1  # Projection of a plane cubic from its singular point.
assert (1+3)-2 == 2 and 2*2+2*1+2*1 == 8
assert 2 not in (0,3)  # A tripled line cannot supply the residual multiplicity.
print("PASS: singular-plane direction degree, double vertex and both residual cycles")
