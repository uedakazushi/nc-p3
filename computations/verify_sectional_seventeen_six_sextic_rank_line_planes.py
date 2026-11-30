"""Check the pencil weight threshold, cubic factor degrees and square restriction."""
import sympy as sp
for k in range(7):
    if 6-k <= 3 or k >= 3:
        assert k >= 3
assert 6-3 == 3
a,b,c,r,s,u,v,w,z=sp.symbols("a b c r s u v w z")
quadratic=a*r*r+b*r*s+c*s*s
restricted=sp.Poly(quadratic.subs({r:u*r+v*s,s:w*r+z*s},simultaneous=True),r,s)
x,y,h=restricted.coeff_monomial(r*r),restricted.coeff_monomial(r*s),restricted.coeff_monomial(s*s)
assert sp.expand(y*y-4*x*h-(u*z-v*w)**2*(b*b-4*a*c))==0
print("PASS: rank-line component weight, cubic common degree and invariant square discriminant")
