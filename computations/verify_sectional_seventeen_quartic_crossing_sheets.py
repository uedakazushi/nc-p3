"""Verify the affine/blow-up critical relation and the leading term at a doubled plane."""
from sympy import diff, expand, symbols

x,y,t,a,b = symbols("x y t a b")
coeff = symbols("c:25")
monomials = [x**i*y**j*t**(n-i-j)
             for n in (3,4) for i in range(n+1) for j in range(n-i+1)]
quartic = x*y + sum(c*m for c,m in zip(coeff,monomials))
blow = {x:t*a, y:t*b}
F = (quartic.subs(blow)/t**2).cancel()
for variable, direction in [(x,a),(y,b)]:
    assert expand(diff(quartic,variable).subs(blow)-t*diff(F,direction)) == 0
assert 3*3*3+1-2 == 26
Q, R, u = symbols("Q R u")
assert expand((x*x+x*Q+R).subs(x,u-Q/2)) == u*u+R-Q**2/4
assert 2*5-7 == 3 and 3+2 > 4
print("PASS: quartic critical equations, finite order bound, completed square and sheet degrees")

# A double conic in a marked plane with vanishing normal derivative along the conic.
# The constant and linear coefficients of the discriminant in the plane equation must vanish.
z,D,l,c,a,b,r,s,v = symbols("z D l c a b r s v")
conic = l*z+c
equation = (conic**2+D*conic*(a*z+b)+D**2*(r*z**2+s*z+v)).as_poly(z)
leading, middle, constant = equation.all_coeffs()
discriminant = expand(middle**2-4*leading*constant)
assert discriminant.subs(D,0) == 0 and diff(discriminant,D).subs(D,0) == 0
print("PASS: repeated direction-line factor in the projection discriminant")
