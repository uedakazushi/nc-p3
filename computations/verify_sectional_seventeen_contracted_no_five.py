"""Check the ramified normal directions for a simple pair and the satellite."""
from sympy import Matrix, Poly, expand, symbols

w, v, r, r1, r2, z = symbols("w v r r1 r2 z")
a0, a1, b0, b1 = symbols("a0 a1 b0 b1")
direction = Matrix([a0+a1*z, b0+b1*z])
wedge = a0*b1-a1*b0
assert expand(Matrix.hstack(direction.subs(z, r1),
                            direction.subs(z, r2)).det()-(r2-r1)*wedge) == 0
assert expand(Matrix.hstack(direction.subs(z, r), direction.diff(z)).det()-wedge) == 0
assert expand(Matrix.hstack(direction.subs(z, 0), direction.subs(z, r)).det()-r*wedge) == 0
# Substitute y=w^2*v into a quadratic base fibre with a double centre.
A, B, C, J = symbols("A B C J")
image = (w**2 + w**2*v*(A+B*w+C*w**2)+(w**2*v)**2*J).expand()
reduced = Poly((image/w**2).expand(), w)
assert reduced.nth(0) == 1+v*A and reduced.nth(1) == v*B
# z*y*Q with Q(x,0,z)=c*x*z has degree-two first coefficient at x=1.
x, y, c, d, e, f = symbols("x y c d e f")
Q = c*x*z+y*(d*x+e*y+f*z)
assert (z*y*Q).diff(y).subs({x: 1, y: 0}) == c*z**2
assert (z*y*Q).subs(c, 0).expand().coeff(y, 1) == 0
print("Ramified directions are distinct; double fixed leaf forces the second leaf onto the same line.")
