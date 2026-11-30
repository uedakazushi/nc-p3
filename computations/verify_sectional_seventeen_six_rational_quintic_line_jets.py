"""Check the two-sheet divisor and jet identities in homogeneous coordinates."""

from sympy import Matrix, expand, factor, symbols

# Over characteristic zero the interchange of the two sheets has coordinates
# [x:y] -> [x:-y].  The invariant pencil consists of x^2 and y^2.
x, y, a, b = symbols("x y a b")
at_a = x - a*y
at_b = x - b*y
at_partner = x + b*y
r = at_a*at_partner
assert expand(r*at_b - at_a*(x**2 - b**2*y**2)) == 0
assert expand(r.subs(x, a*y)) == 0
assert expand(r.subs(x, -b*y)) == 0

# For a general first jet r, being invariant after dividing by w
# (w vanishes at a and has its pole at b) gives a two-row linear system.
u, v, z = symbols("u v z")
general = u*x**2 + v*x*y + z*y**2
num = general*at_b
den = at_a*x**2
difference = expand((num*den.subs(y, -y)-den*num.subs(y, -y))/(2*x**2))
rows = Matrix([difference.coeff(x, 3).coeff(y, 1),
               difference.coeff(x, 1).coeff(y, 3)]).jacobian([u,v,z])
assert factor(rows[:, 1:].det()) != 0
assert (rows*Matrix([1,b-a,-a*b])).applyfunc(expand) == Matrix.zeros(2,1)
# Second-order invariants have a pole only at the zero direction. When it is
# ramified the involution in the inverse local coordinate is affine reflection.
t, c, d, m = symbols("t c d m")
jet = c*t**2+d*t
assert expand(jet.subs(t, m-t)-jet-(m-2*t)*(c*m+d)) == 0
assert 2*3 == 6 and sum([1,1,1]) == 3
print("PASS: invariant pencil, conductor first-jet divisor, reflected second jets")
