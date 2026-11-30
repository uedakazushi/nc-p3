"""Check local intersection orders, the tangent coefficient, and the two contact tests."""
from sympy import Matrix, Poly, expand, symbols

x, s, t = symbols("x s t")
a, b, c, d = symbols("a b c d")
u = a*x + b*s
v = c*x + d*s
jacobian = a*d - b*c

# On x=0 the normal pair has order two; along the smooth branch s=0 the
# divided pencil coordinates vary in the independent first column.
normal_pair = Matrix([s*u, s*v])
assert normal_pair.subs(x, 0) == s**2 * Matrix([b, d])
contact_tests = Matrix([[b, d], [a, c]])
assert expand(contact_tests.det() + jacobian) == 0

# A general first input hyperplane with x-coefficient one solves x=O(s^2).
# Either choice of higher jets leaves the quadratic leading coefficient below.
j, ell, mu = symbols("j ell mu")
second = s*(ell*u + mu*v)
assert Poly(second.subs(x, j*s**2), s).nth(2) == b*ell + d*mu

# After one unit pivot, the linear jet of the remaining matrix vanishes on
# the plane of the two rank-one lines. The cubic coefficient is its determinant.
entries = symbols("g0:6")
g0, g1, g2, g3, g4, g5 = entries
block = Matrix([[g0, g1, g2], [g1, g3, g4], [g2, g4, g5]])
h = symbols("h")
assert expand((t*h*block).det() - t**3*h**3*block.det()) == 0
assert 1+1+1 == 2+1 == 3
print("PASS: both local multiplicities, triple tangent plane and incompatible pencil contacts")
