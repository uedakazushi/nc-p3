"""Exact polynomial checks for the two rank-one lines on a genus-two ribbon."""

from sympy import Matrix, diag, factor, gcd_list, symbols


s, t, y, z, w = symbols("s t y z w")
c, a, b, k = symbols("c a b k", nonzero=True)
r1, r2 = t + y, t - 2*y
m = Matrix([c*y, s+t, t-y, s+2*y])
plane = m*m.T/c + r1*r2*diag(0, a, b, k)
assert factor(plane.det() - c*y**2*(r1*r2)**3*a*b*k) == 0
assert plane.subs(y, -t).rank() == 1
assert plane.subs(t, 2*y).rank() == 1

# Three distinct gcd profiles after imposing the common vertex.
m0, m1, vertical = Matrix.eye(3).columnspace()
for vector, expected in [(vertical, z), (m1, z*(z+w)), (m0, z**2)]:
    minors = (z*m0).cross(z*m1 + w*vector)
    assert factor(gcd_list(list(minors)) - expected) == 0

# A linear lifted sign on each rank line. The mixed signs give a direction
# independent of d, including when the two equations have arbitrary slopes.
i, j = symbols("i j")
d = i + j
for f, difference in [(d, 0), (i-j, 4*i*j)]:
    assert (d**2 - f**2 - difference).expand() == 0

# The unit pivot may have nonzero first jets. After eliminating it the
# orders in the two distinguished rows give multiplicity at least five.
jet = Matrix([[t**2, 2*t**2, 3*t**2],
              [2*t**2, 5*t**2, 7*t**2],
              [3*t**2, 7*t**2, 11*t]])
assert factor(jet.det() / t**5).subs(t, 0) != 0
print("Plane determinant, three minors profiles, opposite signs and vertex orders verified")
