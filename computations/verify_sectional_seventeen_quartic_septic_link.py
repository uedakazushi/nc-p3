"""Verify residual cubics, their syzygy degrees, and the sectional Hilbert polynomial."""
from sympy import Matrix, expand, symbols

h, b, l1, l2, a1, a2, n = symbols("h b l1 l2 a1 a2 n")
linear = Matrix([l1,l2,h])
quadratic = Matrix([a1,a2,-b])
minors = linear.cross(quadratic)
assert list(minors) == [-b*l2-h*a2, b*l1+h*a1, -a1*l2+a2*l1]
assert expand(linear.dot(minors)) == expand(quadratic.dot(minors)) == 0
def ambient(k):
    return (k+1)*(k+2)*(k+3)/6
assert expand(ambient(n)-3*ambient(n-3)+ambient(n-4)+ambient(n-5)) == 7*n-4
assert 2*7-(2*4-2) == 8
assert [(a,6-a) for a in range(1,4) if (a-1)*(5-a)>=4] == [(3,3)]
print("PASS: residual minors, both syzygies, Hilbert polynomial and canonical classes")
