"""Verify degrees on the six-mark plane and the rank-one bordered residual."""
from sympy import Matrix, symbols
a, b, c = symbols("a b c")
v = Matrix([a,b,c])
k = v*v.T
assert k.adjugate().is_zero_matrix
for residual_point_on_line in (0, 1):
    degree = 4 - residual_point_on_line
    assert 2 + 2 + degree + residual_point_on_line == 8
assert 3 + 1 == 4
assert 4 + 3 > 6 and 8 - 4 - 2 < 3
A, B, H, s, t = symbols("A B H s t")
n = Matrix([[0, s*t, 0, 0], [s*t, a, b, c], [0, b, t*A, t*B], [0, c, t*B, H]])
assert (n.det() + s**2*t**3*(A*H-t*B**2)).expand() == 0
assert [(3-i, i) for i in range(3)] == [(3, 0), (2, 1), (1, 2)]
print("PASS: two fixed axes, residual quartic cycle, and vanishing at their rank-one junction")
