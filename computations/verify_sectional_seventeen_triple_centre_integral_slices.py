"""Verify the rank-one perturbation determinant and degree possibilities."""

from sympy import Matrix, diag, expand, symbols

x, y, z, b, a, c, d = symbols("x y z b a c d")
point = Matrix([x, y, z])
constant = diag(Matrix([[a, c], [c, d]]), 0)
matrix = point * point.T + b * constant
assert expand(matrix.det() - b**2 * (a*d-c**2) * z**2) == 0
assert matrix[:, 2] == z * point
assert matrix.subs(b, 0).adjugate().applyfunc(expand) == Matrix.zeros(3)
for degree, possibilities in [(6, [1, 2, 3]), (5, [1]), (4, [1, 2])]:
    assert [m for m in range(1, 4) if degree % m == 0] == possibilities
print("Verified the double conic normal form and residual degree possibilities")
