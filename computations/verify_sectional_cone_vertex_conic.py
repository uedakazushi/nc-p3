"""Verify the rank-one plane identity and horizontal covering degree constraints."""
from sympy import Matrix, diag, expand, symbols

x, y, z, f, a, b, c, d = symbols("x y z f a b c d")
v = Matrix([x, y, z, x+y+z])
block = diag(a, b, c, 0)
assert expand((v*v.T+f*block).det() - f**3*a*b*c*v[3]**2) == 0

possibilities = []
for degree in (1, 2, 3):
    for ruling_index in range(3, 6):
        loss = 2*ruling_index - 2*degree
        if 0 <= loss <= 3:
            possibilities.append((degree, ruling_index, loss))
assert possibilities == [(2, 3, 2), (3, 3, 0), (3, 4, 2)]
# For a triple cover the evaluation defect is nonnegative; for a double
# cover add the line bundle on the ruling of degree one.
assert [(b0, b0-4) for b0 in (3, 4) if b0-4 >= 0] == [(4, 0)]
assert (3+1-2) + 1 - 2 == 1
print("PASS: residual double line, allowed degrees, and finite evaluation defects")
