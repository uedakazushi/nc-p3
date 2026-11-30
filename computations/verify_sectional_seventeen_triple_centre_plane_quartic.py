"""Check the exceptional plane determinant and the residual degrees through the triple centre."""

from sympy import Matrix, expand, symbols

g, a, b, c, r, s, t, n = symbols("g a b c r s t n")
matrix = Matrix([[0, g, 0, 0], [g, a, b, c], [0, b, r, s], [0, c, s, t]])
assert expand(matrix.det()+g**2*(r*t-s**2)) == 0
assert expand(((n+1)*(n+2)-n*(n-1))-(4*n+2)) == 0
for extra in (0, 1):
    assert 2*2+(4-extra)+extra == 8
    candidates = [d for d in (1, 2) if (4-extra) % d == 0]
    assert candidates == ([1, 2] if extra == 0 else [1])
print("Verified the isotropic block, residual degree budget and pencil Hilbert polynomial")
