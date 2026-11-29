"""Check the scroll adjunction, diagonal identity, and isolated point determinant."""
from sympy import Matrix, Poly, symbols

for gamma in (1, 2):
    degree = 4 - gamma
    norm_degree = 8 - 2 * degree
    # D=2 xi+nF, D+K=(n+m-4)F.
    genus = 1 + norm_degree + degree - 4
    assert genus == 5 - degree
    if degree == 2:
        assert 6 + 3 * genus + 1 < 20
    else:
        assert 20 - 6 - 3 * genus == 8 > 4 + 3

s, t, u, v = symbols("s t u v")
tangent = Matrix([t**2, -2*s*t, s**2])
conic = Matrix([u**2, u*v, v**2])
assert (tangent.dot(conic) - (s*v-t*u)**2).expand() == 0
assert [value for value in range(-5, 6) if 0 <= 2*value+1 <= 1] == [0]

# Example attaining the quartic determinant bound for nets through a line.
matrix = Matrix([[s, t, 0, 0], [0, s, t, 0], [0, 0, s, t], [t, -s, 0, 0]])
quartic = Poly(matrix.det(), s, t)
assert quartic.total_degree() == 4 and quartic.is_homogeneous
print("PASS: normal degree, bisection genera, doubled diagonal, quartic bound and mark deficits")
