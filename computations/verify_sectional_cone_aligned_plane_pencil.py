"""Check the conductor valuations and the first transverse determinant coefficient."""
from sympy import Matrix, Poly, expand, symbols

s, t, beta, c, u, v, f, g, h = symbols("s t beta c u v f g h")


def order(poly):
    return min(i for (i,), coefficient in Poly(poly, s).terms() if coefficient)


def orders(U, V, linear, quadratic):
    ell, form = linear(U, V), quadratic(U, V)
    return order(t*ell + form), order(form) - order(ell)


tangent = lambda U, V: c*V
generic = lambda U, V: f*U**2 + g*U*V + h*V**2
assert orders(s, s**2, tangent, generic) == (2, 0)
assert orders(u*s, v*s, tangent, generic) == (1, 1)
assert orders(s**2, s**3, tangent, generic) == (3, 1)
assert orders(s**2, s**3, lambda U, V: u*U+v*V, generic) == (2, 2)
# The residual graph is still t=O(s^3) when its s^2 coefficient vanishes.
assert orders(s**2, s**3, lambda U, V: u*U+v*V,
              lambda U, V: g*U*V+h*V**2) == (2, 3)

a, b, d, m, n, p = symbols("a b d m n p")
block = Matrix([[a, b], [b, d]])
linear = Matrix([[m, n], [n, p]])
mixed = Matrix([[1, 2], [3, 5]])
matrix = block.row_join(s*mixed).col_join((s*mixed.T).row_join(s*linear))
assert expand(matrix.det()).coeff(s, 2) == expand(block.det()*linear.det())
print("PASS: nodal and cuspidal ruling orders and transverse determinant coefficient")
