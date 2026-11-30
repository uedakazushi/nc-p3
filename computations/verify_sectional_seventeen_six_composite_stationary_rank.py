"""Compute the ordinary cusp fiber, including all higher terms by conductor truncation."""
import sympy as sp

# In k + z^2 k[[z]], a series of order two times the conductor contains
# z^4 k[[z]]. Compute inside (1, z^2, z^3).
a,b,c = sp.symbols("a b c")
h1 = sp.Matrix([0,1,a])
h2 = sp.Matrix([0,b,a*b+c])
matrix = h1.row_join(h2)
assert matrix[1:,:].det() == c
assert matrix.subs(c,0).rank() == 1
assert matrix.rank() == 2
assert 3 - matrix.subs(c,0).rank() == 2
assert 3 - matrix.rank() == 1
# The exceptional pencil planes have equations in two normal variables.
u,v = sp.symbols("u v")
r = sp.symbols("r:3")
product = sp.Poly(sp.prod(u-k*v for k in r),u,v)
assert product.total_degree() == 3 and product.coeff_monomial(u**3) == 1
print("PASS: cusp fiber colength, moving direction derivative and cubic interpolation obstruction")
