"""Verify the ternary symmetric pencil certificate for a quadruple vertex."""
import sympy as sp

z, s, c, a, b, d, x, y, k, l, m = sp.symbols('z s c a b d x y k l m')
B = sp.Matrix([[0, 0, 0], [0, a, b], [0, b, d]])
C = sp.Matrix([[c, x, y], [x, k, l], [y, l, m]])
poly = sp.Poly((C + z*B).det(), z)
assert poly.degree() == 2
assert sp.expand(poly.LC() - c*(a*d - b**2)) == 0
assert sp.expand(poly.diff().as_expr() - ((C + z*B).adjugate()*B).trace()) == 0

# In the basis (p, C-perpendicular plane), C+sB has rank one exactly if
# its 2-by-2 Schur complement is zero. At that value d(z) is a pure square.
rank_one = sp.Matrix([c, x, y]) * sp.Matrix([[c, x, y]])/c
rooted = rank_one + (z-s)*B
assert sp.factor(rooted.det() - c*(a*d-b*b)*(z-s)**2) == 0
assert rank_one * sp.Matrix([-x, c, 0]) == sp.zeros(3, 1)
assert rank_one * sp.Matrix([-y, 0, c]) == sp.zeros(3, 1)
assert rank_one[0, 0] == c
print('Verified quadratic determinant, unique double root, and moving line excluding p.')
