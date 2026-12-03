"""Compute the signed maximal minors of the two fibre matrices."""
from sympy import Matrix, symbols, simplify


def signed_minors(rows):
    matrix = Matrix(rows)
    return tuple(simplify((-1)**j * matrix[:, [k for k in range(4) if k != j]].det()) for j in range(4))


u, v, a, b, c, d = symbols('u v a b c d')
# k,l,h,w coordinates; doubled line m=l, h independent of (k,l).
double = signed_minors([[0, u, -v, 0], [-u, -v, 0, 0], [v, 0, 0, 0]])
assert double == (0, 0, 0, v**3)
# Reduced conic, k,l,m,w basis, h = ak+bl+cm+dw.
reduced = signed_minors([[-a*v, u-b*v, -c*v, -d*v], [-u, 0, -v, 0], [v, 0, 0, 0]])
assert reduced == (0, d*v**3, 0, v**2*(u-b*v))
print('A doubled plane line has fibre divisibility exactly v^3. Reduced conic minors have divisor 2z if d != 0, 2z+z\' otherwise.')
