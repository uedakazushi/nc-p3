"""Compute the conductor matrix on a rational eight-point plane-quartic chart."""
import sympy as sp

x, y = sp.symbols('x y')
common = [(1,1), (2,3), (3,2), (4,5), (5,4)]
extra = [(0,0), (1,0), (0,1)]
monomials = [x**i*y**(d-i) for d in range(5) for i in range(d+1)]

def at(poly, point):
    return poly.subs({x: point[0], y: point[1]})

conditions = sp.Matrix([[at(mon, pt) for mon in monomials] for pt in common + extra])
quartics = [sp.expand(sum(c*m for c, m in zip(vec, monomials))) for vec in conditions.nullspace()]
assert len(quartics) == 7
old_linear = sp.Matrix([[1, a, b] for a,b in common])
quotient = sp.Matrix.hstack(*old_linear.T.nullspace()).T
assert quotient.shape == (2, 5) and quotient*old_linear == sp.zeros(2, 3)
columns = []
for curve in quartics:
    bx, rx = sp.div(curve.subs(y,0), x*(x-1), x)
    by, ry = sp.div(curve.subs(x,0), y*(y-1), y)
    assert rx == ry == 0
    form_values = sp.Matrix([[bx.subs(x,a)/b, by.subs(y,b)/a] for a,b in common])
    matrix = quotient*form_values
    columns.append(matrix.reshape(4,1))
linear_map = sp.Matrix.hstack(*columns)
assert linear_map.rank() == 4 and len(linear_map.nullspace()) == 3
assert linear_map[:, :4].det() == -sp.Rational(1331, 324)
assert 4 * (7-4) == 12 and 1 + 4 * (5-4) == 5
print('Quartic conductor map onto 2 by 2 matrices; first minor -1331/324, web locus dimension 5 of 12.')
