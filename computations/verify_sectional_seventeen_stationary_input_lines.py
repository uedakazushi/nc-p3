"""Verify the normal quadratic space, exceptional directions and chord pencil."""
import sympy as sp
from itertools import combinations_with_replacement

x = sp.symbols("x0:4")
pairs = list(combinations_with_replacement(range(4), 2))
coeff = sp.symbols("a:10")
form = sum(a*x[i]*x[j] for a, (i,j) in zip(coeff,pairs))
conditions = []
for variable in x:
    gradient = sp.diff(form, variable).subs({x[2]:0, x[3]:0})
    conditions.extend(sp.Poly(gradient, x[0], x[1]).coeffs())
matrix = sp.linear_eq_to_matrix(conditions, coeff)[0]
assert matrix.rank() == 7
survivors = [pairs[i] for i in range(10) if matrix[:,i].is_zero_matrix]
assert survivors == [(2,2),(2,3),(3,3)]

a, d, e, B = sp.symbols("a d e B", nonzero=True)
direction = sp.Matrix([[1,0,0],[0,1,0],[-d/a,-e/a,-B/a]])
assert sp.factor(direction.det()) == -B/a
c = sp.Matrix(sp.symbols("c:3"))
v = sp.Matrix(sp.symbols("v:3"))
center = c.cross(v)
assert c.dot(center).expand() == v.dot(center).expand() == 0
# The center lies on the conic precisely when the quadratics share a root.
s = sp.symbols("s")
quad = sp.Matrix([s**2,s,1])
assert sp.expand(sp.resultant(c.dot(quad),v.dot(quad),s)
                 - (center[1]**2-center[0]*center[2])) == 0
print("PASS: line-square polars, exceptional conic and basepoint-free chord pencil")
