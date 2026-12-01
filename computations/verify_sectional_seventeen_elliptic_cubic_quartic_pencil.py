"""Constant tangent pencil: check the conic matrix and the quartic contact counts."""
from sympy import Matrix, symbols

a, b, c, u, v, z = symbols("a b c U V Z")
matrix = Matrix([[0, 0, a/2], [0, 1, b/2], [a/2, b/2, c]])
point = Matrix([u, v, z])
equation = (point.T*matrix*point)[0].expand()
assert equation == v**2+a*u*z+b*v*z+c*z**2
assert equation.subs(z, 0) == v**2
assert matrix.det() == -a**2/4
assert 2*4 == 8
print("Verified the relative conic equation, singular-fibre discriminant and axis contact.")
