"""Verify the marked-line budget and the rank-three plane update."""
import sympy as sp

assert 20-2-1-13 == 4 > 3
r,s,z,a,b,c=sp.symbols("r s z a b c")
u=sp.Matrix([z,a,b,c])
matrix = sp.diag(0,r*s,r*s,r*s)+u*u.T
assert sp.factor(matrix.det(method="berkowitz"))==(r*s)**3*z**2
print("PASS: four forced off-line marks and the two-line determinant with a fixed kernel")
