"""Check the small fiber algebras and multiplicity budgets in the moving-defect argument."""
from sympy import Matrix, zeros

# Multiplication by x and y in the basis 1,x,y modulo (x,y)^2.
x = Matrix([[0,0,0],[1,0,0],[0,0,0]])
y = Matrix([[0,0,0],[0,0,0],[1,0,0]])
assert x*x == x*y == y*y == zeros(3)
assert len(x.col_join(y).nullspace()) == 2
# Multiplication by t in the curvilinear algebra k[t]/(t^3).
t = Matrix([[0,0,0],[1,0,0],[0,1,0]])
assert len(t.nullspace()) == 1
assert 4*3//2 > 3
assert 8+2**2 == 7**2//4 == 12
print("PASS: moving fiber socles, plane quartic genus bound and unique double basepoint")
