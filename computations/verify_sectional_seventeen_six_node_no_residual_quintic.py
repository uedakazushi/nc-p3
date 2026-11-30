"""Test the dual-number/point residual pair and the nodal cotangent alternative."""
from sympy import Matrix, symbols
a,b,c,d=symbols("a b c d",nonzero=True)
# Basis 1,epsilon on the double point and 1 on the separate point.
pair = Matrix([[a,b,0],[b,0,0],[0,0,c]])
nil = Matrix([[0,0,0],[1,0,0],[0,0,0]])
proj = Matrix.diag(0,0,1)
p,y = Matrix([1,0,0]), Matrix([0,0,1])
assert pair*nil == nil.T*pair and pair*proj == proj.T*pair
assert nil.T.columnspace() == [p]
dual = pair.inv()
assert (p.T*dual*p)[0] == (p.T*dual*y)[0] == 0
assert Matrix([[1,1],[a,d]]).det() == d-a
print("PASS: node tangent independence and isotropic/orthogonal evaluations for length three")
