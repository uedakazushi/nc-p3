"""Exact linear algebra used by the marked-line and junction arguments."""
from sympy import Matrix, diag, symbols

u, v, r, s = symbols("u v r s")
cross = Matrix([u,v,0]).cross(Matrix([r,s,0]))
assert cross == Matrix([0,0,u*s-v*r])
a,b,c = symbols("a b c")
weights = diag(a,b,c)
assert weights.det() == a*b*c
assert [outside+2*k for k,outside in enumerate([4,2,0])] == [4,4,4]
print("PASS: marked exterior-product line, interpolated rank and mark bounds")
