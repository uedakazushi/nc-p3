"""Check finite fiber dimensions and subalgebra tests in split and local fibers."""
from sympy import Matrix, diag
for rank in (1,2):
    specialized = diag(*([1]*rank + [0]*(4-rank)))
    assert len(specialized.nullspace()) == 4-rank
# Columns are 1, b, b^2 in k^3 and in k[t]/t^3, respectively.
def dimension(columns):
    return Matrix.hstack(*(Matrix(c) for c in columns)).rank()
for b, expected in [([0,1,2],3),([0,0,1],2),([1,1,1],1)]:
    assert dimension([[1,1,1],b,[v*v for v in b]]) == expected
for b, expected in [([0,1,0],3),([0,0,1],2)]:
    c,u,v = b
    assert dimension([[1,0,0],b,[c*c,2*c*u,u*u+2*c*v]]) == expected
print("PASS: cokernel dimensions and generated subalgebras of length-three fibers")
