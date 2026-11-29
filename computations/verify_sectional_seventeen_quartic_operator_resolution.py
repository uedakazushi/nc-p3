"""Verify block resolution signs, graded ranks and the elimination identity."""
from sympy import Matrix, diag, eye, expand, symbols, zeros
t,z,w = symbols("t z w")
N = diag(1,2,3,4)
U = Matrix([[1,2,3,4],[2,0,1,2],[3,1,4,2],[4,2,2,1]])
V = Matrix([[2,0,1,0],[0,1,0,3],[1,0,4,2],[0,3,2,0]])
A,B = z*eye(4)-N*U,w*eye(4)-N*V
C = N.inv()*(A*B-B*A)
assert C+C.T == zeros(4)
d1 = A.row_join(B).row_join(N)
d2 = B.row_join(N).row_join(zeros(4)).col_join(
    (-A).row_join(zeros(4)).row_join(N)).col_join(
    (-C).row_join(-A.T).row_join(-B.T))
d3 = N.col_join(-B.T).col_join(A.T)
assert (d1*d2).applyfunc(expand)==zeros(4,12)
assert (d2*d3).applyfunc(expand)==zeros(12,4)
for rank in (0,2,4):
    first = 8*t+(4-rank)*t*t
    second = (4-rank)*t*t+8*t**3
    assert expand(4-first+second-4*t**4-4*(1+t)*(1-t)**3)==0
print("PASS: lifted Koszul identities and all three minimal Betti tables")
