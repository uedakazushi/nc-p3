"""Verify the transverse determinant, the center equations, and lift invariance."""
from sympy import Matrix, expand, symbols, zeros

def axial(L, K):
    skew = L.T*K-K.T*L
    return Matrix([skew[1,2],skew[2,0],skew[0,1]])

T = Matrix([[1,0,0],[0,1,0]])
L = Matrix(2,3,symbols("l:6"))
K = Matrix(2,3,symbols("k:6"))
A = axial(L,T)
assert A == Matrix([-L[1,2], L[0,2], L[1,0]-L[0,1]])
m = symbols("m")
assert (A.cross(axial(L,K+m*T))-A.cross(axial(L,K))).applyfunc(expand)==zeros(3,1)
w = Matrix(symbols("w:2"))
n = Matrix(symbols("n:3"))
D = w*n.T
rows = n.T.col_join(w.T*T).col_join(w.T*K)
assert (axial(D,T).cross(axial(D,K))-rows.det()*n).applyfunc(expand)==zeros(3,1)
print("PASS: center point, five transverse determinants, and lift independence")
