"""Exact Pfaffian residual equations, the exceptional multiplicity and mark count."""
from random import Random
from sympy import Matrix, expand, symbols, zeros

def pf(M):
    if not M.rows:
        return 1
    return expand(sum((-1)**(j+1)*M[0,j]*pf(M.minor_submatrix(0,0).minor_submatrix(j-1,j-1))
                      for j in range(1,M.rows)))
u,v,w=symbols("u v w")
B=Matrix(6,4,lambda i,j: {0:u,1:v,2:w}.get(i-j,0))
rng=Random(1209)
A=Matrix(6,6,lambda i,j: rng.randrange(-7,8))
O=A-A.T
L=Matrix([[1,3,2,0,1,0],[0,1,-2,1,0,1]])
def blocks(M,Lc):
    return M.row_join(Lc.T).col_join((-Lc).row_join(zeros(2)))
S=B.T*O*B
F,G=pf(S),pf(blocks(S,L*B))
for f in (F,G):
    assert f!=0 and all(sum(exp)==4 for exp in f.as_poly(u,v,w).monoms())
x,y=symbols("x y")
J=Matrix([[0,1],[-1,0]])
M=Matrix.diag(J,x*J)
Lp=Matrix([[1,0,y,x],[0,1,x,y]])
assert pf(M)==x
assert expand(pf(blocks(M,Lp)).subs(x,0)) in (y*y,-y*y)
assert all(6+2*k+13-3*k>16 for k in (0,1,2))
assert 6+2+10-1>16
print("Both quartic Pfaffians, the order-two exceptional root and the length-six residual budget verified.")
