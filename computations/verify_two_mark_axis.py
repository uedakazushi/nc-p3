"""Polynomial identities used for the extension of a two-mark axis (SymPy)."""
import sympy as s

def column(name):
    return s.Matrix(s.symbols(name + "0:2"))

def matrix(name):
    return s.Matrix(2, 2, s.symbols(name + "0:4"))

def symmetric(name):
    a,b,c = s.symbols(name + "0:3")
    return s.Matrix([[a,b],[b,c]])

def check(expr):
    assert s.expand(expr) == 0

def bracket(left,right):
    return left*right-right*left

A,B = symmetric("a"),symmetric("b")
C,g,j,m,W = map(matrix,("c","g","j","m","w"))
J = s.Matrix([[0,1],[-1,0]])
x,y,z,t,alpha,beta,gamma = map(column,("x","y","z","t","al","be","ga"))
def dot(a,b):
    return (a.T*b)[0]

# q at 0,1,2. For 0 and 2 take y=t.
def block(U):
    return s.diag(0,U)

def triple(row,col,U):
    return s.Matrix.vstack(s.Matrix.hstack(s.zeros(1),row.T),
                           s.Matrix.hstack(col,U))

X,Z = dot(x,alpha)*J,dot(z,beta)*J
f = matrix("f")
G = triple(g.T*x,g.T*x,X)
F = triple(f.T*z,f.T*z,Z)
Q = triple(j.T*t,m*t,W)
P = triple(j.T*t,m*t,-W)
q = s.Matrix([1,0,0])
xx,zz,tt = [s.Matrix.vstack(s.zeros(1,1),v) for v in [x,z,t]]
check(dot(tt,bracket(block(A),F)*tt)+dot(q,bracket(Q,P)*zz)
      -2*dot(t,A*J*t*dot(z,beta)-j*W*z))
check(dot(q,bracket(G,F)*tt)+dot(xx,bracket(block(C),P)*zz)
      -dot(x,(-bracket(C,W)+g*J*t*beta.T-alpha*(J*t).T*f.T)*z))
check(dot(tt,bracket(G,block(B))*tt)+dot(xx,bracket(Q,P)*q)
      -2*dot(x,W*m*t-alpha*dot(J*t,B*t)))

# The linear equations in (6), followed by the two-dimensional identity.
u,v,b,a = map(column,("u","v","bb","aa"))
eq = A*t*v.T+t*b.T-u*t.T*B-a*t.T
L = s.Matrix.vstack(*(eq.diff(r).reshape(4,1) for r in t)).jacobian([*u,*v,*b,*a])
check(L.det(method="domain-ge")-bracket(A,B)[0,1]**2)
D = A*t*v.T-t*v.T*A.adjugate()
check(D[0,1]-D[1,0])

# Equal opposite normal arguments, including both fixed parts.
U,W,H,K = map(symmetric,("uu","ww","hh","kk"))
G = triple(g.T*x,g.T*x,H+U+X)
F = triple(g.T*x,g.T*x,H-U+X)
Y = dot(t,gamma)*J
Q = triple(j.T*t,m*t,K+W+Y)
P = triple(j.T*t,m*t,K-W+Y)
check(dot(tt,bracket(G,F)*tt)+dot(xx,bracket(Q,P)*xx)
      -2*(dot(x,alpha)*dot(t,bracket(U,J)*t)+dot(t,gamma)*dot(x,bracket(W,J)*x)))
print("PASS: commutator contractions (4), determinant (6), symmetry of D, cross terms (9).")
