"""Exact coefficient checks for finite_two_mark_single_root.tex, (4)--(7)."""
from sympy import Matrix, symbols, expand, diag

a,b,c,d,e,m,n = symbols("a b c d e m n")
p,q,v,w,P,Q,V,W = [Matrix(symbols(name+"1:3")) for name in "pqvwPQVW"]
V[1] = d*w[0]+e*w[1]
W = Matrix([b*v[1]+c*w[1],a*w[1]])

def brackets(p,q,v,w,m):
    # Columns in each of the three Lie directions, then form actual commutators.
    D = diag(1,0)
    t = Matrix([w[1],-w[0]])
    def pair(p,q,t):
        return [Matrix([[q[i],m*t[i]],[p[i],-q[i]]]) for i in (0,1)]
    X,Z = pair(p,q,t),pair(D*p+v,D*q+w,D*t)
    return [[x*z-z*x for z in Z] for x in X]

B,C = brackets(p,q,v,w,m),brackets(P,Q,V,W,n)
def entry(x,y,z,t):
    return expand(B[x-1][z-1][y-1,t-1]+C[y-1][t-1][x-1,z-1])
def zero(poly):
    assert expand(poly)==0, poly

trace=B[0][0]+B[1][1]
zero(trace[1,0]-2*(p.dot(w)-q.dot(v)))
zero(trace[0,0]+m*(w[0]*v[1]-w[1]*v[0]))
zero((entry(1,1,2,1)-entry(1,2,2,2))/2-m*w[1]*v[1]+2*n*W[1]*W[0])
zero((entry(1,1,1,2)-entry(2,1,2,2))/2-n*W[1]*V[1]+2*m*w[1]*w[0])
def restricted(*indices):
    return entry(*indices).subs(w[1],0)
for z in (1,2):
    for t in (1,2):
        zero(restricted(1,1,z,t))
zero(restricted(1,2,2,2))
zero(restricted(2,1,2,2))
zero(restricted(1,2,1,2)+n*b*d*w[0]*v[1])
zero(restricted(2,1,2,1)+m*w[0]*v[1])
zero(restricted(2,2,2,2)-(m+n*b*d)*w[0]*v[1])
zero(restricted(1,2,2,1)/2+q[0]*v[1]-n*b*v[1]*(Q[0]+b*v[1]))
zero(restricted(2,1,1,2)/2+Q[0]*d*w[0]-m*w[0]*(q[0]+w[0]))
r,s,u = symbols("r s u")
def coefficient(indices,variable):
    # The three scalars are coefficients on q2, the quotient coordinates
    # v',w' vanish on the radical, hence do not depend on q2.
    expr = entry(*indices).subs({P[0]:r*q[1],P[1]:s*q[1],Q[0]:u*q[1]})
    return expand(expr).coeff(q[1]).coeff(variable)
zero(coefficient((2,2,2,1),v[1])+2-n*b*r)
zero(coefficient((2,1,1,2),w[1])/2-a*r-m+e*u)  # e=0 by the diagonal equations
print("PASS: trace, mixed entries and two radical coefficients over Q.")
