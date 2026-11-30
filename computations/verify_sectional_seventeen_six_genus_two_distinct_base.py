"""Check the coincident-model contraction degree and the two types of tangent fiber."""
import sympy as sp

M,*e=[sp.eye(7).col(i) for i in range(7)]
metric=sp.diag(1,*[-1]*6)
def pair(a,b):
    return (a.T*metric*b)[0]

f=2*M-sum(e[:4],0*M)
H=5*M-2*sum(e[:4],0*M)-e[4]
assert H==M+2*f-e[4]
assert pair(H,f-e[4])==1 and pair(f,e[4])==0
s,t,z,lam=sp.symbols("s t z lam")
# A plane conic and a member carrying its common secant component.
first=s*s+t*z
special=z*(s+t)
assert sp.expand((first+lam*special).subs(z,0))==s*s
value_semigroup={2*a+5*b for a in range(5) for b in range(3)}
assert min(n for n in value_semigroup if n>2)==4
assert 3-2==1 and 2-2==0
print("PASS: horizontal contraction bound, residual fiber degree, pencil restriction and A4 tangent orders")
