"""Verify the local inverse system after two blowups and the two vertical chains."""
import sympy as sp

u,v,t,a,d,c,alpha,beta,p,q,r=sp.symbols("u v t a d c alpha beta p q r")
B=beta+p*u+q*v
A=alpha+p*u*u+q*u*v+r*v*v+p*u+r*v
F3=u**2*(a*u+d*v)
F4=c*v**4+u*v**2*B+u**2*A
strict3=sp.cancel(F3.subs(u,v*v*t)/v**4)
strict4=sp.cancel(F4.subs(u,v*v*t)/v**4)
assert sp.expand(strict3-v*t*t*(a*v*t+d))==0
assert sp.expand(strict4.subs(v,0)-(c+beta*t+alpha*t*t))==0
assert sp.discriminant(c+beta*t+alpha*t*t,t)==beta**2-4*c*alpha
assert sp.cancel(strict3.subs(d,0)/v**2)==a*t**3
M,e1,e2,e3,e4,e5,e6=[sp.eye(7).col(i) for i in range(7)]
metric=sp.diag(1,*[-1]*6)
def pair(x,y):
    return (x.T*metric*y)[0]
f=M-e1
P=4*M-2*e1-2*e2-e3-e4-e5-e6
H=P+f+e6
E=e1-e2
R=2*M-e1-e2-e3-e4-e5-e6
for parent in (e2-e3-e6,e3-e6):
    assert [pair(x,parent) for x in (H,P,f,e6)]==[1,0,0,1]
assert pair(R-E,H)==1 and pair(R-E,f)==0
assert pair(E,e2-e3-e6)==1 and pair(E,e3-e6)==0
print("PASS: both blowup charts, split-sheet roots, contracted sheet neighbor and cusp intersection")
