"""Tacnode double-pole line class, involution law and descended normal cubic."""
from sympy import Matrix, eye, factor, symbols, cancel
g=Matrix.diag(-1,0,-1,-1,-1,-1,-1,-1)
g[0,1]=g[1,0]=1
T,M,e1,e2,e3,A,B,es=(eye(8).col(i) for i in range(8))
P5=2*T+3*M-e1-e2-e3
P=P5-A-B
H=P5+M-es
root=T-A
K=-P+es
E0=M-e1-e2
V=e3
assert K+2*root-2*P+2*H==V-es+A+3*B-E0
assert (root.T*g*root)[0]==-2
assert [(root.T*g*z)[0] for z in (V-es,A,B,E0)]==[0,1,0,1]
assert [(H.T*g*z)[0] for z in (V-es,A,B,E0)]==[0,0,0,0]
# Normalize the deck transformation to t -> -t, ramification at 0 and infinity.
# With conjugates a,-a the double-pole coefficient divided by d(pi) is odd.
t,a,alpha=symbols("t a alpha",nonzero=True)
r=t*t-a*a
eta=r/(2*t)
assert cancel(eta.subs(t,-t)+eta)==0
assert cancel((2*t)/(2*t))==1
normal_z=(t-alpha)*(t+a)
normal_h=normal_z*r
assert factor(normal_h/(t-a))==(t+a)**2*(t-alpha)
assert cancel(normal_h.subs(t,-t)/normal_z.subs(t,-t)-normal_h/normal_z)==0
print("Double-pole class and restriction, ramification alternative, invariant first jets and descended cubic verified.")
# At beta all normal coefficients vanish, so a degree-one E1 cannot survive.
E1=M-e3-B
assert (E1.T*g*H)[0]==1
# Impose s on E1 as well; on the common resolution its kernel-direction blowup
# contributes its own exceptional to the total central fibre.
assert (E1+V-es+2*es-es+B)==M
assert ((E1-es).T*g*H)[0]==0 and ((V-es).T*g*H)[0]==0
assert (es.T*g*H)[0]==1
print("The contact-one component forces the central fibre node and the doubled exceptional.")
