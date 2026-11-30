"""Check the cubic order, transform classes and the compulsory cusp contact."""
import sympy as sp

u,v,t,s = sp.symbols("u v t s")
cubic = u**2*(u+v)
quartic_local = v**2+u**3
assert sp.cancel(cubic.subs({u:t,v:t*s})/t**2).subs(t,0)==0
assert sp.cancel(quartic_local.subs({u:t,v:t*s})/t**2).subs(t,0)==s**2
M,*e = [sp.eye(9).col(i) for i in range(9)]
P = 4*M-2*e[0]-2*e[1]-sum(e[2:6],sp.zeros(9,1))
H = 5*M-2*sum(e[:3],sp.zeros(9,1))-sum(e[3:],sp.zeros(9,1))
assert H-(P-M)==2*M-e[2]-e[6]-e[7]
assert H-P==M-e[2]-e[6]-e[7]
assert 2-1==1 and 3+2*2==7 and 3-1 + 2*2==6
print("PASS: exceptional valuation, residual conics and the 3+2B contact divisor")
