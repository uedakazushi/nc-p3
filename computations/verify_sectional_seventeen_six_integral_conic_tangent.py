"""Check the defect, contact and length budgets and the double-plane linear term."""
import sympy as sp

assert [(g,m) for g in (2,3) for m in range(5-g)
        if 7 <= 4+2*m] == [(2,2)]
assert [(k,d,s) for k in (2,4) for s in range(8) for d in range(7)
        if 7==s+k and 6==s+d and d!=1] == [(4,3,3)]
semigroup = {2*i+5*j for i in range(4) for j in range(2)}
assert min(v for v in semigroup if v>2) == 4
u,v,z,a,b,c = sp.symbols("u v z a b c")
quadratic = v**2+a*u*v+c*u**2
assert sp.expand(quadratic.subs(c,a**2/4)-(v+a*u/2)**2)==0
print("PASS: glued and separated budgets, A4 valuations and double-plane polar")
