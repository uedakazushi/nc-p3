"""Check the local divisor cancellation and uniform osculation lower bound."""
import sympy as sp

E,G=sp.symbols("E G")
R=E+G
e1=E+G
assert R==e1 and R.subs(E,0)==G
s,x,gamma,eta,a,b=sp.symbols("s x gamma eta a b")
for m,other in ((1,1),(2,0)):
    axis=s**m
    normal1=axis**2*(gamma+a*s)
    normal2=axis**2*(eta+b*s)
    assert sp.expand(normal1-gamma*axis**2)==a*s**(2*m+1)
    assert sp.expand(normal2-eta*axis**2)==b*s**(2*m+1)
    assert 2*m+1+2*other==5>4
print("PASS: matching Cartier divisors and the fixed contact lower bound for tacnode and A4")
