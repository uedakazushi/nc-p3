"""Verify the residual trace (including repeated roots), scroll degrees, and equality cases."""
from itertools import product
from sympy import Matrix, Poly, expand, symbols
t,u,s=symbols("t u s")
for roots in ((0,0,0,0),(0,0,1,2),(-1,0,1,3)):
    p=Poly(1,t)
    for a in roots:
        p*=Poly(t-a,t)
    for a in set(roots):
        residual=p.exquo(Poly(t-a,t))
        cols=[]
        for j in range(4):
            rem=(residual*Poly(t**j,t)).rem(p)
            cols.append(Matrix([rem.nth(i) for i in range(4)]))
        assert Matrix.hstack(*cols).trace()==p.diff().eval(a)
for delta in range(5):
    for h,j,k in product(range(5),repeat=3):
        if 0<=k<=min(2,j) and j<=h<=delta:
            bound=8-delta-j+3*k+h-j
            assert bound<=10
            if bound==10:
                assert h==delta and j==k==2
assert 3*3>7
# Residual-root involution for a monic quadratic, valid on its nonreduced root scheme.
p=t*t+s*t+u
assert expand(p.subs(t,-s-t)-p)==0
print("Residual quartic trace, scroll budgets, unique saturation and double-root involution verified.")
