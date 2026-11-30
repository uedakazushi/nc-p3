"""Concurrent-ray bounds and the singular pencil coefficient identities."""
from math import comb
from sympy import Matrix, expand, symbols

for degree in (1,2):
    rays = 1 + (5-degree) + 4
    assert sum(min(rays,comb(i+2,2)) for i in range(4)) < 20
a,b,c,d,e,f,t = symbols("a b c d e f t")
m = Matrix([[a,b,c],[b,d,e],[c,e,f]])
fixed = Matrix([[0,1,0],[1,0,0],[0,0,0]])
pencil = expand((fixed+t*m).det())
assert pencil.coeff(t,1) == -f
assert pencil.coeff(t,2).subs(f,0) == 2*c*e
assert m.det().subs({e:0,f:0}) == -d*c**2
print("PASS: concurrent marked-ray budgets and classification of singular symmetric nets")
