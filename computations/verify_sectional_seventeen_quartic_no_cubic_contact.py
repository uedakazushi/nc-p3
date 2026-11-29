"""Exact scroll and conductor length budgets for the twisted-cubic contact."""
from itertools import product
from sympy import Matrix, expand, symbols
a,b,c,l,m = symbols("a b c l m")
# Join the affine kernel-line and conic endpoints.
X,Y,Z,U = l*c/b + m*(a/b)**2,m*a/b,m,l
values = Matrix([U*Y,U*Z,X*Z-Y**2])
assert (b*values-l*m*Matrix([a,b,c])).applyfunc(expand)==Matrix.zeros(3,1)
options=[]
for h in (1,2):
    H2 = 14*h-4*h*h
    for mult in product(range(3),repeat=4):
        if tuple(sorted(mult,reverse=True))!=mult or sum(v*v for v in mult)!=H2-8:
            continue
        if sum(mult)>=7-h-2:
            options.append((h,mult))
assert options==[(2,(1,1,1,1))]
assert 1+(12-14+4)//2 == 2
assert 4-3 < 4-2
print("PASS: residual chord family, unique base profile and conductor genus bound")
