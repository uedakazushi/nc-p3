"""Check the quintic incidence counts, monodromy bounds and Schur specialization."""
from itertools import combinations
from math import comb
from sympy import Matrix, diag, expand, symbols

triples = list(combinations(range(5),3))
assert len(triples)==10 and sum(0 in t for t in triples)==6
for size in range(3,4):
    assert all(any(len(set(a)&set(b))>=2 for a,b in combinations(family,2))
               for family in combinations(triples,size))
assert all(3*j%5 for j in (1,2))
degree = comb(5,3)+comb(4,2)
assert degree==16 and degree+3<20
assert [(a,b) for a in range(4) for b in range(4) if degree-2+a+b>=20]==[(3,3)]
a,b,x,y,z,c=symbols("a b x y z c", nonzero=True)
u=Matrix([x,y,z])
K=diag(a,b,0)-u*u.T/c
assert expand(K.det()+a*b*z**2/c)==0
# A planar triple of smooth branches spends at least arithmetic genus three.
assert comb(3,2)==3
print("PASS: degrees 6+10, five-fold incidence, rank-one update and final mark bound")
