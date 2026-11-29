"""Verify the complete-input quadric intersection and the line plus four rank-two points."""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction
from random import Random
import sympy as sp

from verify_sectional_seventeen_quartic_elliptic_commutator_test import (
    P, data, sections, pairs, mono, dot, rank, reduced, relations)

def nullspace(rows):
    matrix,pivots=reduced(rows)
    kernel=[]
    for j in range(len(matrix[0])):
        if j in pivots:
            continue
        vector=[0]*len(matrix[0])
        vector[j]=1
        for i,k in enumerate(pivots):
            vector[k]=-matrix[i][j]%P
        kernel.append(vector)
    return kernel

def jet_rows():
    for group,m in (("high",5),("low",3)):
        for pt in data[group]:
            a,b=map(Fraction,pt)
            for i in range(m):
                for j in range(m-i):
                    yield mono(a,b,(12,8),(i,j))
assert rank(list(jet_rows()))==102
section_values=[]
for a,b in product(range(-7,8),range(-5,6)):
    h=[dot(s,mono(a,b,(7,5)))%P for s in sections]
    section_values.append([h[i]*h[j]%P for i,j in pairs])
quadrics=nullspace(section_values)
assert len(quadrics)==3
# Ternary restriction to a fixed plane in P5. The restricted ideal fills degree four.
rng=Random(851)
plane=[[rng.randrange(P) for _ in range(3)] for _ in sections]
ternary=list(combinations_with_replacement(range(3),2))
deg4=list(combinations_with_replacement(range(3),4))
coeffs=[]
for quad in quadrics:
    form=[0]*6
    for (i,j),c in zip(pairs,quad):
        for a,b in product(range(3),repeat=2):
            form[ternary.index(tuple(sorted((a,b))))]+=c*plane[i][a]*plane[j][b]
    for mon in ternary:
        row=[0]*15
        for coef,term in zip(form,ternary):
            row[deg4.index(tuple(sorted(mon+term)))]+=coef
        coeffs.append(row)
assert rank(coeffs)==15

def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))
evaluations=[]
for _ in range(80):
    point=[rng.randrange(P) for _ in range(6)]
    arr=[[dot(point,r[k::4])%P for k in range(4)] for r in relations]
    cols=[]
    for js in combinations(range(4),3):
        small=[[r[j] for j in js] for r in arr]
        cols.extend(det3(*rows)%P for rows in combinations(small,3))
    evaluations.append(cols)
assert rank(evaluations)==48

# Compute the span of the six complete sections restricted to the smooth (2,2) curve
# in characteristic zero, and the four contracted values from their section graphs.
a,b=sp.symbols("a b")
U=sp.groebner([dot(data["U"],mono(a,b,(2,2)))],a,b,domain=sp.QQ)
remainders=[sp.Poly(U.reduce(dot(h,mono(a,b,(7,5))))[1],a,b) for h in sections]
line=sp.Matrix([[r.coeff_monomial(m) for r in remainders]
                for m in set(m for r in remainders for m in r.monoms())]).rowspace()
assert len(line)==2
v0,v1=[dot(data["V"],mono(4,k,(3,1))) for k in (0,1)]
points=[[dot(h,mono(4,y,(7,5))) for h in sections]
        for y in (4,Fraction(1,4),2,Fraction(-v0,v1-v0))]
assert sp.Matrix([list(r) for r in line]+points).rank()==6
print("PASS: net of three quadrics with proper intersection, 48 cubic minors, independent line and four points")
