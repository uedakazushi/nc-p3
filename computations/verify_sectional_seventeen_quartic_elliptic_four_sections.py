"""Verify the characteristic-zero elliptic four-section certificate by integer identities and rank minors."""
import json
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path

import sympy as sp

data = json.loads((Path(__file__).resolve().parents[1] / "research" /
                   "elliptic_four_sections_certificate.json").read_text())
U, V, inputs, polar = (data[key] for key in ("U","V","H","N"))
pairs = list(combinations_with_replacement(range(4),2))
positions = {pair:i for i,pair in enumerate(pairs)}
prime = 1009

def dot(left,right):
    return sum(a*b for a,b in zip(left,right))

def monomials(x,y,degrees,derivative=(0,0)):
    i,j = derivative
    return [comb(a,i)*comb(b,j)*x**(a-i)*y**(b-j) if a>=i and b>=j else 0
            for a in range(degrees[0]+1) for b in range(degrees[1]+1)]

def rank_mod(rows, bound=None):
    pivots = {}
    for row in rows:
        # Clear denominators in the residue field; all certificate denominators are units.
        v = [int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for c in row]
        for i,basis in sorted(pivots.items()):
            if v[i]:
                a = v[i]
                v = [(c-a*b)%prime for c,b in zip(v,basis)]
        if not any(v):
            continue
        i = next(i for i,c in enumerate(v) if c)
        inverse = pow(v[i],-1,prime)
        pivots[i] = [(c*inverse)%prime for c in v]
        if bound is not None and len(pivots)==bound:
            break
    return len(pivots)

def index(i,j):
    return positions[tuple(sorted((i,j)))]

points = [tuple(map(Fraction,xy)) for xy in data["high"]+data["low"]]
assert len(set(points)) == len(points) == 8
x,y = sp.symbols("x y")
quartic = dot(U,monomials(x,y,(2,2)))
disc = sp.Poly(sp.discriminant(quartic,y),x)
assert disc.degree()==4 and disc.gcd(disc.diff()).degree()==0
curve = sp.Poly(dot(V,monomials(x,y,(3,1))),y)
assert sp.gcd(*curve.all_coeffs()) == 1 and curve.degree()==1
constraints = []
for j,(a,b) in enumerate(points):
    assert dot(U,monomials(a,b,(2,2))) == dot(V,monomials(a,b,(3,1))) == 0
    multiplicity = 3 if j<6 else 2
    for di in range(multiplicity):
        for dj in range(multiplicity-di):
            row = monomials(a,b,(7,5),(di,dj))
            assert all(dot(h,row)==0 for h in inputs)
            constraints.append(row)
    if j<6:
        assert sum(v==0 for v in (a-b,a*b-1,(a-6)*b+a))==2
assert rank_mod(constraints)==42 and rank_mod(inputs)==4
assert rank_mod(polar)==10

# Degree (17,12): the complete rectangular grid certifies every polynomial identity over Q.
def symmetry_rows():
    for a,b in product(range(-8,10),range(-6,7)):
        h = [dot(row,monomials(a,b,(7,5))) for row in inputs]
        u,v = dot(U,monomials(a,b,(2,2))),dot(V,monomials(a,b,(3,1)))
        kernels = [-v,-v*b,u,u*a]
        quadrics = [h[i]*h[j] for i,j in pairs]
        for i in range(4):
            row=[0]*100
            for j in range(4):
                offset = 10*index(i,j)
                row[offset:offset+10] = [kernels[j]*c for c in quadrics]
            yield row

solution = sum(polar,[])
assert all(dot(row,solution)==0 for row in symmetry_rows())
assert rank_mod(symmetry_rows(),99)==99
ambient = [3,9,7,4]
values = [dot(r,[ambient[i]*ambient[j] for i,j in pairs]) for r in polar]
assert rank_mod([[values[index(i,j)] for j in range(4)] for i in range(4)])==4

degree_four = list(combinations_with_replacement(range(4),4))
columns = {m:i for i,m in enumerate(degree_four)}
products = [[columns[tuple(sorted(q+r))] for r in pairs] for q in pairs]
minors = []
for (i,j),(k,l) in combinations_with_replacement(combinations(range(4),2),2):
    row = [0]*len(columns)
    for a,b in product(range(10),repeat=2):
        row[products[a][b]] += (polar[index(i,k)][a]*polar[index(j,l)][b]
                                -polar[index(i,l)][a]*polar[index(j,k)][b])
    minors.append(row)
assert rank_mod(minors)==20
print("PASS: rational eight centers, unique symmetric solution, ten independent polar entries,"
      " nonzero determinant, twenty independent quartic minors versus the fifteen-mark bound")
