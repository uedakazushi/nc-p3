"""Certify the section-product bundle and the simple base divisor of the linear syzygies."""
import json
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import sympy as sp

folder = Path(__file__).resolve().parents[1] / "research"
data = json.loads((folder/"elliptic_four_sections_certificate.json").read_text())
pencil = json.loads((folder/"elliptic_input_pencil_certificate.json").read_text())
sections = data["H"]+[pencil["fifth"]]
p=1009
def mono(x,y,degree,order=(0,0)):
    i,j=order
    return [comb(a,i)*comb(b,j)*x**(a-i)*y**(b-j) if a>=i and b>=j else 0
            for a in range(degree[0]+1) for b in range(degree[1]+1)]
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))
def independent_indices(rows):
    basis={}
    chosen=[]
    for j,row in enumerate(rows):
        v=[int(s.numerator)*pow(int(s.denominator),-1,p)%p for s in row]
        for k,b in sorted(basis.items()):
            a=v[k]
            if a:
                v=[(c-a*d)%p for c,d in zip(v,b)]
        if any(v):
            k=next(i for i,c in enumerate(v) if c)
            inv=pow(v[k],-1,p)
            basis[k]=[inv*x%p for x in v]
            chosen.append(j)
    return chosen
rows=[]
for index,pt in enumerate(data["high"]+data["low"]):
    x,y=map(Fraction,pt)
    m=3 if index<6 else 2
    for i in range(m+1):
        for j in range(m+1-i):
            if i+j<m:
                assert dot(pencil["fifth"],mono(x,y,(7,5),(i,j)))==0
            rows.append(mono(x,y,(10,7),(i,j)))
assert len(independent_indices(rows))==72
assert len(independent_indices(sections))==5
ev=[]
for x,y in product(range(-6,7),repeat=2):
    u,v=dot(data["U"],mono(x,y,(2,2))),dot(data["V"],mono(x,y,(3,1)))
    h=[dot(r,mono(x,y,(7,5))) for r in sections]
    ev.append([c*k for c in h for k in [-v,-v*y,u,u*x]])
ids=independent_indices([r[:16] for r in ev])
assert len(ids)==len(independent_indices(ev))==16
t=sp.symbols("t")
values=[]
for k in range(5):
    M=[ev[i][:12]+[a+k*b for a,b in zip(ev[i][12:16],ev[i][16:])] for i in ids]
    values.append(sp.Matrix(M).det(method="domain-ge"))
pol=sp.Poly(sp.interpolate(list(enumerate(values)),t),t)
branch=sp.Poly.from_list(list(reversed(pencil["branch"])),gens=t)
assert pol.degree()==4 and pol.monic()==branch.monic()
assert branch.gcd(branch.diff()).degree()==0
print("PASS: rank 72 of product interpolation, sixteen product coordinates and the four simple linear-syzygy parameters")
