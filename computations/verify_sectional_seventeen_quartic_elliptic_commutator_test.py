"""Check the six-input multiplication ranks over F_1009 and the full-rank alternating commutator."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb
from pathlib import Path
import json

P = 1009
folder = Path(__file__).resolve().parents[1] / "research"
data = json.loads((folder / "elliptic_four_sections_certificate.json").read_text())
pencil = json.loads((folder / "elliptic_input_pencil_certificate.json").read_text())
sixth = [0,0,0,-612,2628,0,0,0,1656,-7644,-480,-2628,0,-901,5375,1369,9505,1092,-143,-385,-1682,-7150,-3899,-1861,26,780,334,3542,1884,874,13,-61,-686,-94,-959,-109,0,-49,71,49,145,0,0,0,36,-36,0,0]
sections = data["H"] + [pencil["fifth"], sixth]
pairs = list(combinations_with_replacement(range(6),2))

def mono(x,y,degree,order=(0,0)):
    i,j=order
    return [comb(a,i)*comb(b,j)*x**(a-i)*y**(b-j) if a>=i and b>=j else 0
            for a in range(degree[0]+1) for b in range(degree[1]+1)]

def dot(v,w):
    return sum(a*b for a,b in zip(v,w))

def reduced(rows):
    m=[[v.numerator*pow(int(v.denominator),-1,P)%P for v in row] for row in rows]
    pivots=[]
    for j in range(len(m[0])):
        k=len(pivots)
        i=next((i for i in range(k,len(m)) if m[i][j]),None)
        if i is None:
            continue
        m[k],m[i]=m[i],m[k]
        inv=pow(m[k][j],-1,P)
        m[k]=[c*inv%P for c in m[k]]
        for i,row in enumerate(m):
            if i!=k and row[j]:
                a=row[j]
                m[i]=[(x-a*y)%P for x,y in zip(row,m[k])]
        pivots.append(j)
    return m,pivots

def rank(rows):
    return len(reduced(rows)[1])

conditions=[]
for name,m in (("high",3),("low",2)):
    for pt in data[name]:
        x,y=map(Fraction,pt)
        for i in range(m):
            for j in range(m-i):
                assert dot(sixth,mono(x,y,(7,5),(i,j)))==0
        for i in range(2*m+1):
            for j in range(2*m+1-i):
                conditions.append(mono(x,y,(17,12),(i,j)))
assert rank(conditions)==198 and rank(sections)==6
linear,quadratic=[],[]
for x,y in product(range(-8,10),range(-6,7)):
    h=[dot(s,mono(x,y,(7,5)))%P for s in sections]
    u=dot(data["U"],mono(x,y,(2,2)))
    v=dot(data["V"],mono(x,y,(3,1)))
    w=[-v,-v*y,u,u*x]
    linear.append([a*b%P for a in h for b in w])
    quadratic.append([h[i]*h[j]*b%P for i,j in pairs for b in w])
mat,pivots=reduced(linear)
assert pivots==list(range(16)) and rank(quadratic)==36
relations=[]
for j in range(16,24):
    row=[0]*24
    row[j]=1
    for i in range(16):
        row[i]=-mat[i][j]%P
    relations.append(row)
products=[]
for i,r in product(range(6),relations):
    row=[0]*84
    for j,k in product(range(6),range(4)):
        row[4*pairs.index(tuple(sorted((i,j))))+k]+=r[4*j+k]
    products.append(row)
assert rank(products)==48
print("PASS: independent sixth section, 198 jets, product ranks 16 and 36, all 48 linear multiples independent")
