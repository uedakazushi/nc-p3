"""Verify the whole projective input pencil over Q, including algebraic parameters and infinity."""
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path
from random import Random
import json
import sympy as sp

root = Path(__file__).resolve().parents[1] / "research"
base = json.loads((root / "elliptic_four_sections_certificate.json").read_text())
cert = json.loads((root / "elliptic_input_pencil_certificate.json").read_text())
inputs = base["H"]+[cert["fifth"]]
generator = cert["generator"]  # coefficient of parameter^d, then symmetric entry and quadric
branch = cert["branch"]        # constant term first
p = 1009
pairs = list(combinations_with_replacement(range(4),2))
terms = list(combinations_with_replacement(range(5),2))
quartics = list(combinations_with_replacement(range(5),4))
def slot(i,j):
    return pairs.index(tuple(sorted((i,j))))
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def mon(x,y,deg):
    return [x**i*y**j for i in range(deg[0]+1) for j in range(deg[1]+1)]

def modular_kernel(rows,n):
    pivots={}
    for row in rows:
        v=[z%p for z in row]
        for i,b in sorted(pivots.items()):
            if v[i]:
                c=v[i]
                v=[(x-c*y)%p for x,y in zip(v,b)]
        if any(v):
            i=next(i for i,c in enumerate(v) if c)
            c=pow(v[i],-1,p)
            pivots[i]=[x*c%p for x in v]
    out=[]
    for j in range(n):
        if j in pivots:
            continue
        v=[int(i==j) for i in range(n)]
        for i,b in sorted(pivots.items(),reverse=True):
            v[i]=-dot(b,v)%p
        out.append(v)
    return out

def enlarged_equations():
    for a,b in product(range(-8,10),range(-6,7)):
        h=[dot(row,mon(a,b,(7,5))) for row in inputs]
        u,v=dot(base["U"],mon(a,b,(2,2))),dot(base["V"],mon(a,b,(3,1)))
        w=[-v,-v*b,u,u*a]
        q=[h[i]*h[j] for i,j in terms]
        for i in range(4):
            row=[0]*150
            for j in range(4):
                k=15*slot(i,j)
                row[k:k+15]=[w[j]*z for z in q]
            assert all(dot(row,c)==0 for c in generator)
            yield row

K=modular_kernel(enlarged_equations(),150)
assert len(K)==19
def derivative(block,i):
    return [block[15*k+terms.index(tuple(sorted((j,i))))]*(1+(j==i))
            for k,j in product(range(10),range(5))]
for d in range(7):
    first=derivative(generator[d],4) if d<6 else [0]*50
    second=derivative(generator[d-1],3) if d else [0]*50
    assert first==second
A=list(zip(*(derivative(row,4) for row in K)))
B=[[-v%p for v in row] for row in zip(*(derivative(row,3) for row in K))]
def determinant(square):
    a=[[x%p for x in row] for row in square]
    result=1
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:
            return 0
        if j!=i:
            a[j],a[i]=a[i],a[j]
            result=-result
        result=result*a[i][i]%p
        inv=pow(a[i][i],-1,p)
        for j in range(i+1,len(a)):
            c=a[j][i]*inv%p
            if c:
                a[j]=[(x-c*y)%p for x,y in zip(a[j],a[i])]
    return result
def matmul(a,b):
    return [[dot(row,col)%p for col in zip(*b)] for row in a]
def interpolation(values):
    coeff=[0]*len(values)
    prod=[1]
    for i,value in enumerate(values):
        scale=(value-sum(c*pow(i,j,p) for j,c in enumerate(coeff)))*pow(
            sum(c*pow(i,j,p) for j,c in enumerate(prod))%p,-1,p)%p
        for j,c in enumerate(prod):
            coeff[j]=(coeff[j]+scale*c)%p
        prod=[(a-i*b)%p for a,b in zip([0]+prod,prod+[0])]
    return polynomial(coeff)
t=sp.symbols("t")
def polynomial(c):
    return sp.Poly.from_list(list(reversed(c)),gens=t,modulus=p)
rng=Random(848)
def random_matrix(m,n):
    return [[rng.randrange(p) for _ in range(n)] for _ in range(m)]
def matrix_value(coeffs,s):
    out=[[0]*len(coeffs[0][0]) for _ in coeffs[0]]
    for a in reversed(coeffs):
        out=[[(z*s+w)%p for z,w in zip(r,v)] for r,v in zip(out,a)]
    return out
def certify_minors(coeffs,size):
    # Rectangular projections certify lower rank bounds by Cauchy--Binet.
    deg=(len(coeffs)-1)*size
    common=None
    for attempt in range(6):
        l=random_matrix(size,len(coeffs[0]))
        r=random_matrix(len(coeffs[0][0]),size)
        small=[matmul(matmul(l,c),r) for c in coeffs]
        f=interpolation([determinant(matrix_value(small,s)) for s in range(deg+1)])
        common=f if common is None else common.gcd(f)
        if common.degree()==0:
            break
    assert common.degree()==0
    assert len(coeffs[-1][0])-len(modular_kernel(coeffs[-1],len(coeffs[-1][0])))>=size
certify_minors([A,B],18)
g=polynomial([0])
for coeff in zip(*generator):
    g=g.gcd(polynomial(coeff))
assert g.degree()==0 and any(v%p for v in generator[-1])

# Compute every coefficient of the polynomial two-row minors over the integers.
slices=list(combinations_with_replacement(combinations(range(4),2),2))
powers=[[quartics.index(tuple(sorted(a+b))) for b in terms] for a in terms]
reduced=[[[0]*70 for _ in slices] for _ in range(7)]
for m,((i,j),(k,l)) in enumerate(slices):
    c=[[0]*11 for _ in quartics]
    for d,e in product(range(6),repeat=2):
        a,b=generator[d],generator[e]
        for h,w in product(range(15),repeat=2):
            c[powers[h][w]][d+e]+=(a[15*slot(i,k)+h]*b[15*slot(j,l)+w]
                                    -a[15*slot(i,l)+h]*b[15*slot(j,k)+w])
    for n,poly in enumerate(c):
        for k in range(6,-1,-1):
            quotient,remainder=divmod(poly[k+4],branch[4])
            assert remainder==0
            for j,v in enumerate(branch):
                poly[k+j]-=v*quotient
            reduced[k][m][n]=quotient%p
        assert not any(poly)
certify_minors(reduced,16)
assert polynomial(branch).gcd(polynomial(branch).diff()).degree()==0
print("PASS: entire projective pencil; unique primitive symmetric generator,"
      " four rank-one parameters, and quartic-minor rank at least sixteen everywhere else")
