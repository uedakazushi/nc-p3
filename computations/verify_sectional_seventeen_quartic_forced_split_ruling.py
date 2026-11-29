"""Test the linear symmetric-kernel equations for the explicit two-directrix family."""
from itertools import combinations_with_replacement, product
import sympy as sp

assert (5-1)//2 == 2 and 6-4 == 2

pairs = list(combinations_with_replacement(range(4),2))
conic1 = ((1,2,-1),(2,-1,3),(0,1,2),(-1,3,1))
conic2 = ((2,0,1),(-1,1,2),(3,-2,1),(1,1,-1))
line2 = ((1,0,1),(0,1,2),(1,1,3),(2,-1,0))
skew1 = ((1,2,1),(1,0,2),(0,0,0),(0,0,0))
skew2 = ((0,0,0),(0,0,0),(1,3,2),(2,-1,1))
prime = 1009

def column(basis,a,b):
    return [r*a*a+s*a*b+t*b*b for r,s,t in basis]

def check_sample(basis1,basis2,ranks):
    assert (sp.Matrix(basis1).rank(),sp.Matrix(basis2).rank())==ranks
    def chart(s,t):
        a,b,c=s*s+t*t,s*t,s*s+2*t*t
        return (a,b,c,column(basis1,a,b),column(basis2,c,b))

    # Polynomial gcd of the minors checks independence at every parameter,
    # including the two special parameters and both base fibers.
    z = sp.symbols("z")
    a,b,c,v,w=chart(z,1)
    minors = [sp.expand(v[i]*w[j]-v[j]*w[i]) for i,j in pairs if i<j]
    assert sp.gcd_list(minors)==1
    a,b,c,v,w=chart(1,0)
    assert any(v[i]*w[j]!=v[j]*w[i] for i,j in pairs)
    assert 2*1*3-1*1==5

    # Columns index independent entries of a symmetric four-by-four matrix N
    # and quadratic monomials in its four inputs. Each sample contributes NY=0.
    pivots = {}
    for s,u in product(range(1,19),range(1,6)):
        a,b,c,v,w=chart(s,1)
        y=[u*a,u*b,c,b]
        x=[(u*(s+1)*vi+(s+3)*wi)%prime for vi,wi in zip(v,w)]
        monomials=[x[i]*x[j]%prime for i,j in pairs]
        for r in range(4):
            row=[]
            for i,j in pairs:
                factor = y[j] if r==i else y[i] if r==j else 0
                row.extend((factor*m)%prime for m in monomials)
            for idx,entry in enumerate(row):
                if entry==0:
                    continue
                if idx not in pivots:
                    inv=pow(entry,-1,prime)
                    pivots[idx]=[v*inv%prime for v in row]
                    break
                pivot=pivots[idx]
                for k in range(idx,len(row)):
                    row[k]=(row[k]-entry*pivot[k])%prime
    assert len(pivots)==100

for sample in [(conic1,conic2,(3,3)),(conic1,line2,(3,2)),(skew1,skew2,(2,2))]:
    check_sample(*sample)
print("PASS: full rank 100 modulo 1009 in all three two-axis parameter strata")
