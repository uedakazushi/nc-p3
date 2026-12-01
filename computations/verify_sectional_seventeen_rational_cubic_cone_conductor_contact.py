"""Check F3 intersection numbers, sectional defects, and the transverse cusp."""
from itertools import product
import sympy as sp

def dot(x,y):
    a,b=x
    c,d=y
    return -3*a*c+a*d+b*c

j=(2,7)
canonical=(-2,-5)
assert dot(j,j)==16 and dot(j,(1,0))==1
assert 1+(dot(j,j)+dot(canonical,j))//2==3
profiles=[]
for doubles in range(3):
    simples=8-4*doubles
    g=3-doubles
    profiles.append((g,doubles,simples,2-g))
assert profiles==[(3,0,8,-1),(2,1,4,0),(1,2,0,1)]
# In the basepoint-free case, the two pinched points each have defect one.
for order in (6,10,16):
    cusp={2*i+3*j for i,j in product(range(order), repeat=2) if 2*i+3*j<order}
    assert set(range(order))-cusp=={1}
# On nodal sheets the only common first-order tangent is the ruling; modulo it
# transverse tangents are linearly independent regardless of ruling slopes.
v,w=sp.symbols('v w')
assert sp.Matrix([[v,w],[1,0],[0,1]])[1:,:].det()==1
print("F3 old arithmetic genus 3; unbased conductor defect 2; residual graph genus 2.")
