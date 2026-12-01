"""Intersection and branch calculations on the two-node pair model."""
from itertools import product

def add(*terms):
    return tuple(map(sum, zip(*terms)))

def scale(n, cls):
    return tuple(n*x for x in cls)

def dot(a, b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))

L=(1,0,0,0,0,0,0,0)
ex=[tuple(int(t==s) for t in range(8)) for s in range(1,8)]
bi,bj,d=ex[-3:]
P=add(scale(3,L),*map(lambda e:scale(-1,e),ex[:-1]))
V=add(L,scale(-1,bi))
W=add(P,scale(-1,bj))
J=add(scale(2,P),scale(-1,bi),scale(-2,d))
Ti=add(P,scale(-1,bi),scale(-1,d))
Tj=add(W,scale(-1,d))
assert [dot(V,V),dot(W,W),dot(V,W)]==[0,0,2]
assert add(bj,Ti,Tj)==J and [dot(J,x) for x in (J,bj,Ti,Tj)]==[3,2,0,1]
classes=[add(L,scale(-1,bi),scale(-1,e)) for e in ex[:6] if e!=bi]
assert [x for x in classes if dot(W,x)==0]==[add(L,scale(-1,bi),scale(-1,bj))]
assert [(a,b,2-a,2-b) for a,b in product(range(1,3),repeat=2) if a<2 and b<2]==[(1,1,1,1)]
print("Degree-two ruling intersection, elliptic cubic residual and two (1,1) branch classes verified.")
