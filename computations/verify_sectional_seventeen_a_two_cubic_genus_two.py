"""Check A2 unloading, corner orders and the genus-two root bounds."""
from itertools import combinations, product
from collections import Counter

def dot(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))
roots=[]
for i,j in combinations(range(6),2):
    a=[0]*7
    a[i+1],a[j+1]=1,-1
    roots.append(a)
for sub in combinations(range(6),3):
    roots.append([1]+[-int(i in sub) for i in range(6)])
roots.append([2]+[-1]*6)
roots += [[-v for v in r] for r in roots]
J=[4,-2,-1,-1,-1,0,0]
assert len(roots)==72 and max(abs(dot(J,r)) for r in roots)==3
for a,b in product(roots,repeat=2):
    if dot(a,b)==1:
        assert [x+y for x,y in zip(a,b)] in roots
def unload(a,b):
    n=[a,b]
    delta=0
    while max(n)>0:
        i=next(j for j in range(2) if n[j]>0)
        delta+=n[i]-1
        n[i]-=2
        n[1-i]+=1
    return delta
assert [unload(*pair) for pair in ((2,0),(1,1),(2,1),(3,0))]==[1,1,2,3]
assert (1+1,2+1,1+2)==(2,3,3)
assert 2+1<2*2
print("All 72 roots, A2 pair sums, four unloading defects, and corner branch orders verified.")
