"""All mutually orthogonal high-contact roots for a genus-two nodal cubic."""
from collections import Counter
from itertools import combinations


def pair(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


J=(4,2,1,1,1,0,0)
P=(3,1,1,1,1,1,1)
positive=[(0,*[int(k==i)-int(k==j) for k in range(6)]) for i,j in combinations(range(6),2)]
positive += [(1,*[int(k in t) for k in range(6)]) for t in combinations(range(6),3)]
positive += [(2,1,1,1,1,1,1)]
roots=positive+[tuple(-x for x in r) for r in positive]
assert len(set(roots))==72
assert all(pair(r,r)==-2 and pair(P,r)==0 for r in roots)
high=[r for r in roots if pair(J,r)>=2]
counts=[]
for n in range(1,5):
    counts.append(Counter(tuple(sorted(pair(J,r) for r in t)) for t in combinations(high,n)
                          if all(pair(r,s)==0 for r,s in combinations(t,2))))
assert counts==[{(2,):9,(3,):4},{(2,2):20,(2,3):8},{(2,2,2):12},{}]
assert [j for j in (2,3) if j==2*(j-1)]==[2]
assert 2*2<pair(J,J)==9
print("All 72 roots, orthogonal contact tuples and Gorenstein conductor counts verified.")
M=(1,1,0,0,0,0,0)
lines=[(0,*[-int(i==j) for j in range(6)]) for i in range(6)]
lines += [(1,*[int(i in ij) for i in range(6)]) for ij in combinations(range(6),2)]
lines += [(2,*[int(i!=j) for j in range(6)]) for i in range(6)]
assert [l for l in lines if pair(J,l)==5] == [tuple(x-y for x,y in zip(P,M))]
extra=set()
for a,b in combinations(high,2):
    if pair(a,b):
        continue
    for e in roots:
        if pair(e,a) or pair(e,b) or pair(M,e)!=1 or pair(J,e)<0:
            continue
        extra.add((tuple(sorted((pair(J,z),pair(M,z)) for z in (a,b))),pair(J,e)))
assert extra=={(((2,0),(2,1)),2)}
assert 3*pair(P,M)-2*pair(J,M)==2
print("Verified the unique canonical conic pencil and all horizontal exceptional-root possibilities.")
