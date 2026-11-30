"""Verify conic center weights and the tangent divisor on the six-point surface."""
from itertools import combinations

def dot(a, b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))

M = (1,0,0,0,0,0,0)
P = (4,2,2,1,1,1,1)
H = (5,2,2,2,1,1,1)
A = (1,1,1,0,0,0,0)
D = (2,1,1,1,1,1,1)
assert dot(P,D) == dot(A,D) == 0
assert dot(D,D) == -2 and dot(H,D) == dot(H,A) == 1
assert tuple(a+b for a,b in zip(A,D)) == tuple(p-m for p,m in zip(P,M))
for i in (1,2):
    ray = tuple(int(j in (0,i,3)) for j in range(7))
    assert dot(D,ray) == 0
for i in (1,2):
    for pair in combinations(range(3,7),2):
        line = tuple(int(j in (0,i,*pair)) for j in range(7))
        assert dot(P,line) == 0 and dot(H,line) == 1-int(3 in pair)
print("PASS: nodal reducible tangent weights, smooth component, late-center intersections")
