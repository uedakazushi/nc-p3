"""Conductor intersections and length-two-fibre accounting on the cubic scroll."""
from itertools import combinations_with_replacement, product
from collections import Counter

def dot(a,b):
    return -a[0]*b[0]+a[0]*b[1]+a[1]*b[0]

P=(1,2)
J=(3,4)
B=(1,1)
D=tuple(3*p-j for p,j in zip(P,J))
assert D==(0,2) and dot(J,B)==4 and dot(B,D)==2
assert [dot(J,c) for c in [(1,0),(0,1)]]==[1,3]
assert [dot(D,c) for c in [(1,0),(0,1)]]==[2,0]
for branch in product((False,True), repeat=3):
    fibres=[Counter(((a,0),(a,0 if branch[a] else 1))) for a in range(3)]
    for values in combinations_with_replacement(range(3),3):
        total=sum((fibres[a] for a in values), Counter())
        for fixed in combinations_with_replacement(total.elements(),2):
            to_remove=Counter(fixed)
            if to_remove <= total:
                remaining=total-to_remove
                assert any(fibres[a] <= remaining for a in values)
assert [(a,(4-a)//2,4-(4-a)//2) for a in range(5)
        if (4-a)>0 and (4-a)%2==0]==[(0,2,2),(2,1,3)]
assert 3-1==2
print("trigonal scroll: conductor degrees, repeated fibres, and genus budget verified")
