"""Enumerate the stationary conic's proper and infinitely near multiplicity profiles."""
from itertools import product
weights = (3,2,2,2,2,1,1,1)
expected = {1:{(3,1,1),(2,2,1)},2:{(3,2,2,2,1,1)},3:{(3,)}}
for degree in range(1,4):
    profiles=set()
    for r in product(range(3 if degree==3 else 2),repeat=8):
        if sum(r)!=3*degree or sum(x*x for x in r)!=degree*degree+2:
            continue
        if sum(w*x for w,x in zip(weights,r))!=6*degree-1:
            continue
        target=2 if degree==3 else 1
        if degree==3:
            assert sorted(r)==[1]*7+[2]
        profiles.add(tuple(w for w,x in zip(weights,r) if x==target))
    assert profiles==expected[degree]
print("PASS: all three plane images and allowed input weights for their centers")
