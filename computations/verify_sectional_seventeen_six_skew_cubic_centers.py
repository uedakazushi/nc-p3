"""Enumerate the residual cubic pencil centers, including unseen base points."""
from itertools import product

weights=(3,2,2,2,2,1,1,1)
def profiles(doubles, singles):
    result=set()
    for chosen in product(range(doubles+2),repeat=8):
        outside_twos=doubles-chosen.count(2)
        outside_ones=singles-chosen.count(1)
        if min(outside_twos,outside_ones)<0 or sum(c*m for c,m in zip(chosen,weights))!=13:
            continue
        missing=5-sum(chosen[:5])
        if not any(2*i+j==missing for i in range(outside_twos+1) for j in range(outside_ones+1)):
            continue
        twos=tuple(m for m,c in zip(weights,chosen) if c==2)
        ones=tuple(m for m,c in zip(weights,chosen) if c==1)
        result.add((twos,ones,outside_ones))
    return result

assert profiles(0,9)=={((),(3,2,2,2,2,1,1),2)}
assert profiles(1,5)=={((1,),(3,2,2,2,2),0),((2,),(3,2,2,1,1),0),((3,),(2,2,2,1),1)}
print("PASS: all elliptic and rational common-center allocations, with the conic contact test")
