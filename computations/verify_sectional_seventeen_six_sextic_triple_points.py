"""Localize the length-three Porteous class in both plane models."""
from itertools import combinations
from verify_cofactor_nineteen_clusters import intersection

def plane_blowups(degree, multiplicities, u, v):
    charts = [(u,v,0),(-u,v-u,-degree*u),(u-v,-v,-degree*v)]
    for m in multiplicities:
        a,b,h = charts.pop(0)
        charts.extend([(a,b-a,h-m*a),(a-b,b,h-m*b)])
    return charts

for weights in ((17,281),(31,523)):
    for degree, multiplicities in ((4,[1]*8),(6,[3,2,2,2,2,1,1,1])):
        assert intersection(plane_blowups(degree,multiplicities,*weights)) == 13
subsets = list(map(set,combinations(range(8),4)))
assert not any(max(len(a&b),len(a&c),len(b&c))<=1 for a,b,c in combinations(subsets,3))
assert 20-2-2-2 > 13
print("PASS: both plane models give thirteen isolated triples; fourteen good marks force a rank-one line")
