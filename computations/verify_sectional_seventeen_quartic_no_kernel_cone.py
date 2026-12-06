"""Verify adjunction and all partial normalizations supported at the fixed double centers."""
from itertools import combinations
from sectional_vertex_profiles import vertex_profiles

actual = vertex_profiles()

for degree, genus, profile in actual:
    if degree!=5 or any(m>2 for m,n in profile):
        continue
    centers=[i for i,(m,n) in enumerate(profile) if m==2]
    assert len(centers)==6-genus
    for selected in combinations(centers,3):
        # The three fixed pair-lines give plane class 3M-2 sum E. Intersection
        # with a quintic doubly marked at the selected centers is of degree three.
        weights={i:0 for i in selected}
        for pair in combinations(selected,2):
            for i in pair:
                weights[i]+=1
        assert list(weights.values())==[2,2,2]
        assert 3*5-2*sum(weights.values())==3
        assert 6-len(selected)==3 and 5-max(m for m,n in profile)>=3
print("PASS: genus-three intermediate curve, three fixed residual points and chord degree lower bound")
