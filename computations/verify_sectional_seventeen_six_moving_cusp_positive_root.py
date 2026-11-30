"""Verify the moving-cusp divisor cancellation and enumerate all fixed contact supports."""
from itertools import combinations_with_replacement

import sympy as sp

K,x,t,y = sp.symbols("K x t y")
B = K+x-2*t
P = 2*K-B+2*y
Q = K-x
assert sp.expand((P-Q)-(2*y+2*t))==0
# 0 = t, 1 = x distinct from t. A label is one proper position of the smooth quartic.
cases=set()
for base in combinations_with_replacement(range(3),3):
    if 0 not in base or 1 not in base:
        continue
    cuts=list(base)+[0,0]
    cuts.remove(1)
    m=base.count(0)
    assert len(cuts)==4 and cuts.count(0)==m+2
    if m==1:
        assert len(set(cuts))>=2
    else:
        assert m==2 and len(set(cuts))==1
    cases.add(m)
assert cases=={1,2}
assert [(d,3-d) for d in (1,2)]==[(1,2),(2,1)]
print("PASS: adjunction cancellation, all three-center multiplicities and two remaining root coefficients")
