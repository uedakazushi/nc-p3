"""Verify the finite support and deficit steps in the three-profile reduction."""
from itertools import product
from sectional_vertex_profiles import vertex_profiles

actual = vertex_profiles()

def masks(profile,m,n):
    for mask in product((0,1), repeat=len(profile)):
        marked=[pair for pair,selected in zip(profile,mask) if selected]
        if sum(a for a,b in marked)==m and sum(b for a,b in marked)==n:
            yield mask

forbidden = ((1,1),(1,1),(1,1),(1,2),(2,1),(3,2))
assert (5,2,forbidden) in actual
for c in masks(forbidden,9,8):
    for b in masks(forbidden,4,4):
        if all(c[i] and b[i] for i,(_,n) in enumerate(forbidden) if n==2):
            assert sum(c[i]+b[i] for i,(m,n) in enumerate(forbidden) if m==1)==5
triple = ((0,1),(1,0))+((1,1),)*7+((3,2),)
assert (5,3,triple) in actual
# With h=1 a branch root containing (3,2) must also contain the only deficit.
for membership in product((0,1),repeat=len(triple)-1):
    delta=1+sum(t*(m-n) for t,(m,n) in zip(membership,triple))
    if delta==0:
        assert membership[:2]==(1,0)
assert 2*1<3<2*2
assert len([p for d,g,p in actual if d==5 and p not in (forbidden,triple)])==3
print("PASS: excess simple contacts, mandatory kernel-only successor and three candidate types")
