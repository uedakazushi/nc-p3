"""E6 three-simple profile: plane contact and finite-triple budgets."""
from itertools import combinations_with_replacement


def pair(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


J=(4,1,1,1,1,1,0)
F=(1,1,0,0,0,0,0)
h=(1,0,0,0,0,0,0)
P=(3,1,1,1,1,1,1)
B=(1,1,1,1,0,0,0)
roots=[(0,*[int(j==i+1)-int(j==i) for j in range(6)]) for i in range(5)]+[B]
assert [pair(J,z) for z in roots]==[0,0,0,0,1,1]
assert (pair(J,F),pair(J,h),pair(J,P),pair(F,B),pair(F,roots[0]))==(3,4,7,0,1)
# Double indexing for (a,b); canonical line sum when the fixed line is the flex.
for T,extra in [((3,0),(0,1)),((2,1),(1,0))]:
    assert tuple(x+y for x,y in zip(T,extra))==(3,1)
for n,possible in [(0,[2]),(2,[1,2])]:
    assert [r for r in range(3) if 3+3*r+n+13-r>=20] == possible
partitions=[p for k in range(1,4) for p in combinations_with_replacement(range(1,4),k) if sum(p)==3]
assert max(sum(i>1 for i in p) for p in partitions)==1
print("E6 flex contacts, centre partitions and sharp marked-line budgets verified.")
