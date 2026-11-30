"""Verify line and conic pencil incidences in the cubic-surface Picard lattice."""

from itertools import combinations

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def meet(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))

points = range(6)
lines = [(0,)+tuple(int(i==j) for i in points) for j in points]
for subset in combinations(points,2):
    lines.append((1,)+tuple(-int(i in subset) for i in points))
for j in points:
    lines.append((2,)+tuple(-int(i!=j) for i in points))
P = (3,)+(-1,)*6
for axis in lines:
    fibre = sub(P,axis)
    meeting = [r for r in lines if meet(axis,r)==1]
    assert len(meeting)==10 and all(sub(fibre,r) in meeting for r in meeting)
    assert all(sub(fibre,r)!=r for r in meeting)
    for a,b in combinations(lines,2):
        if meet(a,b)!=1 or meet(axis,a)!=0 or meet(axis,b)!=0:
            continue
        m = sub(sub(P,a),b)
        assert m in meeting
        n = sub(fibre,m)
        c = add(axis,m)
        assert sub(P,n)==c and meet(c,c)==0 and meet(c,axis)==0
        assert meet(fibre,c)==2 and meet(fibre,m)==0
print("Verified all fixed axes, five tritangent fibres and the two triple-centre conic classes")
