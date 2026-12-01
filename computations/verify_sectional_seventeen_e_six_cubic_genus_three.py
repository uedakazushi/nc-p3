"""Check restrictions to the three genus-three E6 chamber rows."""
def add(*terms):
    return tuple(sum(values) for values in zip(*terms))


def scale(n,v):
    return tuple(n*x for x in v)


def restrict(cls,h,exc):
    return add(scale(cls[0],h),*[scale(-m,e) for m,e in zip(cls[1:],exc)])


P=(3,1,1,1,1,1,1)
for J,h,exc,expect_p,expect_j in [
    ((5,3,1,1,1,1,1),(1,3),[(1,1)]+[(0,1)]*5,(2,3),(2,7)),
    ((4,1,1,1,1,1,0),(3,1),[(1,0)]*5+[(0,0)],(4,3),(7,4)),
    ((5,2,2,1,1,1,1),(2,3),[(1,1)]*2+[(0,1)]*4,(4,3),(6,7))]:
    assert restrict(P,h,exc)==expect_p
    assert restrict(J,h,exc)==expect_j
# In the last row coordinates are a,r,beta,s.
p=(4,3,0,0)
H=(6,7,-2,-1)
K=(2,4,-1,0)
assert add(scale(2,p),scale(-1,H),scale(-1,K))==(0,-5,3,1)
# Hyperelliptic pole semigroup at a genus-three ramification point.
assert [n for n in range(6) if n%2==0 or n>=7] == [0,2,4]
print("E6 genus-three restrictions, adjunction and conductor divisor identities verified.")
