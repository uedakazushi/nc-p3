"""The adjoint change of plane and both conductor alternatives at the E6 cubic."""
from itertools import product


def lin(coeffs,basis):
    return tuple(sum(c*x for c,x in zip(coeffs,col)) for col in zip(*basis))


def pair(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


basis=[tuple(int(i==j) for j in range(9)) for i in range(9)]
h,*e=basis
def cls(*c):
    return lin(c,basis)

hp=cls(2,-1,-1,0,0,0,0,-1,0)
u1=cls(1,0,-1,0,0,0,0,-1,0)
u2=cls(1,-1,0,0,0,0,0,-1,0)
v=cls(1,-1,-1,0,0,0,0,0,0)
adj=[hp,u1,u2,v,*e[2:6],e[7]]
for i,a in enumerate(adj):
    for j,b in enumerate(adj):
        assert pair(a,b)==(0 if i!=j else (1 if i==0 else -1))
assert lin([4]+[-1]*8,adj)==cls(5,-2,-2,-1,-1,-1,-1,-2,-1)
assert lin([1,-1,0,-1,-1,0,0,0,0],adj)==cls(0,0,1,-1,0,0,0,0,0)
assert lin([1,-1,-1,0,0,0,0,0,0],adj)==e[6]
# Coordinates u,r,a,s on the quartic.
beta=(-1,2,1,0)
simple=(0,0,0,1)
assert lin([3,1,-1],[beta,simple,(0,5,2,0)])==(-3,1,1,1)
assert lin([2,1,-1],[beta,simple,(0,5,0,0)])==(-2,-1,2,1)
# The line through r,a cuts u+2r+a. Find both possible ordered completions.
points=['u','r','a','other']
assert {(s,z) for s,z in product(points, repeat=2)
        if sorted(['r','a',s,z])==sorted(['u','r','r','a'])}=={('u','r'),('r','u')}
print("Adjoint Cremona basis, quartic cuts and both E6 conductor obstructions verified.")
