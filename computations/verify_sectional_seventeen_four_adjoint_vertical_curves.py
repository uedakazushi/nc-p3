"""Genus-one vertical fibres and signed exceptional budgets in the pair case."""
from itertools import product

# In the basis (K, T1, T2) the two disjoint vertical (-1)-components
# would give a positive square on the fibre-orthogonal space.
gram=((-1,-1,-1),(-1,-1,0),(-1,0,-1))
v=(1,-1,-1)
assert sum(v[i]*gram[i][j]*v[j] for i,j in product(range(3),repeat=2))==1
assert [(a,b) for a,b in product((0,1),repeat=2) if 2*a+1+b==3]==[(1,0)]
for u,d in product(range(2,7),range(3)):
    if 1==u+1-d:
        assert u==d==2 and 3-u==1
cases=[]
for a,b in product((0,1), repeat=2):
    m=1+a+b
    if m<=2 and -m*m + 2*m*a + (-1-a-b)==-2:
        cases.append((m,a,b))
assert cases==[(1,0,0),(2,1,0)]
assert [p for p in [(2,2,1,1),(3,2,1),(4,2),(3,3)] if p.count(1)>=2]==[(2,2,1,1)]
print("Vertical Hodge obstruction, signed multiplicities, two inverse types and two-node partition verified.")
def intersect(x,y):
    return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))
p0=(3,1,1,1,1,1,1)
n0=(5,2,2,2,2,2,2)
t=(2,1,1,1,1,1,0)
q=tuple(a-b for a,b in zip(n0,t))
assert [intersect(n0,n0),intersect(n0,p0),intersect(q,t),intersect(n0,t)]==[1,3,1,0]
assert q==(3,1,1,1,1,1,2)
assert [intersect(q,q),intersect(t,t),intersect(q,p0),intersect(t,p0)]==[0,-1,2,1]
print("The complementary plane net and the unique numerical split cubic classes verified.")
