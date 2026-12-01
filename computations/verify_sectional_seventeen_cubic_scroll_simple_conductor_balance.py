"""F1 eight-simple conductor balance, with intersection and branch checks."""
from itertools import combinations, product
from collections import Counter

def dot(a,b):
    return -a[0]*b[0]+a[0]*b[1]+a[1]*b[0]-sum(x*y for x,y in zip(a[2:],b[2:]))

P=(1,2)+(0,)*8
f=(0,1)+(0,)*8
H=(2,5)+(-1,)*8
K=(-2,-3)+(1,)*8
assert dot(H,H)==8 and dot(H,f)==2
assert tuple(x+y for x,y in zip(K,H)) == tuple(2*z for z in f)
assert dot((2,5),(1,1))==5
assert [dot((2,5),c)-1 for c in [(1,0),(0,1)]]==[2,1]
for ij in combinations(range(8),2):
    Z=(0,0)+tuple(int(i in ij) for i in range(8))
    U=tuple(k+2*h-2*p+z for k,h,p,z in zip(K,H,P,Z))
    assert U==(0,3)+tuple(-int(i not in ij) for i in range(8))
    assert dot(H,U)==0
patterns = set()
for slots in product(range(3),repeat=6):
    sizes=Counter(slots).values()
    if all(n%2==0 for n in sizes):
        patterns.add(tuple(sorted(sizes)))
assert patterns=={(6,), (2,4), (2,2,2)}
print("F1 eight simple points: canonical, conductor, and even fibre balances verified")
