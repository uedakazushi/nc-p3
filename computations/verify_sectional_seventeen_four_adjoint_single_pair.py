"""Finite flat crossing and centre budgets for one double and two single clusters."""
from itertools import product
profiles=[]
for a,b,c in product(range(2),repeat=3):
    if (3+2*a+b+c)%2==0:
        profiles.append((a,b,c,(3+2*a+b+c)//2))
pairs=[(x,y) for x,y in product(profiles,repeat=2) if all(i+j<=1 for i,j in zip(x[:3],y[:3]))]
assert {(x[3]+y[3],x[1]+x[2],y[1]+y[2]) for x,y in pairs}=={(4,1,1),(5,1,1)}
assert not any(n==4*a+b+c for a,b,c,n in profiles)
assert all(a==0 and n==2 for a,b,c,n in profiles if n==2*a+2*b+2*c)
for m,dt,dn in product((0,1),range(-1,3),range(-1,3)):
    if 3-dt-m>=3 and 2+dt-dn>=2:
        assert 3+dn-(1-m)<=2
print("One pair: finite flat length three, complementary singleton profiles and residual degree inequalities checked.")
