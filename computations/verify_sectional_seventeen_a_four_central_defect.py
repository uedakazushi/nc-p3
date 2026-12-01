"""All E6 paths of length four; A4 central contacts and the corner fourth jet."""
from itertools import combinations
from pathlib import Path
from runpy import run_path
from sympy import symbols, expand
p=run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_two_split_centre.py")))
rs=p["roots"]
ids=range(len(rs))
gram=[[p["pairing"](a,b) for b in rs] for a in rs]
tag=[p["tag"][r] for r in rs]
def increment(contact):
    v=list(contact)
    delta=0
    while max(v)>0:
        i=next(i for i,k in enumerate(v) if k>0)
        delta+=v[i]-1
        v[i]-=2
        for j in (i-1,i+1):
            if 0<=j<4: v[j]+=1
    return delta
count=0
found=set()
for b in ids:
    for c in ids:
        if gram[b][c]!=1: continue
        left=[i for i in ids if gram[i][b]==1 and gram[i][c]==0]
        right=[i for i in ids if gram[i][c]==1 and gram[i][b]==0]
        for a in left:
            for d in right:
                if a>=d or gram[a][d]: continue
                indices=(a,b,c,d)
                orth=[i for i in ids if all(gram[i][j]==0 for j in indices)]
                assert len(orth)==2 and gram[orth[0]][orth[1]]==2
                count+=1
                q=tuple(tag[j] for j in indices)
                if any(min(v)<0 for v in q) or min(q[1][0],q[2][0])<1: continue
                if 2<=increment([v[0] for v in q])<=3:found.add(min(q,q[::-1]))
z,v,h=(0,0),(1,0),(1,1)
assert count==25920 and found=={(z,v,h,z),(z,v,h,v),(z,h,v,v)}
u,w,t,c,d,A,B,L,Q,R=symbols("u w t c d A B L Q R")
for i in (1,2,3):
    assert expand((u**i*w**(i+1))*(u**(5-i)*w**(4-i))-(u*w)**5)==0
assert {2*a+5*b for a in range(5) for b in range(3) if 2*a+5*b<8}=={0,2,4,5,6,7}
wseries=w+c*t**2+d*t**3
jet=A+B*wseries+t*(L+Q*wseries+R*wseries**2)
assert expand(jet).coeff(t,1)==L+Q*w+R*w**2
print("All 25920 A4 chains, three middle-contact profiles, central semigroup and quartic jet criterion verified.")
