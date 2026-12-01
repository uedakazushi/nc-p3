"""Enumerate the two components of the degree-three fundamental cycle in old plane coordinates."""
from collections import Counter

def chains(t_sum,v_sum,previous=(0,0)):
    if not t_sum and not v_sum:
        yield ()
    for t in range(t_sum+1):
        for v in range(v_sum+1):
            if (t,v)!=(0,0) and (t,v)>=previous:
                for rest in chains(t_sum-t,v_sum-v,(t,v)):
                    yield ((t,v),)+rest

def dot(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))

def local(profile):
    centres=[(b,j) for b,(t,v) in enumerate(profile) for j in range(1,t+v+1)]
    z=(2,)+(-1,)*6
    roots=[(1,)+tuple(-int(j<=profile[b][w]) for b,j in centres) for w in (0,1)]
    for b,(t,v) in enumerate(profile):
        if not t*v: continue
        for j in range(1,t+v):
            roots.append((0,)+tuple(int(k==(b,j))-int(k==(b,j+1)) for k in centres))
    assert z==tuple(map(sum,zip(*roots)))
    assert all(dot(w,w)==-2 and dot(w,z)<=0 for w in roots)
    J=(4,)+tuple(-int(z!=(0,sum(profile[0]))) for z in centres)
    d=[dot(J,w) for w in roots]
    assert sum(d)==3
    adj=[[i for i,b in enumerate(roots) if i!=j and dot(a,b)==1] for j,a in enumerate(roots)]
    assert all(len(q) in (1,2) for q in adj) and sum(len(q)==1 for q in adj)==2
    price=0
    while max(d)>0:
        i=next(i for i,x in enumerate(d) if x>0)
        price+=d[i]-1
        d[i]-=2
        for j in adj[i]:d[j]+=1
    return len(roots),price

table=Counter()
profiles=0
for t0 in range(4):
    for v0 in range(1,4):
        for tail in chains(3-t0,3-v0):
            profile=((t0,v0),)+tail
            c=sum(min(t,v) for t,v in profile)
            if c>1:continue
            profiles+=1
            n,delta=local(profile)
            assert delta==2
            for x in ([2] if t0==0 else ([3,4] if t0==1 else [3])):
                table[x,n,delta]+=1
assert table=={(2,2,2):12,(2,3,2):4,(2,4,2):4,(2,5,2):2,
              (3,3,2):4,(3,4,2):4,(3,5,2):4,
              (4,3,2):4,(4,4,2):2,(4,5,2):2}
assert sum(table.values())==42 and profiles==34
print("42 matched degree-three choices, 34 old profiles, local genus defect two in all cases.")
