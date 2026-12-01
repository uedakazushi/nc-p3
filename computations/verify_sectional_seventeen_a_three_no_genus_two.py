"""Exhaustive A3 and perpendicular A1 configurations in the genus-two marking."""
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from sympy import Matrix

data=run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_two_split_centre.py")))
roots=data["roots"]
dot=data["pairing"]
tags=[data["tag"][v] for v in roots]
ids=range(len(roots))
gram=[[dot(u,v) for v in roots] for u in roots]

def genus_increment(contacts):
    values=list(contacts)
    increment=0
    while max(values)>0:
        i=next(i for i,x in enumerate(values) if x>0)
        increment+=values[i]-1
        values[i]-=2
        if i: values[i-1]+=1
        if i+1<len(values): values[i+1]+=1
    return increment

single=set()
double=set()
chains=0
for mid in ids:
    neighbours=[i for i in ids if gram[i][mid]==1]
    for left,right in combinations(neighbours,2):
        if gram[left][right]: continue
        chain=(left,mid,right)
        orth=[j for j in ids if all(gram[j][i]==0 for i in chain)]
        assert len(orth)==4
        assert sorted(gram[a][b] for a,b in combinations(orth,2))==[0,0,0,0,2,2]
        chains+=1
        if any(min(tags[i])<0 for i in chain): continue
        h=[tags[i][0] for i in chain]
        profile=min(tuple(tags[i] for i in chain),tuple(tags[i] for i in reversed(chain)))
        for v in orth:
            if tags[v][0]<2 or tags[v][1]<0: continue
            genus=genus_increment(h)+genus_increment((tags[v][0],))
            if genus>3: continue
            if sum(h)>=2:
                single.add((profile,tags[v]))
                assert not any(gram[v][w]==0 and tags[w] in ((0,1),(1,1)) for w in orth)
            for w in orth:
                if tags[w][0]>=2 and tags[w][1]>=0 and gram[v][w]==0:
                    if genus+genus_increment((tags[w][0],))<=3:
                        double.add((profile,tuple(sorted((tags[w],tags[v])))))
z,u,h,v,w,k=(0,0),(1,0),(1,1),(2,0),(2,1),(3,1)
assert chains==6480
assert single=={((z,z,w),v),((z,z,w),w),((z,u,h),w),((z,u,h),k),
                ((z,w,z),v),((u,z,u),w),((u,z,h),k),((u,z,w),w),((u,u,h),w)}
assert double=={((z,z,u),(w,k)),((z,z,w),(v,w)),((u,z,u),(w,w))}

# Rows 7 and 8. Order M, P5, first horizontal root, vertical root, A1 root.
def adjoint(base):
    q=Matrix([2,-1,1,1,1])
    return tuple((a.T*base*q)[0] for a in (Matrix.eye(5)[:,0],Matrix.eye(5)[:,1],q,Matrix.eye(5)[:,3]))
G=Matrix([[0,2,1,0,1],[2,5,0,1,2],[1,0,-2,0,0],[0,1,0,-1,1],[1,2,0,1,0]])
assert adjoint(G)==(0,2,-2,-1)
for locations in product(range(2),repeat=3):
    G=Matrix([[0,2,1,0,1],[2,5,1,1,1],[1,1,-1,0,0],[0,1,0,-1,0],[1,1,0,0,-1]])
    overlaps=0
    for i,j in combinations(range(3),2):
        if locations[i]==locations[j]:
            G[2+i,2+j]=G[2+j,2+i]=1
            overlaps+=1
    mq,pq,qq,qf=adjoint(G)
    assert (mq,pq,qq)==(0,2,-4+2*overlaps)
    assert (overlaps,qq)==(3,2) or (overlaps==1 and qf<0)
print("All 6480 unoriented A3 chains, perpendicular roots, nine and three profiles, and adjoint obstructions verified.")
